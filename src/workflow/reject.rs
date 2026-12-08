//! Rejected records: every input read or trimmed segment that does not reach
//! the main output, written to `--rejected-output` in the output's format family
//! with a `wr:Z` tag naming the reason, by one writer thread fed from the
//! reader and the render workers.

use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;
use std::sync::mpsc::{Receiver, SyncSender, sync_channel};
use std::sync::{Arc, OnceLock};
use std::thread::JoinHandle;

use anyhow::Context;
use noodles_sam::alignment::record::data::field::Tag;
use noodles_sam::{self as sam};

use crate::filter::DropReason;
use crate::io::Format;
use crate::io::bgzf::ParallelWriter;

/// The aux tag carrying the rejection reason.
pub(crate) const REASON_TAG: Tag = Tag::new(b'w', b'r');

/// Items queued to the writer per worker.
const QUEUE_PER_WORKER: usize = 4;

/// Output buffer of the rejected-output file.
const OUTPUT_BUFFER_CAPACITY: usize = 1 << 20;

/// Why a read or segment was rejected.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Reason {
    /// The read did not satisfy `--tag-filter`.
    TagFilter,
    /// Trimming left no segment.
    TrimmedToNothing,
    /// A trimmed segment failed a post-trim filter.
    Dropped(DropReason),
}

impl Reason {
    /// The tag value naming the reason.
    pub(crate) fn label(self) -> &'static str {
        match self {
            Reason::TagFilter => "tag_filter",
            Reason::TrimmedToNothing => "trimmed_to_nothing",
            Reason::Dropped(DropReason::TooShort) => "too_short",
            Reason::Dropped(DropReason::TooLong) => "too_long",
            Reason::Dropped(DropReason::LowQuality) => "low_quality",
            Reason::Dropped(DropReason::HighQuality) => "high_quality",
            Reason::Dropped(DropReason::ExpectedErrors) => "expected_errors",
            Reason::Dropped(DropReason::Gc) => "gc",
        }
    }
}

/// Appends the reason tag as a tagged FASTQ header field.
pub(crate) fn push_fastq_tag(out: &mut Vec<u8>, reason: Reason) {
    out.extend_from_slice(b"\twr:Z:");
    out.extend_from_slice(reason.label().as_bytes());
}

/// One rejected record, rendered for the output format family.
pub(crate) enum RejectItem {
    /// An encoded BAM record carrying the reason tag, without its
    /// `block_size` prefix.
    Bam(Vec<u8>),
    /// A complete FASTQ record, reason tag included.
    Fastq(Vec<u8>),
    /// The last item; the writer finishes its file.
    End,
}

/// The sending side, cloned into every producer.
#[derive(Clone)]
pub(crate) struct Rejects {
    tx: SyncSender<RejectItem>,
    /// The writer's error, stored before the writer closes the channel.
    failure: Arc<OnceLock<String>>,
}

impl Rejects {
    /// Queues one rejected record; an error means the writer stopped, and
    /// carries the writer's error when it failed.
    pub(crate) fn send(&self, item: RejectItem) -> anyhow::Result<()> {
        self.tx.send(item).map_err(|_| match self.failure.get() {
            Some(cause) => anyhow::anyhow!("{cause}"),
            None => anyhow::anyhow!("the rejected-record writer stopped"),
        })
    }
}

/// The writer thread and the channel end that closes it.
pub(crate) struct RejectWriter {
    tx: SyncSender<RejectItem>,
    handle: JoinHandle<anyhow::Result<()>>,
}

impl RejectWriter {
    /// Opens `path` in `format` and starts the writer. `header` is the BAM
    /// header for BAM output and `None` for the FASTQ family.
    pub(crate) fn start(
        path: &Path,
        format: Format,
        level: u8,
        header: Option<sam::Header>,
        workers: usize,
    ) -> anyhow::Result<(Rejects, RejectWriter)> {
        let (tx, rx) = sync_channel::<RejectItem>((workers * QUEUE_PER_WORKER).max(4));
        let failure = Arc::new(OnceLock::new());
        // The writer's error names the file and is stored for the producers
        // before `rx` drops at the end of the thread, which closes the
        // channel to them.
        let fail = {
            let failure = Arc::clone(&failure);
            let context = format!("writing the rejected output {}", path.display());
            move |result: anyhow::Result<()>| {
                result.map_err(|e| {
                    let e = e.context(context);
                    let _ = failure.set(format!("{e:#}"));
                    e
                })
            }
        };
        let handle = match format {
            Format::Bam => {
                let header = header.expect("BAM rejected output is given its header");
                if workers > 1 {
                    let mut w = noodles_bam::io::Writer::from(parallel_bgzf(path, level, workers)?);
                    w.write_header(&header)?;
                    let sink = w.into_inner();
                    spawn_writer(
                        rx,
                        sink,
                        move |sink, item| match item {
                            RejectItem::Bam(rec) => {
                                Ok(crate::io::bam::write_record_bytes(sink, &header, &rec)?)
                            },
                            _ => anyhow::bail!("a FASTQ record reached the BAM rejected output"),
                        },
                        finish_parallel_bgzf,
                        fail,
                    )?
                } else {
                    let sink = crate::io::bam::writer(Some(path), &header, false, level)?;
                    spawn_writer(
                        rx,
                        sink,
                        move |sink, item| match item {
                            RejectItem::Bam(rec) => Ok(sink.write_record_bytes(&header, &rec)?),
                            _ => anyhow::bail!("a FASTQ record reached the BAM rejected output"),
                        },
                        crate::io::bam::BamSink::finish,
                        fail,
                    )?
                }
            },
            Format::Cram => {
                let header = header.expect("CRAM rejected output is given its header");
                let sink = crate::io::bam::cram_writer_with_capacity(Some(path), &header, 1 << 20)?;
                spawn_writer(
                    rx,
                    sink,
                    move |sink, item| match item {
                        RejectItem::Bam(rec) => Ok(sink.write_record_bytes(&header, &rec)?),
                        _ => anyhow::bail!("a FASTQ record reached the CRAM rejected output"),
                    },
                    crate::io::bam::BamSink::finish,
                    fail,
                )?
            },
            Format::FastqGz | Format::FastqBgzf if workers > 1 => spawn_writer(
                rx,
                parallel_bgzf(path, level, workers)?,
                write_fastq,
                finish_parallel_bgzf,
                fail,
            )?,
            Format::Fastq | Format::FastqGz | Format::FastqBgzf => spawn_writer(
                rx,
                crate::io::fastq::writer_to(Some(path), format, level, false)?,
                write_fastq,
                crate::io::fastq::FastqOut::finish,
                fail,
            )?,
        };
        let rejects = Rejects {
            tx: tx.clone(),
            failure,
        };
        Ok((rejects, RejectWriter { tx, handle }))
    }

    /// Sends the end marker, waits for the writer and returns its result.
    pub(crate) fn finish(self) -> anyhow::Result<()> {
        // A send failure means the writer already stopped; its error follows.
        let _ = self.tx.send(RejectItem::End);
        self.handle
            .join()
            .map_err(|_| anyhow::anyhow!("the rejected-record writer panicked"))?
    }
}

/// Starts the writer thread: `write` takes every item up to the end marker,
/// then `finish` completes the file. `fail` names the file in the error and
/// stores it for the producers.
fn spawn_writer<S: Send + 'static>(
    rx: Receiver<RejectItem>,
    mut sink: S,
    mut write: impl FnMut(&mut S, RejectItem) -> anyhow::Result<()> + Send + 'static,
    finish: impl FnOnce(S) -> anyhow::Result<()> + Send + 'static,
    fail: impl FnOnce(anyhow::Result<()>) -> anyhow::Result<()> + Send + 'static,
) -> anyhow::Result<JoinHandle<anyhow::Result<()>>> {
    Ok(std::thread::Builder::new()
        .name("rejected-writer".into())
        .spawn(move || {
            let result = (|| {
                for item in &rx {
                    if matches!(item, RejectItem::End) {
                        break;
                    }
                    write(&mut sink, item)?;
                }
                finish(sink)
            })();
            fail(result)
        })?)
}

/// Appends one rejected FASTQ record.
fn write_fastq<W: Write>(sink: &mut W, item: RejectItem) -> anyhow::Result<()> {
    match item {
        RejectItem::Fastq(bytes) => Ok(sink.write_all(&bytes)?),
        _ => anyhow::bail!("a BAM record reached the FASTQ rejected output"),
    }
}

/// A BGZF writer over `path` that compresses blocks on threads of its own,
/// half the run's workers and at least one. The threads are idle unless
/// records are rejected.
fn parallel_bgzf(
    path: &Path,
    level: u8,
    workers: usize,
) -> anyhow::Result<ParallelWriter<BufWriter<File>>> {
    let file = File::create(path).with_context(|| format!("creating output {}", path.display()))?;
    ParallelWriter::new(
        BufWriter::with_capacity(OUTPUT_BUFFER_CAPACITY, file),
        level,
        workers / 2,
    )
}

/// Writes the remaining blocks and the EOF block and flushes the file, so a
/// write error surfaces here.
fn finish_parallel_bgzf(sink: ParallelWriter<BufWriter<File>>) -> anyhow::Result<()> {
    sink.finish()?;
    Ok(())
}

/// Resolves the rejected output format from `path` and checks that it shares
/// the main output's format family.
pub(crate) fn resolve_format(path: &Path, out_fmt: Format) -> anyhow::Result<Format> {
    let format = crate::io::resolve_output(Some(path), out_fmt);
    if format.family() != out_fmt.family() && !(format.is_alignment() && out_fmt.is_alignment()) {
        anyhow::bail!(
            "--rejected-output {} is {} but the output is {}; rejected records are written in the \
             output's format family (BAM and CRAM count as one)",
            path.display(),
            format.family(),
            out_fmt.family()
        );
    }
    Ok(format)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reasons_have_stable_labels() {
        assert_eq!(Reason::TagFilter.label(), "tag_filter");
        assert_eq!(Reason::TrimmedToNothing.label(), "trimmed_to_nothing");
        assert_eq!(Reason::Dropped(DropReason::TooShort).label(), "too_short");
        assert_eq!(Reason::Dropped(DropReason::Gc).label(), "gc");
        assert_eq!(
            Reason::Dropped(DropReason::ExpectedErrors).label(),
            "expected_errors"
        );
    }

    #[test]
    fn rejected_format_follows_the_output_family() {
        assert_eq!(
            resolve_format(Path::new("r.fastq.gz"), Format::Fastq).unwrap(),
            Format::FastqGz
        );
        assert_eq!(
            resolve_format(Path::new("r.bam"), Format::Bam).unwrap(),
            Format::Bam
        );
        assert!(resolve_format(Path::new("r.bam"), Format::Fastq).is_err());
        assert!(resolve_format(Path::new("r.fastq"), Format::Bam).is_err());
    }

    #[test]
    fn fastq_tag_names_the_reason() {
        let mut out = b"@r1".to_vec();
        push_fastq_tag(&mut out, Reason::TagFilter);
        assert_eq!(out, b"@r1\twr:Z:tag_filter");
    }
}
