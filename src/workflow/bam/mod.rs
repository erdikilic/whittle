//! uBAM workflows: record reconstruction (sequence, quality, MM/ML/MN, per-base and signal tags)
//! and the sequential, parallel and raw full-window drivers for BAM and FASTQ output.

use std::borrow::Cow;
use std::io;
use std::sync::Arc;
use std::sync::atomic::Ordering;

use anyhow::Context;
use noodles_bam as bam;
use noodles_sam::alignment::RecordBuf;
use noodles_sam::alignment::record::data::field::Tag;
use noodles_sam::alignment::record_buf::data::field::Value;
use noodles_sam::alignment::record_buf::data::field::value::Array;
use noodles_sam::{self as sam};

use super::reject::{self, Reason, RejectItem};
use super::{
    BAM_BATCH, BatchSink, Counters, KeyId, KeyedSinks, Parts, Rejection, Routing, Stats,
    process_read_segments, run_bytes_parallel,
};
use crate::config::{Config, FastqTags, TagRemoval};
use crate::io::bam::{BamSink, OutputCodec};
use crate::io::fastq::{push_aux_field, push_mods_aux, push_record_body};
use crate::mods;
use crate::mods::reconstruct::IndexedMods;

mod barcode;
mod build;
mod legacy;
mod modblock;
mod naming;
mod raw;
mod render;
mod signal;
mod tags;
mod to_fastq;
pub(crate) use barcode::*;
use build::*;
use legacy::*;
pub(crate) use modblock::*;
pub(crate) use naming::*;
use raw::*;
pub(crate) use render::*;
pub(crate) use signal::*;
pub(crate) use tags::*;
pub(crate) use to_fastq::*;

/// ONT signal-mapping tags: the `mv` move table plus the `ts`/`ns` sample counts
/// and the `sp`/`pi` split linkage. On a trimmed read these are rewritten
/// (`--update-moves`) or dropped, never left stale, except that a crop keeps
/// `sp` and `pi`, which place the raw signal in its parent. Handled by
/// `signal_tag_updates`, not the per-base pass.
pub(crate) use crate::config::SIGNAL_TAGS;

/// Returns the context `read <name>` of an error about the raw record
/// `record`, for the decode and rebuild errors that do not name the read.
pub(super) fn read_context(record: &bam::Record) -> impl FnOnce() -> String + '_ {
    move || {
        format!(
            "read {}",
            crate::io::bam::display_name(record.name().map(AsRef::as_ref))
        )
    }
}

/// Renders a raw record rejected by the tag filter for BAM output: the whole
/// record with its legacy tag forms converted (`upgraded_tags`) and the reason
/// tag.
pub(crate) fn tag_filtered_bam(
    record: &bam::Record,
    counters: &Counters,
) -> anyhow::Result<RejectItem> {
    let upgraded = upgraded_tags(record, counters)?;
    let record = upgraded.as_ref().unwrap_or(record);
    let keep = TagRemoval::default();
    let edit = RecordEdit {
        reason: Some(Reason::TagFilter),
        ..RecordEdit::unchanged(record.sequence().len(), &keep)
    };
    Ok(RejectItem::Bam(build_record(record, edit)?))
}

/// Renders a raw record rejected by the tag filter for FASTQ output: the whole
/// read with its legacy tag forms converted (`upgrade_legacy_tags`), its
/// selected tags and the reason tag.
pub(crate) fn tag_filtered_bam_fastq(
    record: &bam::Record,
    cfg: &Config,
    counters: &Counters,
) -> anyhow::Result<RejectItem> {
    let mut rec = decode_raw_record(record)?;
    if upgrade_legacy_tags(&mut rec) {
        counters.legacy_tags_reads.fetch_add(1, Ordering::Relaxed);
    }
    let seq_len = rec.sequence().len();
    // `workflow::filter_by_tags` names the read.
    require_qualities(seq_len, rec.quality_scores().as_ref())?;
    let mut out = Vec::new();
    render_fastq_window(
        &mut out,
        &rec,
        &[],
        Window {
            start: 0,
            end: seq_len,
            idx: 0,
            total: 1,
        },
        inspect_mod_block(&rec, seq_len),
        None,
        platform(&rec),
        // The whole read is written, so no signal tag changes.
        None,
        &cfg.fastq_tags,
        &cfg.remove_tags,
        // A read the tag filter rejects is not trimmed; its `tm` is copied.
        [false; 3],
        None,
        Some(Reason::TagFilter),
    );
    Ok(RejectItem::Fastq(out))
}

/// Runs the single-threaded uBAM workflow: refuses aligned reads, trims, filters
/// each produced segment and writes each reconstructed survivor to the sink of
/// its key.
fn run_bam_seq(
    header: &sam::Header,
    records: impl Iterator<Item = anyhow::Result<bam::Record>>,
    sinks: &mut KeyedSinks<BamSink>,
    cfg: &Config,
    counters: &Arc<Counters>,
) -> anyhow::Result<Stats> {
    for raw in records {
        let raw = current_tags(raw?, counters)?;
        let rec = decode_raw_record(&raw).with_context(read_context(&raw))?;
        counters.input_reads.fetch_add(1, Ordering::Relaxed);
        counters
            .input_bases
            .fetch_add(rec.sequence().as_ref().len() as u64, Ordering::Relaxed);
        render_bam_read(header, &raw, &rec, cfg, counters, |key, out| {
            let sink = sinks.get(key)?;
            match out {
                Some(bytes) => sink.write_record_bytes(header, &bytes)?,
                None => sink.write_raw_record(header, &raw)?,
            }
            Ok(())
        })?;
    }
    Ok(counters.snapshot())
}

/// Runs `workflow::run_parallel` for BAM input: decodes each raw record on the
/// pool and hands the raw record and its decoded form to `render`, which
/// appends output items to the batch's per-key parts. The per-segment filter
/// and counters are updated inside `render` by `process_read_segments`.
#[cfg(test)]
#[allow(clippy::too_many_arguments)]
fn run_bam_parallel<T, P, S, Render, Pack, WriteOne>(
    records: impl Iterator<Item = anyhow::Result<bam::Record>> + Send,
    policy: super::BatchPolicy,
    cfg: &Config,
    sinks: &mut KeyedSinks<S>,
    render: Render,
    pack: Pack,
    write_one: WriteOne,
    counters: &Arc<Counters>,
) -> anyhow::Result<Stats>
where
    T: Send,
    P: Send,
    S: Send,
    Render: Fn(bam::Record, &RecordBuf, &Config, &mut Parts<T>) -> anyhow::Result<()> + Sync,
    Pack: Fn(Vec<T>) -> io::Result<P> + Sync,
    WriteOne: Fn(&mut S, KeyId, &P) -> io::Result<()> + Send,
{
    run_bam_parallel_reusing(
        records, policy, cfg, sinks, render, pack, write_one, counters, drop,
    )
}

/// `run_bam_parallel` with packed-buffer recycling on the writer thread.
#[allow(clippy::too_many_arguments)]
fn run_bam_parallel_reusing<T, P, S, Render, Pack, WriteOne, Recycle>(
    records: impl Iterator<Item = anyhow::Result<bam::Record>> + Send,
    policy: super::BatchPolicy,
    cfg: &Config,
    sinks: &mut KeyedSinks<S>,
    render: Render,
    pack: Pack,
    write_one: WriteOne,
    counters: &Arc<Counters>,
    recycle: Recycle,
) -> anyhow::Result<Stats>
where
    T: Send,
    P: Send,
    S: Send,
    Render: Fn(bam::Record, &RecordBuf, &Config, &mut Parts<T>) -> anyhow::Result<()> + Sync,
    Pack: Fn(Vec<T>) -> io::Result<P> + Sync,
    WriteOne: Fn(&mut S, KeyId, &P) -> io::Result<()> + Send,
    Recycle: Fn(P) + Send,
{
    super::run_parallel_reusing(
        records,
        policy,
        |record: &bam::Record| record.sequence().len(),
        cfg,
        sinks,
        |rec, cfg, out| {
            let rec = current_tags(rec, counters)?;
            let decoded = decode_raw_record(&rec).with_context(read_context(&rec))?;
            render(rec, &decoded, cfg, out)
        },
        pack,
        write_one,
        counters,
        Vec::new,
        recycle,
    )
}

/// Returns the batch policy of a parallel run packing with `codec`.
pub(super) fn batch_policy(codec: OutputCodec) -> super::BatchPolicy {
    match codec {
        OutputCodec::Bgzf(_) => BAM_BATCH,
        OutputCodec::Cram => super::CRAM_BATCH,
    }
}

thread_local! {
    /// Per-thread BAM staging writer reused across parallel BGZF batches so
    /// neither the record scratch buffer nor the uncompressed batch buffer is
    /// reallocated on every batch.
    static BAM_STAGING: std::cell::RefCell<bam::io::Writer<Vec<u8>>> =
        std::cell::RefCell::new(bam::io::Writer::from(Vec::new()));
}

/// Packs a batch of output records into `out` for the sink: BGZF blocks at the
/// sink's level, or CRAM containers. The batch is encoded into memory, so an
/// encoding error is a fault of the record, and the error of a raw record names
/// its read.
fn pack_bam_blocks(
    header: &sam::Header,
    codec: OutputCodec,
    records: Vec<BamOutputRecord>,
    mut out: Vec<u8>,
) -> io::Result<Vec<u8>> {
    out.clear();
    match codec {
        OutputCodec::Bgzf(level) => BAM_STAGING.with(|cell| {
            let mut w = cell.borrow_mut();
            w.get_mut().clear();
            for rec in &records {
                match rec {
                    BamOutputRecord::Raw(record) => {
                        w.write_record(header, record).map_err(|e| {
                            let name =
                                crate::io::bam::display_name(record.name().map(AsRef::as_ref));
                            io::Error::new(e.kind(), format!("read {name}: {e}"))
                        })?;
                    },
                    BamOutputRecord::Built(bytes) => {
                        crate::io::bam::write_record_bytes(w.get_mut(), header, bytes)?;
                    },
                }
            }
            let staged = w.get_ref();
            let want = staged.len() / 2 + 64;
            if out.capacity() < want {
                out.reserve(want - out.len());
            }
            crate::io::bgzf::encode(level, staged, &mut out)?;
            Ok(out)
        }),
        OutputCodec::Cram => crate::io::cram::encode_batch_into(header, out, |encoder| {
            for rec in &records {
                match rec {
                    BamOutputRecord::Raw(record) => encoder.push(record)?,
                    BamOutputRecord::Built(bytes) => encoder.push_bytes(bytes)?,
                }
            }
            Ok(())
        }),
    }
}

/// Runs the uBAM workflow on raw records from a production reader. Full-window
/// runs filter and write unchanged records without building an owned
/// `RecordBuf`; any configuration that can alter sequence or tags is routed to
/// `run_bam`, tag removal and `--targets` included, since a record that would
/// otherwise pass through untouched still has to be rebuilt without the
/// removed tags or with its target tag. `codec` is how a parallel run packs
/// its batches on the pool: BGZF blocks at the sinks' level, or CRAM
/// containers.
pub(crate) fn run_raw_bam(
    header: &sam::Header,
    records: impl Iterator<Item = anyhow::Result<bam::Record>> + Send,
    sinks: &mut KeyedSinks<BamSink>,
    codec: OutputCodec,
    cfg: &Config,
    counters: &Arc<Counters>,
) -> anyhow::Result<Stats> {
    let full_window = cfg.trim.head == 0
        && cfg.trim.tail == 0
        && cfg.trim.quality.is_none()
        && cfg.adapters.is_none()
        && cfg.splitter.is_none()
        && cfg.remove_tags.is_empty();
    if !full_window {
        return run_bam(header, records, sinks, codec, cfg, counters);
    }
    let sink = sinks.get(0)?;
    if cfg.threads <= 1 {
        run_raw_bam_full_window_seq(header, records, sink, cfg, counters)
    } else {
        run_raw_bam_full_window_parallel(header, records, sink, codec, cfg, counters)
    }
}

/// Runs the uBAM workflow: decodes, refuses aligned reads, trims, filters and
/// reconstructs. Sequential for `cfg.threads <= 1`; otherwise renders on a
/// rayon pool, packs each key's records with `codec` there, and drains the
/// blocks through `run_bam_parallel`'s bounded channel to the writer, in
/// input order under `cfg.ordered` and in completion order otherwise.
pub(crate) fn run_bam(
    header: &sam::Header,
    records: impl Iterator<Item = anyhow::Result<bam::Record>> + Send,
    sinks: &mut KeyedSinks<BamSink>,
    codec: OutputCodec,
    cfg: &Config,
    counters: &Arc<Counters>,
) -> anyhow::Result<Stats> {
    if cfg.threads <= 1 {
        return run_bam_seq(header, records, sinks, cfg, counters);
    }
    let policy = batch_policy(codec);
    let pool = super::BufferPool::new(super::render_pool_size(cfg) + 1);
    run_bam_parallel_reusing(
        records,
        policy,
        cfg,
        sinks,
        // Render: the survivors of one record, each in the part of its key.
        // An untouched record is written from its raw input without
        // re-encoding; it is the read's only window, so the record is moved
        // into key 0 once rendering ends.
        |raw, rec, cfg, parts| {
            let mut unchanged = false;
            render_bam_read(header, &raw, rec, cfg, counters, |key, out| {
                match out {
                    Some(bytes) => parts.part(key).push(BamOutputRecord::Built(bytes)),
                    None => unchanged = true,
                }
                Ok(())
            })?;
            if unchanged {
                parts.part(0).push(BamOutputRecord::Raw(raw));
            }
            Ok(())
        },
        // Pack: encode and compress the batch on the pool into a recycled buffer.
        |records| pack_bam_blocks(header, codec, records, pool.take()),
        // Write: the compressed blocks, on the writer thread.
        |sink, _key, blocks: &Vec<u8>| sink.write_blocks(blocks),
        counters,
        |blocks| pool.put(blocks),
    )
}

#[cfg(test)]
mod tests;

#[cfg(test)]
mod barcode_tests;
