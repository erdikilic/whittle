//! CRAM reading and writing over noodles-cram. Containers are decoded and
//! encoded on worker threads; the records travel as uncompressed BAM record
//! bytes, so CRAM input feeds the raw BAM workflow unchanged and CRAM output
//! takes the same records as BAM output.
//!
//! Only unaligned CRAM is supported: records are stored without reference
//! compression, so no reference sequence is needed to read or write them.

use std::cell::RefCell;
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::path::Path;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{Receiver, SyncSender, sync_channel};
use std::sync::{Arc, Condvar, LazyLock, Mutex};
use std::thread;

use anyhow::Context;
use noodles_bam as bam;
use noodles_cram as cram;
use noodles_sam::alignment::io::Write as _;
use noodles_sam::{self as sam};

use super::bam::RawRecordIter;

/// The block codecs of CRAM output: rANS 4x8 (CRAM 3.0), which every htslib
/// release reads. Quality scores and tag values use order-1, bases order-0;
/// the other data series keep the gzip default.
fn block_content_encoder_map() -> cram::container::BlockContentEncoderMap {
    use cram::codecs::Encoder;
    use cram::codecs::rans_4x8::Order;
    use cram::container::compression_header::data_series_encodings::DataSeries;

    cram::container::BlockContentEncoderMap::builder()
        .set_data_series_encoder(
            DataSeries::QualityScores,
            Some(Encoder::Rans4x8(Order::One)),
        )
        .set_data_series_encoder(DataSeries::Bases, Some(Encoder::Rans4x8(Order::Zero)))
        .set_default_encoder(Some(Encoder::Rans4x8(Order::One)))
        .build()
}

fn cram_writer<W: Write>(inner: W) -> cram::io::Writer<W> {
    cram::io::writer::Builder::default()
        .set_block_content_encoder_map(block_content_encoder_map())
        .build_from_writer(inner)
}

/// The end-of-file container that closes a CRAM 3 stream.
static EOF_CONTAINER: LazyLock<Vec<u8>> = LazyLock::new(|| {
    let mut buf = Vec::new();
    cram_writer(&mut buf)
        .try_finish(&sam::Header::default())
        .expect("an in-memory write cannot fail");
    buf
});

/// Returns true when `sniff` opens with the CRAM file magic.
pub(crate) fn is_cram(sniff: &[u8]) -> bool {
    sniff.starts_with(b"CRAM")
}

/// Mapping quality byte offset in an encoded BAM record, after `block_size`.
const MAPQ_OFFSET: usize = 9;
/// Flag field byte offset in an encoded BAM record, after `block_size`.
const FLAG_OFFSET: usize = 14;
/// The BAM flag bit of an unmapped record.
const UNMAPPED: u16 = 0x4;

/// The reference context of a container: `None` for unaligned records,
/// `Some` for records on one reference sequence and `Many` for several.
/// samtools also writes unaligned records under `Many`.
fn reference_context(container: &cram::io::reader::Container) -> String {
    // The context type is not nameable outside noodles-cram; its `Debug` form
    // names the variant.
    let context = format!("{:?}", container.header().reference_sequence_context());
    context.split('(').next().unwrap_or_default().to_string()
}

/// The message of a container whose records are aligned.
fn aligned_message(index: u64) -> String {
    format!(
        "CRAM container {index} holds aligned records; whittle reads unaligned CRAM only, such \
         as a CRAM written from a uBAM"
    )
}

/// Decodes one container (`container_to_bam`). A decoder error or panic ends
/// the run with a message instead of a truncated stream; on a container placed
/// on reference sequences it is reported as aligned input, whose records
/// cannot be decoded without the reference.
fn decode_container(
    header: &sam::Header,
    container: &cram::io::reader::Container,
    index: u64,
    dst: Vec<u8>,
) -> io::Result<Vec<u8>> {
    let context = reference_context(container);
    if context == "Some" {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            aligned_message(index),
        ));
    }
    let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        container_to_bam(header, container, dst)
    }))
    .unwrap_or_else(|panic| {
        let message = panic
            .downcast_ref::<&str>()
            .map(|s| (*s).to_string())
            .or_else(|| panic.downcast_ref::<String>().cloned())
            .unwrap_or_else(|| "unknown error".to_string());
        Err(io::Error::new(io::ErrorKind::InvalidData, message))
    });
    result.map_err(|e| {
        let message = if context != "None" {
            format!(
                "decoding CRAM container {index} failed: {e}; {}",
                aligned_message(index)
            )
        } else {
            format!("decoding CRAM container {index} failed: {e}")
        };
        io::Error::new(e.kind(), message)
    })
}

/// Upper bound on the pre-allocated decode buffer for one container, so a
/// malformed `base_count` cannot trigger an oversized allocation.
const MAX_DECODE_RESERVE: usize = 64 << 20;

/// Encodes the records of one decoded CRAM container as BAM record bytes,
/// each with its `block_size` prefix, writing into `dst`. CRAM stores no
/// mapping quality for an unmapped record; it is written as 0, as htslib
/// reads it.
fn container_to_bam(
    header: &sam::Header,
    container: &cram::io::reader::Container,
    mut dst: Vec<u8>,
) -> io::Result<Vec<u8>> {
    let repository = noodles_fasta::Repository::default();
    let compression_header = container.compression_header()?;
    dst.clear();
    let ch = container.header();
    let reserve = (ch.base_count() as usize)
        .saturating_mul(2)
        .saturating_add(ch.record_count().saturating_mul(64))
        .min(MAX_DECODE_RESERVE);
    if dst.capacity() < reserve {
        dst.reserve(reserve - dst.len());
    }
    let mut writer = bam::io::Writer::from(dst);
    for slice in container.slices() {
        let slice = slice?;
        let (core, external) = slice.decode_blocks()?;
        let records = slice.records(
            repository.clone(),
            header,
            &compression_header,
            &core,
            &external,
        )?;
        for record in &records {
            let start = writer.get_ref().len() + 4;
            writer.write_alignment_record(header, &record)?;
            let buf = writer.get_mut();
            let flags =
                u16::from_le_bytes([buf[start + FLAG_OFFSET], buf[start + FLAG_OFFSET + 1]]);
            if flags & UNMAPPED != 0 && buf[start + MAPQ_OFFSET] == 255 {
                buf[start + MAPQ_OFFSET] = 0;
            }
        }
    }
    Ok(writer.into_inner())
}

/// Opens a CRAM stream as raw BAM records: the reader thread reads whole
/// containers, `workers` threads decode them, and the records are read back in
/// input order. With no workers the containers are decoded on the reading
/// thread.
pub fn reader_from(
    inner: Box<dyn Read + Send>,
    workers: usize,
) -> anyhow::Result<(sam::Header, RawRecordIter)> {
    let mut reader = cram::io::Reader::new(BufReader::with_capacity(1 << 20, inner));
    let header = reader.read_header().context("reading the CRAM header")?;
    let stream = ContainerStream::start(reader, header.clone(), workers);
    let records = bam::io::Reader::from(stream);
    Ok((header, super::bam::raw_records(records)))
}

/// One decoded container: its BAM record bytes or the error that ended the
/// stream.
type Decoded = io::Result<Vec<u8>>;

/// Names a truncated stream in a container read error.
fn read_error(e: io::Error, index: u64) -> io::Error {
    if e.kind() == io::ErrorKind::UnexpectedEof {
        io::Error::new(
            e.kind(),
            format!("the CRAM input is truncated: container {index} ends before its declared size"),
        )
    } else {
        io::Error::new(e.kind(), format!("reading CRAM container {index}: {e}"))
    }
}

/// A message to the consuming stream: a decoded container, or the reader's
/// end-of-stream mark with the number of containers read.
enum Message {
    Container(u64, Decoded),
    End(u64),
}

/// Bounds how far container reading runs ahead of ordered consumption:
/// container `index` is read only while fewer than `size` containers before
/// it are unconsumed, keeping the reorder buffer bounded in memory.
struct DecodeWindow {
    next: Mutex<u64>,
    advanced: Condvar,
    size: u64,
}

impl DecodeWindow {
    fn new(size: u64) -> Self {
        Self {
            next: Mutex::new(0),
            advanced: Condvar::new(),
            size: size.max(1),
        }
    }

    /// Blocks until container `index` fits in the window or `stop` is raised.
    /// Returns false when `stop` is set.
    fn wait_for(&self, index: u64, stop: &AtomicBool) -> bool {
        let mut next = self.next.lock().unwrap();
        while index >= next.saturating_add(self.size) && !stop.load(Ordering::Acquire) {
            next = self.advanced.wait(next).unwrap();
        }
        !stop.load(Ordering::Acquire)
    }

    /// Advances the lower edge of the window to `next`.
    fn advance(&self, next: u64) {
        *self.next.lock().unwrap() = next;
        self.advanced.notify_all();
    }

    /// Wakes every waiter after `stop` is raised. Locking orders the store
    /// before a waiter's next check.
    fn release(&self) {
        let _next = self.next.lock().unwrap();
        self.advanced.notify_all();
    }
}

/// A byte stream of BAM records decoded from CRAM containers, in input order.
struct ContainerStream {
    source: Source,
    buf: Vec<u8>,
    pos: usize,
    done: bool,
}

enum Source {
    /// Containers decoded on the reading thread.
    Inline {
        reader: Box<cram::io::Reader<BufReader<Box<dyn Read + Send>>>>,
        header: Box<sam::Header>,
        /// The number of containers read.
        read: u64,
    },
    /// Decoded containers from the worker threads, tagged with their index.
    Workers {
        rx: Option<Receiver<Message>>,
        pending: BTreeMap<u64, Decoded>,
        next: u64,
        /// The container count, once the reader has reached the end.
        total: Option<u64>,
        window: Arc<DecodeWindow>,
        stop: Arc<AtomicBool>,
        /// Consumed container buffers returned to the decode workers.
        pool: Arc<crate::workflow::BufferPool>,
    },
}

impl Drop for ContainerStream {
    fn drop(&mut self) {
        if let Source::Workers {
            rx, window, stop, ..
        } = &mut self.source
        {
            stop.store(true, Ordering::Release);
            // Closing the result channel wakes any worker blocked in `send`,
            // and releasing the window wakes the reader if it is waiting.
            drop(rx.take());
            window.release();
        }
    }
}

impl ContainerStream {
    fn start(
        reader: cram::io::Reader<BufReader<Box<dyn Read + Send>>>,
        header: sam::Header,
        workers: usize,
    ) -> Self {
        if workers == 0 {
            return ContainerStream {
                source: Source::Inline {
                    reader: Box::new(reader),
                    header: Box::new(header),
                    read: 0,
                },
                buf: Vec::new(),
                pos: 0,
                done: false,
            };
        }
        let window = Arc::new(DecodeWindow::new((workers * 2) as u64));
        let stop = Arc::new(AtomicBool::new(false));
        let pool = Arc::new(crate::workflow::BufferPool::new(workers * 2 + 2));
        let (job_tx, job_rx) = sync_channel::<(u64, cram::io::reader::Container)>(workers);
        let (out_tx, out_rx) = sync_channel::<Message>(workers);
        spawn_reader(
            reader,
            job_tx,
            out_tx.clone(),
            Arc::clone(&window),
            Arc::clone(&stop),
        );
        let job_rx = Arc::new(Mutex::new(job_rx));
        let header = Arc::new(header);
        for _ in 0..workers {
            let job_rx = Arc::clone(&job_rx);
            let out_tx = out_tx.clone();
            let header = Arc::clone(&header);
            let stop = Arc::clone(&stop);
            let pool = Arc::clone(&pool);
            thread::spawn(move || {
                loop {
                    let job = job_rx.lock().map(|rx| rx.recv());
                    let Ok(Ok((index, container))) = job else {
                        break;
                    };
                    if stop.load(Ordering::Acquire) {
                        break;
                    }
                    let decoded = decode_container(&header, &container, index, pool.take());
                    if out_tx.send(Message::Container(index, decoded)).is_err() {
                        break;
                    }
                }
            });
        }
        ContainerStream {
            source: Source::Workers {
                rx: Some(out_rx),
                pending: BTreeMap::new(),
                next: 0,
                total: None,
                window,
                stop,
                pool,
            },
            buf: Vec::new(),
            pos: 0,
            done: false,
        }
    }

    /// Returns the next container's records, `None` at the end of the stream.
    /// `spent` is the previously consumed container buffer, reused inline or
    /// returned to the worker pool.
    fn next_container(&mut self, spent: Vec<u8>) -> io::Result<Option<Vec<u8>>> {
        match &mut self.source {
            Source::Inline {
                reader,
                header,
                read,
            } => {
                let mut container = cram::io::reader::Container::default();
                if reader
                    .read_container(&mut container)
                    .map_err(|e| read_error(e, *read))?
                    == 0
                {
                    return Ok(None);
                }
                let index = *read;
                *read += 1;
                decode_container(header, &container, index, spent).map(Some)
            },
            Source::Workers {
                rx,
                pending,
                next,
                total,
                window,
                pool,
                ..
            } => {
                if spent.capacity() > 0 {
                    pool.put(spent);
                }
                let Some(rx) = rx.as_ref() else {
                    return Ok(None);
                };
                loop {
                    if let Some(decoded) = pending.remove(next) {
                        *next += 1;
                        window.advance(*next);
                        return decoded.map(Some);
                    }
                    if *total == Some(*next) {
                        return Ok(None);
                    }
                    match rx.recv() {
                        Ok(Message::Container(index, decoded)) => {
                            pending.insert(index, decoded);
                        },
                        Ok(Message::End(count)) => *total = Some(count),
                        // Every sender is gone before the end mark or before every
                        // container arrived: a decode thread failed.
                        Err(_) => {
                            return Err(io::Error::other(
                                "a CRAM decode thread ended unexpectedly",
                            ));
                        },
                    }
                }
            },
        }
    }
}

/// Reads containers in order and queues them for the workers. A read error is
/// queued as the next container's result; the end of the stream is marked
/// with the number of containers read.
fn spawn_reader(
    mut reader: cram::io::Reader<BufReader<Box<dyn Read + Send>>>,
    jobs: SyncSender<(u64, cram::io::reader::Container)>,
    results: SyncSender<Message>,
    window: Arc<DecodeWindow>,
    stop: Arc<AtomicBool>,
) {
    thread::spawn(move || {
        let mut index = 0u64;
        loop {
            if !window.wait_for(index, &stop) {
                break;
            }
            let mut container = cram::io::reader::Container::default();
            match reader.read_container(&mut container) {
                Ok(0) => {
                    let _ = results.send(Message::End(index));
                    break;
                },
                Ok(_) => {
                    if stop.load(Ordering::Acquire) || jobs.send((index, container)).is_err() {
                        break;
                    }
                },
                Err(e) => {
                    if !stop.load(Ordering::Acquire) {
                        let _ = results.send(Message::Container(index, Err(read_error(e, index))));
                        let _ = results.send(Message::End(index + 1));
                    }
                    break;
                },
            }
            index += 1;
        }
    });
}

impl Read for ContainerStream {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        while self.pos == self.buf.len() {
            if self.done {
                return Ok(0);
            }
            let spent = std::mem::take(&mut self.buf);
            self.pos = 0;
            match self.next_container(spent) {
                Ok(Some(buf)) => {
                    self.buf = buf;
                },
                Ok(None) => {
                    self.done = true;
                    return Ok(0);
                },
                Err(e) => {
                    self.done = true;
                    return Err(e);
                },
            }
        }
        let n = out.len().min(self.buf.len() - self.pos);
        out[..n].copy_from_slice(&self.buf[self.pos..self.pos + n]);
        self.pos += n;
        Ok(n)
    }
}

thread_local! {
    /// Per-thread reusable CRAM writer for parallel batch packing, keeping
    /// its internal record slab and per-record buffers across batches.
    static ENCODER: RefCell<Option<cram::io::Writer<Vec<u8>>>> = const { RefCell::new(None) };
}

/// Validates a SAM record's reference sequence IDs against `header` and
/// writes it into `writer`, naming the read on error.
fn write_record_to_cram(
    writer: &mut cram::io::Writer<Vec<u8>>,
    header: &sam::Header,
    record: &dyn sam::alignment::Record,
) -> io::Result<()> {
    let references = header.reference_sequences().len();
    for id in [
        record.reference_sequence_id(header),
        record.mate_reference_sequence_id(header),
    ] {
        if let Some(id) = id.transpose()?
            && id >= references
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("reference sequence ID {id} has no @SQ entry in the header"),
            ));
        }
    }
    writer.write_alignment_record(header, record).map_err(|e| {
        let name = super::bam::display_name(record.name().map(AsRef::as_ref));
        io::Error::new(e.kind(), format!("read {name}: {e}"))
    })
}

/// Finishes a batch in `writer` and returns the encoded CRAM containers
/// without the trailing EOF container.
fn finish_batch(
    writer: &mut cram::io::Writer<Vec<u8>>,
    header: &sam::Header,
) -> io::Result<Vec<u8>> {
    writer.try_finish(header)?;
    let mut out = std::mem::take(writer.get_mut());
    let len = out
        .strip_suffix(EOF_CONTAINER.as_slice())
        .ok_or_else(|| io::Error::other("CRAM encoder output lacks its EOF container"))?
        .len();
    out.truncate(len);
    Ok(out)
}

/// Feeds records directly into a reusable CRAM container encoder without an
/// intermediate BAM byte stream.
pub(crate) struct RecordEncoder<'a> {
    writer: &'a mut cram::io::Writer<Vec<u8>>,
    header: &'a sam::Header,
}

impl RecordEncoder<'_> {
    /// Appends one `sam::alignment::Record` (such as a raw `bam::Record`).
    pub(crate) fn push(&mut self, record: &dyn sam::alignment::Record) -> io::Result<()> {
        write_record_to_cram(self.writer, self.header, record)
    }

    /// Appends one encoded BAM record given without its `block_size` prefix.
    pub(crate) fn push_bytes(&mut self, bytes: &[u8]) -> io::Result<()> {
        super::bam::check_record_references(self.header, bytes)?;
        let record = bam::RecordRef::new(bytes)
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "truncated BAM record"))?;
        self.push(&record)
    }
}

/// Encodes one batch of records into CRAM containers inside `dst` (without
/// the file header and EOF container), reusing the calling thread's CRAM
/// writer across batches.
pub(crate) fn encode_batch_into(
    header: &sam::Header,
    mut dst: Vec<u8>,
    write: impl FnOnce(&mut RecordEncoder<'_>) -> io::Result<()>,
) -> io::Result<Vec<u8>> {
    dst.clear();
    let mut writer = ENCODER
        .with(|slot| slot.borrow_mut().take())
        .unwrap_or_else(|| cram_writer(Vec::new()));
    *writer.get_mut() = dst;
    let mut encoder = RecordEncoder {
        writer: &mut writer,
        header,
    };
    write(&mut encoder)?;
    let out = finish_batch(&mut writer, header)?;
    ENCODER.with(|slot| *slot.borrow_mut() = Some(writer));
    Ok(out)
}

#[cfg(test)]
pub(crate) fn encode_batch(
    header: &sam::Header,
    write: impl FnOnce(&mut RecordEncoder<'_>) -> io::Result<()>,
) -> io::Result<Vec<u8>> {
    encode_batch_into(header, Vec::new(), write)
}

/// Encodes a stream of framed BAM records (each with its `block_size` prefix)
/// using `writer`, returning the CRAM containers without the EOF container.
fn encode_framed_records(
    writer: &mut cram::io::Writer<Vec<u8>>,
    header: &sam::Header,
    mut framed: &[u8],
) -> io::Result<Vec<u8>> {
    writer.get_mut().clear();
    while !framed.is_empty() {
        let len = usize::try_from(u32::from_le_bytes(
            take(&mut framed, 4)?
                .try_into()
                .expect("take returned 4 bytes"),
        ))
        .map_err(invalid)?;
        let bytes = take(&mut framed, len)?;
        let record = bam::RecordRef::new(bytes)
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "truncated BAM record"))?;
        write_record_to_cram(writer, header, &record)?;
    }
    finish_batch(writer, header)
}

/// A CRAM output sink: the file header is written on creation; containers
/// are renumbered as they are written, and `finish` writes the EOF container.
pub struct CramSink {
    inner: BufWriter<Box<dyn Write + Send>>,
    header: sam::Header,
    /// Framed BAM records not yet packed into a container (sequential runs).
    pending: bam::io::Writer<Vec<u8>>,
    pending_records: usize,
    /// Reusable CRAM writer for sequential runs, built on first flush.
    encoder: Option<cram::io::Writer<Vec<u8>>>,
    /// The record counter of the next container.
    counter: u64,
}

/// Records per container of a sequential run.
const CONTAINER_RECORDS: usize = 1024;
/// Encoded BAM bytes per container of a sequential run.
const CONTAINER_BYTES: usize = 16 << 20;

/// Creates the CRAM output at `output` (stdout for `None`) and writes its
/// file definition and header.
pub(crate) fn writer_with_capacity(
    output: Option<&Path>,
    header: &sam::Header,
    capacity: usize,
) -> anyhow::Result<CramSink> {
    let inner: Box<dyn Write + Send> = match output {
        Some(p) => {
            Box::new(File::create(p).with_context(|| format!("creating output {}", p.display()))?)
        },
        None => Box::new(io::stdout()),
    };
    let mut inner = BufWriter::with_capacity(capacity, inner);
    cram_writer(&mut inner)
        .write_header(header)
        .context("writing the CRAM header")?;
    Ok(CramSink {
        inner,
        header: header.clone(),
        pending: bam::io::Writer::from(Vec::new()),
        pending_records: 0,
        encoder: None,
        counter: 0,
    })
}

impl CramSink {
    /// Queues one encoded BAM record given without its `block_size` prefix; a
    /// full container is encoded and written.
    pub(crate) fn push_record_bytes(
        &mut self,
        header: &sam::Header,
        record: &[u8],
    ) -> io::Result<()> {
        let before = self.pending.get_ref().len();
        if let Err(e) = super::bam::write_record_bytes(self.pending.get_mut(), header, record) {
            self.pending.get_mut().truncate(before);
            return Err(e);
        }
        self.note_queued()
    }

    /// Queues one raw BAM record; a full container is encoded and written.
    pub(crate) fn push_raw_record(
        &mut self,
        header: &sam::Header,
        record: &bam::Record,
    ) -> io::Result<()> {
        let before = self.pending.get_ref().len();
        if let Err(e) = self.pending.write_record(header, record) {
            self.pending.get_mut().truncate(before);
            return Err(e);
        }
        self.note_queued()
    }

    fn note_queued(&mut self) -> io::Result<()> {
        self.pending_records += 1;
        if self.pending_records >= CONTAINER_RECORDS
            || self.pending.get_ref().len() >= CONTAINER_BYTES
        {
            self.flush_pending()?;
        }
        Ok(())
    }

    fn flush_pending(&mut self) -> io::Result<()> {
        if self.pending_records == 0 {
            return Ok(());
        }
        let mut encoder = self
            .encoder
            .take()
            .unwrap_or_else(|| cram_writer(Vec::new()));
        let containers = encode_framed_records(&mut encoder, &self.header, self.pending.get_ref())?;
        self.encoder = Some(encoder);
        self.pending.get_mut().clear();
        self.pending_records = 0;
        self.write_containers(&containers)
    }

    /// Writes containers from `encode_batch`, renumbered to follow the
    /// records already written.
    pub(crate) fn write_containers(&mut self, containers: &[u8]) -> io::Result<()> {
        self.counter = renumber_to(containers, self.counter, &mut self.inner)?;
        Ok(())
    }

    /// Writes the queued records and the EOF container, then flushes.
    pub(crate) fn finish(mut self) -> anyhow::Result<()> {
        self.flush_pending()?;
        self.inner.write_all(&EOF_CONTAINER)?;
        self.inner.flush()?;
        Ok(())
    }
}

/// Block header `(compression_method = Raw, content_type = SliceHeader)` of an
/// uncompressed CRAM slice header block.
const RAW_SLICE_HEADER: [u8; 2] = [0, 2];

/// One piece of a container's block payload after slice-header renumbering:
/// either an unmodified slice of the source container or a rewritten slice
/// header block.
enum BlockPart<'a> {
    Raw(&'a [u8]),
    Rewritten(Vec<u8>),
}

/// Streams the containers in `src` into `dst` with record counters that start
/// at `counter`: in each container header and in each slice header, whose
/// blocks, slice offsets (landmarks) and checksums are rewritten to match.
/// Returns the counter after the last record.
pub(crate) fn renumber_to(
    mut src: &[u8],
    mut counter: u64,
    dst: &mut impl Write,
) -> io::Result<u64> {
    let mut header_out = Vec::with_capacity(64);
    let mut parts: Vec<BlockPart<'_>> = Vec::with_capacity(8);
    let mut new_landmarks: Vec<usize> = Vec::with_capacity(4);
    while !src.is_empty() {
        let mut header = src;
        let length = usize::try_from(read_i32(&mut header)?).map_err(invalid)?;
        let reference = take_itf8_bytes(&mut header)?;
        let start = take_itf8_bytes(&mut header)?;
        let span = take_itf8_bytes(&mut header)?;
        let record_count = read_itf8(&mut header)?;
        read_ltf8(&mut header)?;
        let base_count = read_ltf8(&mut header)?;
        let block_count = read_itf8(&mut header)?;
        let landmark_count = usize::try_from(read_itf8(&mut header)?).map_err(invalid)?;
        let landmarks = (0..landmark_count)
            .map(|_| read_itf8(&mut header).and_then(|n| usize::try_from(n).map_err(invalid)))
            .collect::<io::Result<Vec<_>>>()?;
        take(&mut header, 4)?;
        let data = take(&mut header, length)?;
        src = header;

        parts.clear();
        new_landmarks.clear();
        let mut blocks_len = 0usize;
        let mut slice_counter = counter;
        let mut raw_start: Option<usize> = None;
        let mut rest = data;
        while !rest.is_empty() {
            let offset = data.len() - rest.len();
            let (block_header, content) = read_block(&mut rest)?;
            let block_end = data.len() - rest.len();
            if landmarks.get(new_landmarks.len()) == Some(&offset) {
                if let Some(begin) = raw_start.take() {
                    parts.push(BlockPart::Raw(&data[begin..offset]));
                }
                if block_header.method_and_type != RAW_SLICE_HEADER {
                    return Err(invalid("expected an uncompressed slice header at landmark"));
                }
                new_landmarks.push(blocks_len);
                let mut slice = content;
                let reference = take_itf8_bytes(&mut slice)?;
                let start = take_itf8_bytes(&mut slice)?;
                let span = take_itf8_bytes(&mut slice)?;
                let records = read_itf8(&mut slice)?;
                read_ltf8(&mut slice)?;
                let mut new_content = Vec::with_capacity(content.len() + 8);
                new_content.extend_from_slice(reference);
                new_content.extend_from_slice(start);
                new_content.extend_from_slice(span);
                write_itf8(&mut new_content, records);
                write_ltf8(
                    &mut new_content,
                    i64::try_from(slice_counter).map_err(invalid)?,
                );
                new_content.extend_from_slice(slice);
                let slice_records = u64::try_from(records).map_err(invalid)?;
                slice_counter = slice_counter
                    .checked_add(slice_records)
                    .ok_or_else(|| invalid("record counter overflow"))?;
                let mut block = Vec::with_capacity(new_content.len() + 16);
                write_block(&mut block, block_header, &new_content)?;
                blocks_len = blocks_len
                    .checked_add(block.len())
                    .ok_or_else(|| invalid("container size overflow"))?;
                parts.push(BlockPart::Rewritten(block));
            } else {
                raw_start.get_or_insert(offset);
                blocks_len = blocks_len
                    .checked_add(block_end - offset)
                    .ok_or_else(|| invalid("container size overflow"))?;
            }
        }
        if let Some(begin) = raw_start.take() {
            parts.push(BlockPart::Raw(&data[begin..]));
        }
        if new_landmarks.len() != landmarks.len() {
            return Err(invalid("container landmark did not match a block offset"));
        }
        let expected_counter = counter
            .checked_add(u64::try_from(record_count).map_err(invalid)?)
            .ok_or_else(|| invalid("record counter overflow"))?;
        if slice_counter != expected_counter {
            return Err(invalid(
                "slice record counts do not match container record count",
            ));
        }

        header_out.clear();
        header_out.extend_from_slice(&i32::try_from(blocks_len).map_err(invalid)?.to_le_bytes());
        header_out.extend_from_slice(reference);
        header_out.extend_from_slice(start);
        header_out.extend_from_slice(span);
        write_itf8(&mut header_out, record_count);
        write_ltf8(&mut header_out, i64::try_from(counter).map_err(invalid)?);
        write_ltf8(&mut header_out, base_count);
        write_itf8(&mut header_out, block_count);
        write_itf8(
            &mut header_out,
            i32::try_from(new_landmarks.len()).map_err(invalid)?,
        );
        for &landmark in &new_landmarks {
            write_itf8(&mut header_out, i32::try_from(landmark).map_err(invalid)?);
        }
        let crc = crc32(&header_out);
        header_out.extend_from_slice(&crc.to_le_bytes());
        dst.write_all(&header_out)?;
        for part in &parts {
            match part {
                BlockPart::Raw(bytes) => dst.write_all(bytes)?,
                BlockPart::Rewritten(bytes) => dst.write_all(bytes)?,
            }
        }
        counter = expected_counter;
    }
    Ok(counter)
}

/// Copies the containers in `src` to `dst` with record counters starting at
/// `counter` (`renumber_to`).
#[cfg(test)]
pub(crate) fn renumber(src: &[u8], counter: u64, dst: &mut Vec<u8>) -> io::Result<u64> {
    renumber_to(src, counter, dst)
}

/// The fixed fields of a block header: compression method, content type and
/// content ID, kept as encoded.
struct BlockHeader<'a> {
    method_and_type: &'a [u8],
    content_id: &'a [u8],
}

/// Reads one block, returning its header fields and its stored content. The
/// sizes and the checksum are dropped; `write_block` recomputes them.
fn read_block<'a>(src: &mut &'a [u8]) -> io::Result<(BlockHeader<'a>, &'a [u8])> {
    let method_and_type = take(src, 2)?;
    let content_id = take_itf8_bytes(src)?;
    let stored = usize::try_from(read_itf8(src)?).map_err(invalid)?;
    read_itf8(src)?;
    let content = take(src, stored)?;
    take(src, 4)?;
    Ok((
        BlockHeader {
            method_and_type,
            content_id,
        },
        content,
    ))
}

/// Writes a raw (uncompressed) block with `content`.
fn write_block(dst: &mut Vec<u8>, header: BlockHeader<'_>, content: &[u8]) -> io::Result<()> {
    let start = dst.len();
    dst.extend_from_slice(header.method_and_type);
    dst.extend_from_slice(header.content_id);
    let size = i32::try_from(content.len()).map_err(invalid)?;
    write_itf8(dst, size);
    write_itf8(dst, size);
    dst.extend_from_slice(content);
    let crc = crc32(&dst[start..]);
    dst.extend_from_slice(&crc.to_le_bytes());
    Ok(())
}

fn crc32(bytes: &[u8]) -> u32 {
    let mut crc = libdeflater::Crc::new();
    crc.update(bytes);
    crc.sum()
}

fn invalid<E: std::fmt::Display>(e: E) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!("invalid CRAM container: {e}"),
    )
}

fn take<'a>(src: &mut &'a [u8], n: usize) -> io::Result<&'a [u8]> {
    if src.len() < n {
        return Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            "truncated CRAM container",
        ));
    }
    let (head, tail) = src.split_at(n);
    *src = tail;
    Ok(head)
}

fn read_i32(src: &mut &[u8]) -> io::Result<i32> {
    let b = take(src, 4)?;
    Ok(i32::from_le_bytes([b[0], b[1], b[2], b[3]]))
}

/// The byte length of the ITF8 integer that opens with `first`.
fn itf8_len(first: u8) -> usize {
    match first.leading_ones() {
        0 => 1,
        1 => 2,
        2 => 3,
        3 => 4,
        _ => 5,
    }
}

/// The byte length of the LTF8 integer that opens with `first`.
fn ltf8_len(first: u8) -> usize {
    (first.leading_ones() as usize + 1).min(9)
}

fn take_itf8_bytes<'a>(src: &mut &'a [u8]) -> io::Result<&'a [u8]> {
    let first = *src.first().ok_or_else(|| invalid("missing ITF8 integer"))?;
    take(src, itf8_len(first))
}

fn read_itf8(src: &mut &[u8]) -> io::Result<i32> {
    let b = take_itf8_bytes(src)?;
    let n = match b.len() {
        1 => u32::from(b[0]),
        2 => (u32::from(b[0] & 0x3f) << 8) | u32::from(b[1]),
        3 => (u32::from(b[0] & 0x1f) << 16) | (u32::from(b[1]) << 8) | u32::from(b[2]),
        4 => {
            (u32::from(b[0] & 0x0f) << 24)
                | (u32::from(b[1]) << 16)
                | (u32::from(b[2]) << 8)
                | u32::from(b[3])
        },
        _ => {
            (u32::from(b[0] & 0x0f) << 28)
                | (u32::from(b[1]) << 20)
                | (u32::from(b[2]) << 12)
                | (u32::from(b[3]) << 4)
                | u32::from(b[4] & 0x0f)
        },
    };
    Ok(n as i32)
}

fn read_ltf8(src: &mut &[u8]) -> io::Result<i64> {
    let first = *src.first().ok_or_else(|| invalid("missing LTF8 integer"))?;
    let len = ltf8_len(first);
    let b = take(src, len)?;
    let mut n: u64 = u64::from(first) & (0xff >> len);
    for &byte in &b[1..] {
        n = (n << 8) | u64::from(byte);
    }
    Ok(n as i64)
}

fn write_itf8(dst: &mut Vec<u8>, n: i32) {
    let u = n as u32;
    if u >> 7 == 0 {
        dst.push(u as u8);
    } else if u >> 14 == 0 {
        dst.extend_from_slice(&((u as u16) | 0x8000).to_be_bytes());
    } else if u >> 21 == 0 {
        dst.extend_from_slice(&(u | 0xc0_0000).to_be_bytes()[1..]);
    } else if u >> 28 == 0 {
        dst.extend_from_slice(&(u | 0xe000_0000).to_be_bytes());
    } else {
        dst.push(0xf0 | ((u >> 28) as u8));
        dst.push((u >> 20) as u8);
        dst.push((u >> 12) as u8);
        dst.push((u >> 4) as u8);
        dst.push((u & 0x0f) as u8);
    }
}

fn write_ltf8(dst: &mut Vec<u8>, n: i64) {
    let u = n as u64;
    let len = (1..=8).find(|&len| u >> (7 * len) == 0).unwrap_or(9);
    if len == 9 {
        dst.push(0xff);
        dst.extend_from_slice(&u.to_be_bytes());
        return;
    }
    let bytes = u.to_be_bytes();
    let start = 8 - len;
    let marker = !(0xffu8 >> (len - 1));
    dst.push(bytes[start] | marker);
    dst.extend_from_slice(&bytes[start + 1..]);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn itf8_round_trips() {
        for n in [
            0,
            1,
            127,
            128,
            16_383,
            16_384,
            2_097_151,
            2_097_152,
            268_435_455,
            268_435_456,
            i32::MAX,
            -1,
            i32::MIN,
        ] {
            let mut buf = Vec::new();
            write_itf8(&mut buf, n);
            assert_eq!(buf.len(), itf8_len(buf[0]), "{n}");
            assert_eq!(read_itf8(&mut &buf[..]).unwrap(), n, "{n}");
        }
    }

    #[test]
    fn ltf8_round_trips() {
        for n in [
            0i64,
            1,
            127,
            128,
            16_383,
            16_384,
            (1 << 21) - 1,
            1 << 21,
            (1 << 28) - 1,
            1 << 28,
            (1 << 35) - 1,
            1 << 35,
            (1 << 42) - 1,
            1 << 42,
            (1 << 49) - 1,
            1 << 49,
            (1 << 56) - 1,
            1 << 56,
            i64::MAX,
            -1,
            i64::MIN,
        ] {
            let mut buf = Vec::new();
            write_ltf8(&mut buf, n);
            assert_eq!(buf.len(), ltf8_len(buf[0]), "{n}");
            assert_eq!(read_ltf8(&mut &buf[..]).unwrap(), n, "{n}");
        }
    }

    /// Builds a valid single-slice CRAM container holding `count` unmapped
    /// records (without file header or EOF container).
    fn sample_container(count: usize) -> Vec<u8> {
        use noodles_sam::alignment::RecordBuf;
        use noodles_sam::alignment::record::Flags;

        let header = sam::Header::default();
        encode_batch(&header, |enc| {
            for i in 0..count {
                let mut rec = RecordBuf::default();
                *rec.flags_mut() = Flags::UNMAPPED;
                *rec.name_mut() = Some(format!("r{i}").into_bytes().into());
                *rec.sequence_mut() = b"ACGTACGT".to_vec().into();
                *rec.quality_scores_mut() = vec![30; 8].into();
                enc.push(&rec)?;
            }
            Ok(())
        })
        .unwrap()
    }

    /// Combines two single-slice containers into one two-slice container so
    /// multi-slice landmark and slice-counter renumbering is exercised.
    fn two_slice_container(first_count: usize, second_count: usize) -> Vec<u8> {
        struct ParsedContainer<'a> {
            reference: &'a [u8],
            start: &'a [u8],
            span: &'a [u8],
            rec_count: i32,
            bases: i64,
            blk_count: i32,
            lms: Vec<usize>,
            data: &'a [u8],
        }
        fn parse(mut src: &[u8]) -> ParsedContainer<'_> {
            let len = usize::try_from(read_i32(&mut src).unwrap()).unwrap();
            let reference = take_itf8_bytes(&mut src).unwrap();
            let start = take_itf8_bytes(&mut src).unwrap();
            let span = take_itf8_bytes(&mut src).unwrap();
            let rec_count = read_itf8(&mut src).unwrap();
            let _counter = read_ltf8(&mut src).unwrap();
            let bases = read_ltf8(&mut src).unwrap();
            let blk_count = read_itf8(&mut src).unwrap();
            let lm_count = usize::try_from(read_itf8(&mut src).unwrap()).unwrap();
            let mut lms = Vec::new();
            for _ in 0..lm_count {
                lms.push(usize::try_from(read_itf8(&mut src).unwrap()).unwrap());
            }
            take(&mut src, 4).unwrap();
            let data = take(&mut src, len).unwrap();
            ParsedContainer {
                reference,
                start,
                span,
                rec_count,
                bases,
                blk_count,
                lms,
                data,
            }
        }
        let a_bytes = sample_container(first_count);
        let b_bytes = sample_container(second_count);
        let a = parse(&a_bytes);
        let b = parse(&b_bytes);
        let slice_b = &b.data[b.lms[0]..];
        let mut combined_blocks = Vec::new();
        combined_blocks.extend_from_slice(a.data);
        let second_landmark = combined_blocks.len();
        combined_blocks.extend_from_slice(slice_b);
        let mut hdr = Vec::new();
        hdr.extend_from_slice(&(combined_blocks.len() as i32).to_le_bytes());
        hdr.extend_from_slice(a.reference);
        hdr.extend_from_slice(a.start);
        hdr.extend_from_slice(a.span);
        write_itf8(&mut hdr, a.rec_count + b.rec_count);
        write_ltf8(&mut hdr, 0);
        write_ltf8(&mut hdr, a.bases + b.bases);
        write_itf8(&mut hdr, a.blk_count + b.blk_count - 1);
        write_itf8(&mut hdr, 2);
        write_itf8(&mut hdr, a.lms[0] as i32);
        write_itf8(&mut hdr, second_landmark as i32);
        let crc = crc32(&hdr);
        hdr.extend_from_slice(&crc.to_le_bytes());
        hdr.extend_from_slice(&combined_blocks);
        hdr
    }

    #[test]
    fn renumber_updates_multi_container_and_multi_slice_across_ltf8_widths() {
        let header = sam::Header::default();
        let multi = two_slice_container(3, 5);
        let single = sample_container(4);
        let mut input = Vec::new();
        input.extend_from_slice(&multi);
        input.extend_from_slice(&single);

        for start in [0u64, 127, 16_383, 2_097_151, (1 << 28) - 2, (1 << 49) - 2] {
            let mut file = Vec::new();
            cram_writer(&mut file).write_header(&header).unwrap();
            let end = renumber(&input, start, &mut file).unwrap();
            assert_eq!(end, start + 12, "start={start}");
            file.extend_from_slice(&EOF_CONTAINER);

            let mut reader = cram::io::Reader::new(&file[..]);
            let read_hdr = reader.read_header().unwrap();
            let mut c = cram::io::reader::Container::default();

            assert_ne!(reader.read_container(&mut c).unwrap(), 0);
            assert_eq!(c.header().record_counter(), start);
            assert_eq!(c.header().record_count(), 8);
            assert_eq!(c.header().landmarks().len(), 2);
            let ch = c.compression_header().unwrap();
            let mut seen = 0;
            for slice in c.slices() {
                let slice = slice.unwrap();
                let (core, ext) = slice.decode_blocks().unwrap();
                let recs = slice
                    .records(
                        noodles_fasta::Repository::default(),
                        &read_hdr,
                        &ch,
                        &core,
                        &ext,
                    )
                    .unwrap();
                seen += recs.len();
            }
            assert_eq!(seen, 8);

            assert_ne!(reader.read_container(&mut c).unwrap(), 0);
            assert_eq!(c.header().record_counter(), start + 8);
            assert_eq!(c.header().record_count(), 4);

            assert_eq!(reader.read_container(&mut c).unwrap(), 0);
        }
    }

    #[test]
    fn renumber_rejects_compressed_slice_header_and_bad_landmarks() {
        let valid = sample_container(3);

        // Corrupt the slice header block's compression method to non-raw (gzip = 1).
        let mut compressed = valid.clone();
        let mut hdr = &valid[..];
        let _len = read_i32(&mut hdr).unwrap();
        for _ in 0..3 {
            take_itf8_bytes(&mut hdr).unwrap();
        }
        let _rc = read_itf8(&mut hdr).unwrap();
        let _cnt = read_ltf8(&mut hdr).unwrap();
        let _bc = read_ltf8(&mut hdr).unwrap();
        let _blks = read_itf8(&mut hdr).unwrap();
        let _nl = read_itf8(&mut hdr).unwrap();
        let lm0 = usize::try_from(read_itf8(&mut hdr).unwrap()).unwrap();
        take(&mut hdr, 4).unwrap();
        let data_start = valid.len() - hdr.len();
        compressed[data_start + lm0] = 1;
        let err = renumber(&compressed, 10, &mut Vec::new()).unwrap_err();
        assert!(
            err.to_string().contains("uncompressed slice header"),
            "{err}"
        );

        // Shift landmark 0 off its block boundary so no block matches it.
        let mut bad_lm = Vec::new();
        let mut p = &valid[..];
        let len = read_i32(&mut p).unwrap();
        let r = take_itf8_bytes(&mut p).unwrap();
        let s = take_itf8_bytes(&mut p).unwrap();
        let sp = take_itf8_bytes(&mut p).unwrap();
        let rc = read_itf8(&mut p).unwrap();
        let cnt = read_ltf8(&mut p).unwrap();
        let bc = read_ltf8(&mut p).unwrap();
        let blks = read_itf8(&mut p).unwrap();
        let _nl = read_itf8(&mut p).unwrap();
        let lm0 = read_itf8(&mut p).unwrap();
        take(&mut p, 4).unwrap();
        let data = p;
        bad_lm.extend_from_slice(&len.to_le_bytes());
        bad_lm.extend_from_slice(r);
        bad_lm.extend_from_slice(s);
        bad_lm.extend_from_slice(sp);
        write_itf8(&mut bad_lm, rc);
        write_ltf8(&mut bad_lm, cnt);
        write_ltf8(&mut bad_lm, bc);
        write_itf8(&mut bad_lm, blks);
        write_itf8(&mut bad_lm, 1);
        write_itf8(&mut bad_lm, lm0 + 1);
        let crc = crc32(&bad_lm);
        bad_lm.extend_from_slice(&crc.to_le_bytes());
        bad_lm.extend_from_slice(data);
        let err = renumber(&bad_lm, 10, &mut Vec::new()).unwrap_err();
        assert!(err.to_string().contains("landmark"), "{err}");
    }

    #[test]
    fn container_stream_bounds_read_ahead_and_stops_on_early_drop() {
        use std::sync::atomic::AtomicUsize;

        /// Emits a CRAM header followed by an unbounded stream of identical
        /// containers, counting how many containers were read.
        struct EndlessCram {
            header: Vec<u8>,
            container: Vec<u8>,
            pos: usize,
            in_header: bool,
            containers_read: Arc<AtomicUsize>,
        }

        impl Read for EndlessCram {
            fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
                let src = if self.in_header {
                    &self.header
                } else {
                    &self.container
                };
                let n = out.len().min(src.len() - self.pos);
                out[..n].copy_from_slice(&src[self.pos..self.pos + n]);
                self.pos += n;
                if self.pos == src.len() {
                    self.pos = 0;
                    if self.in_header {
                        self.in_header = false;
                    } else {
                        self.containers_read.fetch_add(1, Ordering::Relaxed);
                    }
                }
                Ok(n)
            }
        }

        let header = sam::Header::default();
        let mut header_bytes = Vec::new();
        cram_writer(&mut header_bytes)
            .write_header(&header)
            .unwrap();
        let container = sample_container(4);
        let containers_read = Arc::new(AtomicUsize::new(0));
        let source = EndlessCram {
            header: header_bytes,
            container,
            pos: 0,
            in_header: true,
            containers_read: Arc::clone(&containers_read),
        };
        let mut reader = cram::io::Reader::new(BufReader::with_capacity(
            1 << 16,
            Box::new(source) as Box<dyn Read + Send>,
        ));
        let parsed = reader.read_header().unwrap();
        let mut stream = ContainerStream::start(reader, parsed, 2);
        let mut one = [0u8; 4];
        stream.read_exact(&mut one).unwrap();
        // Give background threads a moment to fill the bounded window.
        thread::sleep(std::time::Duration::from_millis(50));
        // Window is `workers * 2 = 4` containers (plus at most 1 in progress
        // plus BufReader lookahead), never unbounded.
        let before_drop = containers_read.load(Ordering::Relaxed);
        assert!(before_drop <= 20, "read-ahead was unbounded: {before_drop}");
        drop(stream);
        thread::sleep(std::time::Duration::from_millis(50));
        let after_drop = containers_read.load(Ordering::Relaxed);
        thread::sleep(std::time::Duration::from_millis(50));
        let settled = containers_read.load(Ordering::Relaxed);
        assert_eq!(after_drop, settled, "reader thread did not stop after drop");
    }

    #[test]
    fn container_stream_fuses_after_error() {
        let header = sam::Header::default();
        let mut file = Vec::new();
        cram_writer(&mut file).write_header(&header).unwrap();
        // Truncate right after the header so container 0 fails with EOF.
        file.extend_from_slice(&[0x10, 0x00, 0x00, 0x00]);
        let mut reader = cram::io::Reader::new(BufReader::with_capacity(
            4096,
            Box::new(io::Cursor::new(file)) as Box<dyn Read + Send>,
        ));
        let parsed = reader.read_header().unwrap();
        let mut stream = ContainerStream::start(reader, parsed, 0);
        let mut buf = [0u8; 16];
        assert!(stream.read(&mut buf).is_err());
        assert_eq!(stream.read(&mut buf).unwrap(), 0);
    }

    #[test]
    fn container_stream_reads_cleanly_past_eof() {
        let header = sam::Header::default();
        let mut file = Vec::new();
        cram_writer(&mut file).write_header(&header).unwrap();
        file.extend_from_slice(&sample_container(4));
        file.extend_from_slice(&EOF_CONTAINER);
        for workers in [0, 2] {
            let mut reader = cram::io::Reader::new(BufReader::with_capacity(
                4096,
                Box::new(io::Cursor::new(file.clone())) as Box<dyn Read + Send>,
            ));
            let parsed = reader.read_header().unwrap();
            let mut stream = ContainerStream::start(reader, parsed, workers);
            let mut drained = Vec::new();
            stream.read_to_end(&mut drained).unwrap();
            assert!(!drained.is_empty());
            let mut extra = [0u8; 16];
            assert_eq!(stream.read(&mut extra).unwrap(), 0);
        }
    }
}
