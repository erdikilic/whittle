//! BGZF block encoding over libdeflate: one compressor per thread reused across
//! blocks, the block framing, and a streaming writer for sequential output.

use std::cell::RefCell;
use std::io::{self, Read, Write};

use libdeflater::{CompressionLvl, Compressor, Crc};

/// Largest uncompressed payload of one block, the htslib block size. A block
/// of this size fits the 16-bit `BSIZE` field even when stored uncompressed.
pub(crate) const BLOCK_PAYLOAD: usize = 0xff00;

/// The gzip header with the `BC` extra subfield.
const HEADER_SIZE: usize = 18;

/// CRC-32 and uncompressed size.
const TRAILER_SIZE: usize = 8;

/// The empty block every BGZF stream ends with.
pub(crate) const EOF_BLOCK: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00,
    0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

/// Returns the DEFLATE level for `level`, or an error naming the accepted range.
pub(crate) fn compression_level(level: u8) -> anyhow::Result<CompressionLvl> {
    if level > 9 {
        anyhow::bail!("invalid BGZF compression level {level} (expected 0-9)");
    }
    CompressionLvl::new(i32::from(level))
        .map_err(|e| anyhow::anyhow!("invalid BGZF compression level {level}: {e:?}"))
}

thread_local! {
    /// The calling thread's compressor and the level it was built for.
    static COMPRESSOR: RefCell<Option<(CompressionLvl, Compressor)>> = const { RefCell::new(None) };
}

/// Runs `f` with the calling thread's compressor at `level`, building one on
/// first use or when the level changes.
fn with_compressor<T>(level: CompressionLvl, f: impl FnOnce(&mut Compressor) -> T) -> T {
    COMPRESSOR.with(|slot| {
        let mut slot = slot.borrow_mut();
        if !matches!(slot.as_ref(), Some((l, _)) if *l == level) {
            *slot = Some((level, Compressor::new(level)));
        }
        let (_, compressor) = slot.as_mut().expect("The compressor was set above");
        f(compressor)
    })
}

/// Appends `data` to `out` as complete blocks at `level`. Empty `data`
/// appends nothing.
pub(crate) fn encode(level: u8, data: &[u8], out: &mut Vec<u8>) -> io::Result<()> {
    let level = compression_level(level).map_err(io::Error::other)?;
    with_compressor(level, |compressor| {
        for payload in data.chunks(BLOCK_PAYLOAD) {
            encode_block(compressor, payload, out)?;
        }
        Ok(())
    })
}

/// Appends one block holding `payload` to `out`.
fn encode_block(compressor: &mut Compressor, payload: &[u8], out: &mut Vec<u8>) -> io::Result<()> {
    let start = out.len();
    let data_start = start + HEADER_SIZE;
    let bound = compressor.deflate_compress_bound(payload.len());
    out.resize(data_start + bound, 0);
    let compressed = compressor
        .deflate_compress(payload, &mut out[data_start..])
        .map_err(|e| io::Error::other(format!("BGZF block compression failed: {e:?}")))?;
    out.truncate(data_start + compressed);
    let block_size = HEADER_SIZE + compressed + TRAILER_SIZE;
    let bsize = u16::try_from(block_size - 1)
        .map_err(|_| io::Error::other("BGZF block exceeds 64 KiB"))?
        .to_le_bytes();
    out[start..data_start].copy_from_slice(&[
        0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, b'B', b'C', 0x02,
        0x00, bsize[0], bsize[1],
    ]);
    let mut crc = Crc::new();
    crc.update(payload);
    out.extend_from_slice(&crc.sum().to_le_bytes());
    out.extend_from_slice(&(payload.len() as u32).to_le_bytes());
    Ok(())
}

/// A streaming BGZF writer for a sequential run: bytes stage up to one block
/// payload and are compressed on the writing thread.
pub struct Writer<W: Write> {
    inner: W,
    level: u8,
    staged: Vec<u8>,
    block: Vec<u8>,
}

impl<W: Write> Writer<W> {
    /// Wraps `inner`, compressing at `level`.
    pub(crate) fn new(inner: W, level: u8) -> Self {
        Self {
            inner,
            level,
            staged: Vec::with_capacity(BLOCK_PAYLOAD),
            block: Vec::new(),
        }
    }

    /// Compresses the staged bytes, if any, into one block and writes it.
    fn write_block(&mut self) -> io::Result<()> {
        if self.staged.is_empty() {
            return Ok(());
        }
        self.block.clear();
        encode(self.level, &self.staged, &mut self.block)?;
        self.inner.write_all(&self.block)?;
        self.staged.clear();
        Ok(())
    }

    /// Writes the staged block and returns the destination without an EOF
    /// block, for output that continues with blocks compressed elsewhere.
    pub(crate) fn into_inner(mut self) -> io::Result<W> {
        self.write_block()?;
        Ok(self.inner)
    }

    /// Writes the staged block and the EOF block, flushes the destination and
    /// returns it.
    pub(crate) fn finish(mut self) -> io::Result<W> {
        self.write_block()?;
        self.inner.write_all(&EOF_BLOCK)?;
        self.inner.flush()?;
        Ok(self.inner)
    }
}

impl<W: Write> Write for Writer<W> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let room = BLOCK_PAYLOAD - self.staged.len();
        let n = buf.len().min(room);
        self.staged.extend_from_slice(&buf[..n]);
        if self.staged.len() == BLOCK_PAYLOAD {
            self.write_block()?;
        }
        Ok(n)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.write_block()?;
        self.inner.flush()
    }
}

/// Blocks per compression task of a `ParallelWriter`.
const BLOCKS_PER_TASK: usize = 4;

/// The compressed blocks of one staged chunk, one entry per task, in order.
type Compressed = Vec<io::Result<Vec<u8>>>;

/// A BGZF writer that compresses on a pool of its own threads, each reusing
/// its compressor across blocks. Written bytes are staged until they fill
/// `BLOCKS_PER_TASK` blocks per thread; the staged chunk then compresses in
/// parallel while the next chunk is staged, and the blocks are written in
/// order. At most one chunk compresses at a time.
pub(crate) struct ParallelWriter<W: Write> {
    inner: W,
    staged: Vec<u8>,
    chunk: usize,
    level: u8,
    pool: rayon::ThreadPool,
    in_flight: Option<std::sync::mpsc::Receiver<(Vec<u8>, Compressed)>>,
}

impl<W: Write> ParallelWriter<W> {
    /// A writer over `inner` at `level` with `threads` compressing threads.
    pub(crate) fn new(inner: W, level: u8, threads: usize) -> anyhow::Result<Self> {
        compression_level(level)?;
        let threads = threads.max(1);
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .thread_name(|i| format!("bgzf-{i}"))
            .build()?;
        let chunk = threads * BLOCKS_PER_TASK * BLOCK_PAYLOAD;
        Ok(Self {
            inner,
            staged: Vec::with_capacity(chunk),
            chunk,
            level,
            pool,
            in_flight: None,
        })
    }

    /// Waits for the chunk in flight, writes its blocks in order and keeps
    /// its buffer for staging.
    fn write_in_flight(&mut self) -> io::Result<()> {
        let Some(rx) = self.in_flight.take() else {
            return Ok(());
        };
        let (mut spare, tasks) = rx
            .recv()
            .map_err(|_| io::Error::other("a BGZF compression task stopped"))?;
        for blocks in tasks {
            self.inner.write_all(&blocks?)?;
        }
        if self.staged.is_empty() && spare.capacity() > self.staged.capacity() {
            spare.clear();
            self.staged = spare;
        }
        Ok(())
    }

    /// Writes the chunk in flight, then starts compressing the staged bytes.
    fn send_staged(&mut self) -> io::Result<()> {
        use rayon::prelude::*;
        self.write_in_flight()?;
        if self.staged.is_empty() {
            return Ok(());
        }
        let staged = std::mem::replace(&mut self.staged, Vec::with_capacity(self.chunk));
        let level = self.level;
        let (tx, rx) = std::sync::mpsc::sync_channel(1);
        self.pool.spawn(move || {
            let tasks: Compressed = staged
                .par_chunks(BLOCKS_PER_TASK * BLOCK_PAYLOAD)
                .map(|task| {
                    let mut out = Vec::new();
                    encode(level, task, &mut out).map(|()| out)
                })
                .collect();
            let _ = tx.send((staged, tasks));
        });
        self.in_flight = Some(rx);
        Ok(())
    }

    /// Writes the remaining blocks and the EOF block, flushes, and returns
    /// the destination.
    pub(crate) fn finish(mut self) -> io::Result<W> {
        self.send_staged()?;
        self.write_in_flight()?;
        self.inner.write_all(&EOF_BLOCK)?;
        self.inner.flush()?;
        Ok(self.inner)
    }
}

impl<W: Write> Write for ParallelWriter<W> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.staged.extend_from_slice(buf);
        if self.staged.len() >= self.chunk {
            self.send_staged()?;
        }
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        self.send_staged()?;
        self.write_in_flight()?;
        self.inner.flush()
    }
}

/// Passes a BGZF stream through and, at its end, checks that the last 28
/// bytes are the EOF block. A stream cut at a block boundary decodes without
/// error, so a missing EOF block is reported once with a warning, as samtools
/// reports it.
pub(crate) struct EofCheck<R> {
    inner: R,
    tail: [u8; 28],
    filled: usize,
    checked: bool,
}

impl<R> EofCheck<R> {
    pub(crate) fn new(inner: R) -> Self {
        EofCheck {
            inner,
            tail: [0; 28],
            filled: 0,
            checked: false,
        }
    }

    /// Whether a non-empty stream ended without the EOF block; `false` until
    /// the end is read.
    fn missing_eof(&self) -> bool {
        self.checked && self.filled > 0 && self.tail != EOF_BLOCK
    }

    /// Keeps the last 28 bytes seen.
    fn push(&mut self, bytes: &[u8]) {
        let n = self.tail.len();
        if bytes.len() >= n {
            self.tail.copy_from_slice(&bytes[bytes.len() - n..]);
        } else {
            self.tail.copy_within(bytes.len().., 0);
            self.tail[n - bytes.len()..].copy_from_slice(bytes);
        }
        self.filled = (self.filled + bytes.len()).min(n);
    }
}

impl<R: Read> Read for EofCheck<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.inner.read(buf)?;
        if n > 0 {
            self.push(&buf[..n]);
        } else if !buf.is_empty() && !self.checked {
            self.checked = true;
            if self.missing_eof() {
                tracing::warn!(
                    "The BGZF input ends without its end-of-file block; the file may be \
                     truncated, and any reads after the cut are missing"
                );
            }
        }
        Ok(n)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Reads `bytes` through an `EofCheck` in `chunk`-sized reads and reports
    /// whether the marker was missing.
    fn missing_eof(bytes: &[u8], chunk: usize) -> bool {
        let mut check = EofCheck::new(bytes);
        let mut buf = vec![0; chunk];
        while check.read(&mut buf).unwrap() > 0 {}
        check.missing_eof()
    }

    #[test]
    fn parallel_writer_roundtrips_and_ends_with_the_eof_block() {
        let data = sample(9 * BLOCK_PAYLOAD + 17);
        let mut w = ParallelWriter::new(Vec::new(), 4, 2).unwrap();
        for piece in data.chunks(10_000) {
            w.write_all(piece).unwrap();
        }
        let out = w.finish().unwrap();
        assert!(out.ends_with(&EOF_BLOCK));
        assert_eq!(inflate(&out), data);
        let empty = ParallelWriter::new(Vec::new(), 4, 2)
            .unwrap()
            .finish()
            .unwrap();
        assert_eq!(empty, EOF_BLOCK);
    }

    #[test]
    fn eof_check_flags_a_stream_cut_before_the_eof_block() {
        let mut whole = Vec::new();
        encode(4, &sample(3 * BLOCK_PAYLOAD), &mut whole).unwrap();
        let cut = whole.len();
        whole.extend_from_slice(&EOF_BLOCK);
        for chunk in [1, 7, 28, 4096, 1 << 20] {
            assert!(
                !missing_eof(&whole, chunk),
                "complete stream, chunk {chunk}"
            );
            assert!(
                missing_eof(&whole[..cut], chunk),
                "cut stream, chunk {chunk}"
            );
        }
        assert!(
            !missing_eof(&[], 64),
            "an empty stream has no blocks to lose"
        );
    }

    fn inflate(bgzf: &[u8]) -> Vec<u8> {
        let mut out = Vec::new();
        noodles_bgzf::io::Reader::new(bgzf)
            .read_to_end(&mut out)
            .unwrap();
        out
    }

    fn sample(len: usize) -> Vec<u8> {
        (0..len).map(|i| b"ACGT"[(i * 7 + i / 13) % 4]).collect()
    }

    #[test]
    fn eof_block_matches_the_reference_stream_end() {
        let reference = noodles_bgzf::io::Writer::new(Vec::new()).finish().unwrap();
        assert_eq!(reference, EOF_BLOCK);
    }

    #[test]
    fn encode_splits_at_the_block_payload_and_roundtrips() {
        let data = sample(3 * BLOCK_PAYLOAD + 1);
        let mut out = Vec::new();
        encode(4, &data, &mut out).unwrap();
        out.extend_from_slice(&EOF_BLOCK);
        assert_eq!(inflate(&out), data);
        let mut blocks = 0;
        let mut pos = 0;
        while pos < out.len() {
            assert_eq!(&out[pos..pos + 4], &[0x1f, 0x8b, 0x08, 0x04]);
            let bsize = u16::from_le_bytes([out[pos + 16], out[pos + 17]]) as usize + 1;
            pos += bsize;
            blocks += 1;
        }
        assert_eq!(blocks, 5, "four data blocks and the EOF block");
    }

    #[test]
    fn encode_appends_nothing_for_empty_data_and_stores_at_level_zero() {
        let mut out = Vec::new();
        encode(4, &[], &mut out).unwrap();
        assert!(out.is_empty());
        let data = sample(BLOCK_PAYLOAD);
        encode(0, &data, &mut out).unwrap();
        out.extend_from_slice(&EOF_BLOCK);
        assert_eq!(inflate(&out), data);
    }

    #[test]
    fn compression_level_rejects_values_above_nine() {
        assert!(compression_level(9).is_ok());
        assert!(compression_level(10).is_err());
    }

    #[test]
    fn writer_stages_to_full_blocks_and_finishes_with_eof() {
        let data = sample(2 * BLOCK_PAYLOAD + 100);
        let mut w = Writer::new(Vec::new(), 1);
        for chunk in data.chunks(1000) {
            w.write_all(chunk).unwrap();
        }
        let out = w.finish().unwrap();
        assert!(out.ends_with(&EOF_BLOCK));
        assert_eq!(inflate(&out), data);
    }

    #[test]
    fn writer_into_inner_omits_the_eof_block() {
        let mut w = Writer::new(Vec::new(), 1);
        w.write_all(b"@r1\nACGT\n+\nIIII\n").unwrap();
        let out = w.into_inner().unwrap();
        assert!(!out.ends_with(&EOF_BLOCK));
        let mut with_eof = out;
        with_eof.extend_from_slice(&EOF_BLOCK);
        assert_eq!(inflate(&with_eof), b"@r1\nACGT\n+\nIIII\n");
    }

    #[test]
    fn output_is_detected_as_bgzf() {
        let mut out = Vec::new();
        encode(6, b"@r1\nACGT\n+\nIIII\n", &mut out).unwrap();
        assert!(crate::io::is_bgzf(&out));
    }
}
