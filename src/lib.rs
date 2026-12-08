//! whittle: coordinate-consistent trimming of long-read uBAM and tagged FASTQ.
//!
//! `run` is the library entry point; `cli::parse` builds its `Config`.

pub mod adapter;
pub(crate) mod banner;
pub mod cli;
pub mod config;
pub mod filter;
pub(crate) mod guards;
pub mod io;
pub mod mods;
pub mod obs;
pub mod qual;
pub mod record;
pub mod split;
pub mod summary;
pub mod tagfilter;
pub mod trim;
pub mod workflow;

use std::borrow::Cow;
use std::io::{BufReader, Read};
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::Instant;

use anyhow::Context as _;

pub use self::banner::command_line;
pub use self::config::Config;
use self::io::Format;

/// Runs one trimming job. A directory input selects folder-merge mode (every
/// read file in it is merged into one output); any other input is a single file
/// or stdin. FASTQ and unaligned BAM are supported.
///
/// `obs` drives progress and end-of-run output; library callers pass
/// `obs::ProgressHandle::disabled()`.
pub fn run(cfg: Config, obs: &mut obs::ProgressHandle) -> anyhow::Result<()> {
    let mut cfg = cfg;
    let dir = cfg
        .io
        .input
        .as_deref()
        .filter(|p| p.is_dir())
        .map(Path::to_path_buf);
    let result = match dir {
        Some(dir) => run_folder(&dir, &mut cfg, obs),
        None => run_single(&mut cfg, obs),
    };
    // `announce` drains the parse-time advisories as it prints them. A setup
    // failure ahead of the banner leaves them pending, and they print here so an
    // early error never hides a skipped FASTA entry or a rejected `WHITTLE_LOG`.
    emit_advisories(&mut cfg.advisories);
    result
}

/// Runs single-file (or stdin) mode: detects the format, announces, and
/// dispatches.
fn run_single(cfg: &mut Config, obs: &mut obs::ProgressHandle) -> anyhow::Result<()> {
    let setup_start = Instant::now();
    guards::guard_output_collisions(cfg, &[])?;
    guard_split_outputs(cfg, &[])?;

    let in_path = cfg.io.input.clone();
    let in_path = in_path.as_deref();

    // The total input byte count, known for a regular file, gives the banner
    // its input size and the periodic progress line its percentage and ETA;
    // stdin, a pipe or a process substitution has no size, so `None` leaves
    // them out (see `obs::ProgressHandle::start`).
    let total: Option<u64> = in_path
        .and_then(|p| std::fs::metadata(p).ok())
        .filter(std::fs::Metadata::is_file)
        .map(|m| m.len());

    // Created before the reader so one `Arc` is shared by `CountingReader`, the
    // workflow call, and `obs.start`.
    let counters = Arc::new(workflow::Counters::default());

    // The input (file or stdin) is opened before format detection so the sniffed
    // bytes are kept: whatever detection consumes is chained back in front of
    // the stream through a `Cursor` before the reader is built. `CountingReader`
    // sits innermost, so sniffed bytes are counted once.
    let raw: Box<dyn Read + Send> = match in_path {
        Some(p) => Box::new(
            std::fs::File::open(p).with_context(|| format!("opening input {}", p.display()))?,
        ),
        None => Box::new(std::io::stdin()),
    };
    let raw: Box<dyn Read + Send> =
        Box::new(io::counting::CountingReader::new(raw, counters.clone()));
    let mut source: Box<dyn Read + Send> = Box::new(BufReader::new(raw));

    let in_fmt = match cfg.io.in_format {
        // A forced format is checked against the stream: a wrong `--input-format`
        // would otherwise read zero records and exit 0, or fail inside a
        // decoder with a message that names no flag.
        Some(forced) => {
            let (detected, replayed) = detect_format(in_path, source).with_context(|| {
                format!(
                    "--input-format {} but the input does not look like {}",
                    forced.label(),
                    forced.label()
                )
            })?;
            source = replayed;
            // A BGZF stream accepted under `fastq-gz` is read as plain gzip:
            // the multi-member gzip decoder reads BGZF and plain members
            // alike, so a stream that joins both kinds decodes whole.
            match detected {
                None => forced,
                Some(d) if io::forced_format_accepts(forced, d) => forced,
                Some(d) => anyhow::bail!(
                    "--input-format {} but the input is {}; drop the flag or pass \
                     --input-format {}",
                    forced.label(),
                    d.label(),
                    d.flag_value()
                ),
            }
        },
        None => match in_path.and_then(io::from_extension) {
            // A `.gz` extension covers both plain gzip and BGZF; the first block
            // header decides, and BGZF gets a block-parallel decode share.
            Some(Format::FastqGz) => io::probe_gz(&mut source)?,
            Some(f) => f,
            None => {
                let (fmt, replayed) =
                    detect_format(in_path, source).context("cannot determine input format")?;
                source = replayed;
                fmt.ok_or_else(|| {
                    anyhow::anyhow!("cannot determine input format; pass --input-format")
                })?
            },
        },
    };

    // Advisory only: an explicit `--input-format` or `--output-format` decides the
    // format, and a disagreement with the path's extension (`--output-format fastq`
    // on an `out.fastq.gz` path) is reported as a warning. Skipped for stdin,
    // stdout, and paths without an extension. Only the check runs here; both
    // warnings are logged after the banner with the other advisories.
    let mismatch_warn = io::input_format_mismatch_warning(cfg.io.in_format, in_path);
    let out_mismatch_warn = io::format_mismatch_warning(
        "--output-format",
        cfg.io.out_format,
        cfg.io.output.as_deref(),
    );

    let out_fmt = cfg
        .io
        .out_format
        .unwrap_or_else(|| io::resolve_output(cfg.io.output.as_deref(), in_fmt));

    // Hard error before any writer or output file is created: BAM or gzipped
    // bytes are refused on an interactive terminal.
    guards::guard_stdout_binary(cfg, out_fmt)?;
    // Detection has classified the stream, so a piped or extensionless FASTQ
    // reaches the same refusal `cli::parse` applies to a named one.
    guards::guard_fastq_to_bam(in_fmt, out_fmt)?;

    tracing::debug!(
        stage = "setup",
        format = in_fmt.label(),
        elapsed_ms = setup_start.elapsed().as_millis() as u64,
        "Input format detected"
    );

    let budget = plan_budget(
        cfg,
        match in_fmt {
            Format::FastqBgzf | Format::Bam => config::Decode::Blocks,
            Format::Cram => config::Decode::Containers,
            Format::FastqGz => config::Decode::Stream,
            Format::Fastq => config::Decode::Inline,
        },
    );

    let mut warnings: Vec<String> = Vec::new();
    warnings.extend(mismatch_warn);
    warnings.extend(out_mismatch_warn);
    if cfg.io.out_format.is_none() {
        warnings.extend(io::unknown_extension_warning(
            cfg.io.output.as_deref(),
            out_fmt,
        ));
    }
    if is_no_op(cfg, in_fmt == out_fmt) {
        warnings.push(NO_OP_WARNING.to_string());
    }
    announce(
        cfg,
        obs,
        counters.clone(),
        &Startup {
            input_line: match (in_path, total) {
                (Some(p), Some(size)) => {
                    format!("Input: {} ({})", p.display(), obs::human_bytes(size))
                },
                (Some(p), None) => format!("Input: {}", p.display()),
                (None, _) => "Input: <stdin>".to_string(),
            },
            total,
            in_fmt,
            out_fmt,
            budget,
            warnings,
        },
    );

    let session = Session::begin(cfg, budget, counters, in_fmt, out_fmt);
    session.dispatch(cfg, obs, in_fmt, out_fmt, Source::Stream(source))
}

/// Runs folder-merge mode (`-i <dir>`): classifies the directory into one
/// format family, then merges its read files into a single trimmed output
/// through the same dispatch as the single-file path.
fn run_folder(dir: &Path, cfg: &mut Config, obs: &mut obs::ProgressHandle) -> anyhow::Result<()> {
    // `--input-format` is inert for a directory, whose family is decided per file
    // by extension, so a warning is queued below.
    let folder_in_format_ignored = cfg.io.in_format.is_some();

    // `classify` hard-errors when `-o` names a read file inside `-i <dir>`:
    // overwriting real input or stale prior output while merging the rest is
    // silent data loss. The guard then checks every other written file against
    // every member.
    let (family, paths) = io::dir::classify(dir, cfg.io.output.as_deref())?;
    guards::guard_output_collisions(cfg, &paths)?;
    guard_split_outputs(cfg, &paths)?;
    let family_fmt = match family {
        io::dir::Family::Fastq => Format::Fastq,
        // A folder of CRAM files only reads, and by default writes, as CRAM.
        io::dir::Family::Bam
            if paths
                .iter()
                .all(|p| io::from_extension(p) == Some(Format::Cram)) =>
        {
            Format::Cram
        },
        io::dir::Family::Bam => Format::Bam,
    };
    let out_fmt = cfg
        .io
        .out_format
        .unwrap_or_else(|| io::resolve_output(cfg.io.output.as_deref(), family_fmt));
    guards::guard_stdout_binary(cfg, out_fmt)?;
    guards::guard_fastq_to_bam(family_fmt, out_fmt)?;

    // A `.gz` member is BGZF when its first block header says so. Members are
    // read one at a time, so a plain gzip member inflates on one of the
    // decode workers BGZF members take.
    let decode = if family_fmt.is_alignment() {
        if paths
            .iter()
            .any(|p| io::from_extension(p) == Some(Format::Cram))
        {
            config::Decode::Containers
        } else {
            config::Decode::Blocks
        }
    } else {
        paths
            .iter()
            .map(|p| match io::from_extension(p) {
                Some(Format::FastqBgzf) => config::Decode::Blocks,
                Some(Format::FastqGz) if io::is_bgzf_file(p) => config::Decode::Blocks,
                Some(Format::FastqGz) => config::Decode::Stream,
                _ => config::Decode::Inline,
            })
            .max()
            .unwrap_or(config::Decode::Inline)
    };
    let budget = plan_budget(cfg, decode);
    let counters = Arc::new(workflow::Counters::default());

    // Summed unconditionally, not only when the banner prints: it also gives
    // the periodic progress line its percentage and ETA.
    let total_bytes: u64 = paths
        .iter()
        .filter_map(|p| std::fs::metadata(p).ok())
        .map(|m| m.len())
        .sum();
    tracing::debug!(
        stage = "setup",
        format = family_fmt.label(),
        files = paths.len(),
        "Folder classified"
    );

    let mut warnings: Vec<String> = Vec::new();
    if folder_in_format_ignored {
        warnings.push(
            "--input-format is ignored for a directory input; folder files are classified by \
             extension per file"
                .to_string(),
        );
    }
    warnings.extend(io::format_mismatch_warning(
        "--output-format",
        cfg.io.out_format,
        cfg.io.output.as_deref(),
    ));
    // Every member file's precise format, not the collapsed family: a folder of
    // `.fastq.gz` merged into plain `.fastq` is a conversion.
    let same_format = paths.iter().all(|p| io::from_extension(p) == Some(out_fmt));
    if is_no_op(cfg, same_format) {
        warnings.push(NO_OP_WARNING.to_string());
    }
    announce(
        cfg,
        obs,
        counters.clone(),
        &Startup {
            input_line: format!(
                "Input: {} {} files, {}",
                paths.len(),
                family_fmt.label(),
                obs::human_bytes(total_bytes)
            ),
            total: Some(total_bytes),
            in_fmt: family_fmt,
            out_fmt,
            budget,
            warnings,
        },
    );

    let session = Session::begin(cfg, budget, counters, family_fmt, out_fmt);
    session.dispatch(cfg, obs, family_fmt, out_fmt, Source::Folder(paths))
}

/// Sniffs the input format from the stream's first bytes when neither
/// `--input-format` nor the path extension decides it. Returns the format and the
/// stream with the consumed bytes chained back in front, so the reader built
/// next sees the input from its start.
fn detect_format(
    in_path: Option<&Path>,
    mut source: Box<dyn Read + Send>,
) -> anyhow::Result<(Option<Format>, Box<dyn Read + Send>)> {
    // The probe covers a full BGZF block header (18 bytes), which tells a BAM on
    // stdin or under an unknown extension apart from gzipped FASTQ.
    let mut probe = [0u8; 18];
    let n = io::fill(&mut source, &mut probe)?;
    let mut replay = probe[..n].to_vec();
    // An empty stream has no format; the caller decides whether that is an
    // error or a run over zero records.
    if n == 0 {
        return Ok((None, source));
    }
    let fmt = if io::is_bgzf(&replay) {
        let block_size = usize::from(u16::from_le_bytes([replay[16], replay[17]])) + 1;
        if block_size < replay.len() {
            anyhow::bail!("invalid BGZF block size {block_size}");
        }
        replay.resize(block_size, 0);
        source.read_exact(&mut replay[n..]).with_context(|| {
            format!(
                "truncated BGZF block in {}",
                in_path.map_or_else(|| "<stdin>".to_string(), |p| p.display().to_string())
            )
        })?;
        io::detect_bgzf_block(&replay)?
    } else {
        io::detect_input(&replay)?
    };
    Ok((
        Some(fmt),
        Box::new(std::io::Cursor::new(replay).chain(source)),
    ))
}

/// Returns the thread budget of a run: compressed input takes its decode
/// workers out of the `-t` budget and the render pool takes the rest.
fn plan_budget(cfg: &Config, decode: config::Decode) -> config::ThreadBudget {
    config::thread_budget(cfg.threads, decode)
}

/// Where the records come from: one stream (a file or stdin, with any sniffed
/// bytes chained back in), or the member files of a folder.
enum Source {
    /// A single byte stream.
    Stream(Box<dyn Read + Send>),
    /// The read files of a directory, in merge order.
    Folder(Vec<PathBuf>),
}

/// The per-run state every dispatch arm shares: the thread split, the live
/// counters, the output label, and the processing-phase clock. One `dispatch`
/// serves both entry points, so every arm settles the configuration and writes
/// the summary file.
struct Session {
    /// The per-stage worker split.
    budget: config::ThreadBudget,
    /// Live counters shared with the reader and the progress ticker.
    counters: Arc<workflow::Counters>,
    /// The output path or `<stdout>`, as shown in the banner and the closer.
    out_desc: String,
    /// Start of the processing phase. Stages run concurrently (read, trim, and
    /// write overlap across threads), so this marks a phase boundary, not a
    /// CPU-time split.
    t0: Instant,
}

impl Session {
    /// Opens the processing phase, after the banner has printed.
    fn begin(
        cfg: &Config,
        budget: config::ThreadBudget,
        counters: Arc<workflow::Counters>,
        in_fmt: Format,
        out_fmt: Format,
    ) -> Self {
        tracing::debug!(
            stage = "dispatch",
            input = in_fmt.label(),
            output = out_fmt.label(),
            threads = cfg.threads,
            decode = budget.decode,
            render = budget.render,
            "Processing started"
        );
        Session {
            budget,
            counters,
            out_desc: banner::output_desc(cfg.io.output.as_deref()),
            t0: Instant::now(),
        }
    }

    /// Runs the workflow for one (input, output) format pair.
    ///
    /// Every arm settles the adapter set before creating the output file: a
    /// discover-only exit (`Ok(None)` from `settle`) returns before any output
    /// is touched, since building the writer first would truncate a pre-existing
    /// `-o` file even though discover-only mode writes no records. The FASTQ-to-BAM
    /// rejection sits before its writer for the same reason, so a rejected run
    /// leaves no 0-byte file behind.
    fn dispatch(
        self,
        cfg: &mut Config,
        obs: &mut obs::ProgressHandle,
        in_fmt: Format,
        out_fmt: Format,
        source: Source,
    ) -> anyhow::Result<()> {
        let members = match &source {
            Source::Folder(paths) => paths.as_slice(),
            Source::Stream(_) => &[],
        };
        let protected = protected_paths(cfg, members);
        let parallel = cfg.threads > 1;
        let level = cfg.compression_level;
        match (in_fmt, out_fmt) {
            (Format::Bam | Format::Cram, Format::Bam | Format::Cram) => {
                note_tags_ignored(cfg, in_fmt, out_fmt);
                let (header, records) = self.bam_reader(source, in_fmt, true)?;
                let mut out_header = io::bam::provenance_header(
                    header,
                    cfg.threads <= 1 || cfg.ordered,
                    &command_line(std::env::args_os()),
                );
                let rejects = self.start_rejects(cfg, out_fmt, Some(&out_header))?;
                let records = self.tag_filtered_bam(cfg, records, out_fmt);
                let Some(records) = settle(
                    records,
                    cfg,
                    self.budget,
                    self.counters.as_ref(),
                    adapter::resolve::bam_seq,
                    adapter::resolve::bam_sample_weight,
                )?
                else {
                    return Ok(());
                };
                io::bam::merge_trim_mode(&mut out_header, cfg.trim_classes);
                let header = out_header.clone();
                let mut sinks = output_sinks(cfg, protected, move |path, capacity| {
                    if out_fmt == Format::Cram {
                        io::bam::cram_writer_with_capacity(path, &header, capacity)
                    } else {
                        io::bam::writer_with_capacity(path, &header, parallel, level, capacity)
                    }
                })?;
                let codec = if out_fmt == Format::Cram {
                    io::bam::OutputCodec::Cram
                } else {
                    io::bam::OutputCodec::Bgzf(level)
                };
                let stats = workflow::run_raw_bam(
                    &out_header,
                    records,
                    &mut sinks,
                    codec,
                    cfg,
                    &self.counters,
                )?;
                // Explicit finish (final bgzf block and EOF marker) rather than
                // `Drop`, which discards a `try_finish` error: an I/O failure on
                // the final flush (ENOSPC) would otherwise yield a truncated BAM
                // and a success exit code.
                for (_, sink) in sinks.into_sinks() {
                    sink.finish()?;
                }
                finish_rejects(rejects)?;
                self.finish(obs, &stats, cfg)
            },
            (Format::Bam | Format::Cram, Format::Fastq | Format::FastqGz | Format::FastqBgzf) => {
                let (header, records) = self.bam_reader(source, in_fmt, false)?;
                let rejects = self.start_rejects(cfg, out_fmt, None)?;
                let records = self.tag_filtered_bam(cfg, records, out_fmt);
                let Some(records) = settle(
                    records,
                    cfg,
                    self.budget,
                    self.counters.as_ref(),
                    adapter::resolve::bam_seq,
                    adapter::resolve::bam_sample_weight,
                )?
                else {
                    return Ok(());
                };
                let mut writers = output_sinks(cfg, protected, move |path, capacity| {
                    io::fastq::writer_with_capacity(path, out_fmt, level, parallel, capacity)
                })?;
                let stats = workflow::run_bam_to_fastq(
                    &header,
                    records,
                    &mut writers,
                    io::fastq::block_level(out_fmt, level, parallel),
                    cfg,
                    &self.counters,
                )?;
                for (_, writer) in writers.into_sinks() {
                    writer.finish()?;
                }
                finish_rejects(rejects)?;
                self.finish(obs, &stats, cfg)
            },
            (Format::Fastq | Format::FastqGz | Format::FastqBgzf, Format::Bam | Format::Cram) => {
                anyhow::bail!("FASTQ-to-{} conversion is not supported", out_fmt.label())
            },
            (Format::Fastq | Format::FastqGz | Format::FastqBgzf, _) => {
                let rejects = self.start_rejects(cfg, out_fmt, None)?;
                #[cfg(feature = "paraseq")]
                let mut source = source;
                #[cfg(feature = "paraseq")]
                let sampling = cfg.adapter_infer != config::AdapterInfer::Off
                    || cfg
                        .adapters
                        .as_ref()
                        .is_some_and(|a| !a.adapters.is_empty());
                #[cfg(feature = "paraseq")]
                let paraseq = workflow::paraseq_selected()
                    && !sampling
                    && cfg.split_opts.is_none()
                    && cfg.tag_filters.is_empty()
                    && cfg.threads > 1;
                #[cfg(feature = "paraseq")]
                if let (true, Source::Stream(src)) = (paraseq, &mut source) {
                    let src = std::mem::replace(src, Box::new(std::io::empty()));
                    cfg.render_workers = self.budget.render;
                    let stream: Box<dyn Read + Send> = Box::new(io::fastq::FinalNewline::new(
                        if in_fmt == Format::FastqBgzf {
                            io::fastq::bgzf_byte_stream(src, self.budget.decode)
                        } else {
                            io::fastq::byte_stream(src, in_fmt == Format::FastqGz, true)
                        },
                    ));
                    let mut writer =
                        io::fastq::writer_to(cfg.io.output.as_deref(), out_fmt, level, true)?;
                    let stats = workflow::run_fastq_paraseq(
                        stream,
                        &mut writer,
                        io::fastq::block_level(out_fmt, level, true),
                        cfg,
                        &self.counters,
                    )?;
                    let tagged = self
                        .counters
                        .tagged_fastq
                        .load(std::sync::atomic::Ordering::Relaxed);
                    writer.finish()?;
                    finish_rejects(rejects)?;
                    guards::guard_tag_flags(cfg, in_fmt, tagged)?;
                    if !tagged {
                        note_tags_ignored(cfg, in_fmt, out_fmt);
                    }
                    return self.finish(obs, &stats, cfg);
                }
                let records =
                    self.fastq_reader(source, in_fmt, cfg.threads > 1, cfg.io.input.as_deref());
                let records = self.tag_filtered_fastq(cfg, records);
                let Some(records) = settle(
                    records,
                    cfg,
                    self.budget,
                    self.counters.as_ref(),
                    |r| Cow::Borrowed(r.seq.as_slice()),
                    |r| {
                        (
                            size_of::<record::ReadRecord>()
                                + r.name.capacity()
                                + r.seq.capacity()
                                + r.qual.capacity(),
                            r.seq.len(),
                        )
                    },
                )?
                else {
                    return Ok(());
                };
                let mut writers = output_sinks(cfg, protected, move |path, capacity| {
                    io::fastq::writer_with_capacity(path, out_fmt, level, parallel, capacity)
                })?;
                let stats = workflow::run_fastq(
                    records,
                    &mut writers,
                    io::fastq::block_level(out_fmt, level, parallel),
                    cfg,
                    &self.counters,
                )?;
                let tagged = self
                    .counters
                    .tagged_fastq
                    .load(std::sync::atomic::Ordering::Relaxed);
                for (_, writer) in writers.into_sinks() {
                    writer.finish()?;
                }
                finish_rejects(rejects)?;
                guards::guard_tag_flags(cfg, in_fmt, tagged)?;
                if !tagged {
                    note_tags_ignored(cfg, in_fmt, out_fmt);
                }
                self.finish(obs, &stats, cfg)
            },
        }
    }

    /// Opens the BAM record stream of BAM or CRAM input (`in_fmt`). A stdin
    /// stream's sniffed bytes are chained back into it, so it is read as is
    /// rather than reopened. Only the
    /// first file of a folder contributes its header, so `check_read_groups`
    /// asks the folder reader to reject incompatible read-group definitions;
    /// BAM output only, since FASTQ output writes no header.
    fn bam_reader(
        &self,
        source: Source,
        in_fmt: Format,
        check_read_groups: bool,
    ) -> anyhow::Result<(noodles_sam::Header, io::bam::RawRecordIter)> {
        match source {
            Source::Stream(src) if in_fmt == Format::Cram => {
                io::cram::reader_from(src, self.budget.decode)
            },
            Source::Stream(src) => io::bam::reader_from(src, self.budget.decode),
            Source::Folder(paths) => io::dir::bam_reader(
                &paths,
                self.budget.decode,
                self.counters.clone(),
                check_read_groups,
            ),
        }
    }

    /// Applies the run's tag filters to a raw BAM stream, or returns it as is.
    fn tag_filtered_bam(
        &self,
        cfg: &Config,
        records: io::bam::RawRecordIter,
        out_fmt: Format,
    ) -> io::bam::RawRecordIter {
        if cfg.tag_filters.is_empty() {
            return records;
        }
        let filters = cfg.tag_filters.clone();
        let counters = Arc::clone(&self.counters);
        let cfg = cfg.clone();
        workflow::filter_by_tags(
            records,
            Arc::clone(&self.counters),
            move |rec| filters.keeps(rec),
            |rec| rec.sequence().len(),
            |rec| io::bam::display_name(rec.name().map(AsRef::as_ref)),
            move |rec| {
                if !counters.wants_rejects() {
                    return Ok(());
                }
                let item = if out_fmt.is_alignment() {
                    workflow::bam::tag_filtered_bam(rec, &counters)?
                } else {
                    workflow::bam::tag_filtered_bam_fastq(rec, &cfg, &counters)?
                };
                counters.reject(item)
            },
        )
    }

    /// Opens the rejected output when `--rejected-output` is set, registers its
    /// channel with the counters and returns the writer to finish after the
    /// run. Called before the first record is read, so tag-filtered reads
    /// reach it too. Discover-only mode writes no records, so it neither opens
    /// nor checks the path.
    fn start_rejects(
        &self,
        cfg: &Config,
        out_fmt: Format,
        header: Option<&noodles_sam::Header>,
    ) -> anyhow::Result<Option<workflow::reject::RejectWriter>> {
        let Some(path) = cfg
            .rejected_output
            .as_deref()
            .filter(|_| !cfg.adapter_infer.is_discover_only())
        else {
            return Ok(None);
        };
        let format = workflow::reject::resolve_format(path, out_fmt)?;
        // Rejected records reach the file as they are produced, which keeps
        // the input order on one thread only, whatever `--preserve-order`
        // does for the main output.
        let mut header = header.cloned();
        if cfg.threads > 1
            && let Some(header) = header.as_mut()
        {
            io::bam::mark_unsorted(header);
        }
        // Without `-c`, the file takes the default level of its own format.
        let level = if cfg.compression_level_explicit {
            cfg.compression_level
        } else {
            io::default_compression_level(format)
        };
        let (rejects, writer) =
            workflow::reject::RejectWriter::start(path, format, level, header, cfg.threads.max(1))?;
        self.counters
            .rejects
            .set(rejects)
            .map_err(|_| anyhow::anyhow!("the rejected output was opened twice"))?;
        Ok(Some(writer))
    }

    /// Applies the run's tag filters to a FASTQ stream, or returns it as is.
    /// A header without aux tags offers no tags, so every comparison on it is
    /// false; the input guard reports a plain FASTQ after the run.
    fn tag_filtered_fastq(
        &self,
        cfg: &Config,
        records: Box<dyn Iterator<Item = anyhow::Result<record::ReadRecord>> + Send>,
    ) -> Box<dyn Iterator<Item = anyhow::Result<record::ReadRecord>> + Send> {
        if cfg.tag_filters.is_empty() {
            return records;
        }
        let filters = cfg.tag_filters.clone();
        let counters = Arc::clone(&self.counters);
        workflow::filter_by_tags(
            records,
            Arc::clone(&self.counters),
            move |rec| {
                if !io::tagged::has_aux_tags(&rec.name) {
                    return filters.keeps(&tagfilter::NoTags);
                }
                counters.note_tagged_fastq();
                let fields = rec
                    .name
                    .iter()
                    .position(|&b| b == b'\t')
                    .map_or(&[][..], |t| &rec.name[t + 1..]);
                filters.keeps(&io::tagged::HeaderTags::new(fields)?)
            },
            |rec| rec.seq.len(),
            |rec| {
                String::from_utf8_lossy(
                    rec.name
                        .split(|&b| b == b'\t' || b == b' ')
                        .next()
                        .unwrap_or(&[]),
                )
                .into_owned()
            },
            {
                let counters = Arc::clone(&self.counters);
                move |rec| {
                    if !counters.wants_rejects() {
                        return Ok(());
                    }
                    counters.reject(workflow::reject::RejectItem::Fastq(
                        workflow::tag_filtered_fastq(rec),
                    ))
                }
            },
        )
    }

    /// Opens the FASTQ-family record stream for `in_fmt`. Plain gzip inflates
    /// on its own thread when `threaded`, the thread the budget set aside.
    fn fastq_reader(
        &self,
        source: Source,
        in_fmt: Format,
        threaded: bool,
        input: Option<&Path>,
    ) -> Box<dyn Iterator<Item = anyhow::Result<record::ReadRecord>> + Send> {
        match source {
            Source::Stream(src) => {
                let records = match in_fmt {
                    Format::Fastq => io::fastq::reader_from(src, false, false),
                    Format::FastqGz => io::fastq::reader_from(src, true, threaded),
                    Format::FastqBgzf => io::fastq::reader_from_bgzf(src, self.budget.decode),
                    Format::Bam | Format::Cram => {
                        unreachable!("BAM and CRAM input is dispatched to bam_reader")
                    },
                };
                // Errors name the input file; stdin has no name to give.
                match input {
                    Some(path) => {
                        let name = path.display().to_string();
                        Box::new(
                            records.map(move |rec| rec.with_context(|| format!("reading {name}"))),
                        )
                    },
                    None => records,
                }
            },
            Source::Folder(paths) => {
                io::dir::fastq_records(&paths, self.budget.decode, threaded, self.counters.clone())
            },
        }
    }

    /// Closes out a finished dispatch: logs the phase duration and the
    /// end-of-run summary, writes `--summary-json`, then logs the closer. The
    /// artifact precedes the `Completed` line so a failed write is never
    /// reported after a success line.
    fn finish(
        &self,
        obs: &mut obs::ProgressHandle,
        stats: &workflow::Stats,
        cfg: &Config,
    ) -> anyhow::Result<()> {
        tracing::debug!(
            stage = "dispatch",
            elapsed_ms = self.t0.elapsed().as_millis() as u64,
            reads_in = stats.input_reads,
            reads_out = stats.output_reads,
            bases_in = stats.input_bases,
            bases_out = stats.output_bases,
            "Processing finished"
        );
        let elapsed = obs.finish(stats, cfg);
        if let Some(path) = cfg.summary_json.as_deref() {
            summary::Summary::new(
                cfg,
                stats,
                command_line(std::env::args_os()),
                self.out_desc.clone(),
                elapsed,
            )
            .write(path)?;
        }
        obs.complete(elapsed, &self.out_desc);
        Ok(())
    }
}

/// Settles the configuration for dispatch and returns the record stream.
///
/// Two fields are only knowable here. The adapter set depends on the reads:
/// presence detection samples a prefix and inference discovers from one, so the
/// set is final only after the banner has printed the configured set. The
/// render-pool size comes from the thread budget. Both are assigned in this one
/// place so every dispatch arm sees the same narrowed set and pool size.
///
/// Under `--targets`, the split primers are attached to the resolved set, or to
/// `Config::split_search` when no adapter source is given, and the splitter
/// is built from it. Attaching follows resolution, since resolution replaces
/// the adapter set and would detach them. The splitter's per-key counters are
/// created here too, sized to its keys, and installed on `counters` before
/// any read is processed.
///
/// `Ok(None)` means the run is over without writing records: that is
/// `--adapter-discover-only`, which prints the inferred FASTA and stops.
fn settle<R, I, F>(
    records: I,
    cfg: &mut Config,
    budget: config::ThreadBudget,
    counters: &workflow::Counters,
    seq_of: F,
    weight: impl Fn(&R) -> (usize, usize),
) -> anyhow::Result<Option<Box<dyn Iterator<Item = anyhow::Result<R>> + Send>>>
where
    I: Iterator<Item = anyhow::Result<R>> + Send + 'static,
    R: Send + 'static,
    F: for<'a> Fn(&'a R) -> Cow<'a, [u8]>,
{
    let Some(resolved) = adapter::resolve::resolve(records, cfg, seq_of, weight)? else {
        return Ok(None);
    };
    // Captured before the overwrite: the banner already printed this figure, and
    // the summary reports it alongside what resolution settled on.
    cfg.adapters_configured = cfg.adapters.as_ref().map(|a| a.adapters.len());
    cfg.adapters = resolved.adapters;
    if let Some(opts) = cfg.split_opts.clone() {
        let mut adapters = match cfg.adapters.take() {
            Some(adapters) => adapters,
            // The sheet sequences alone are searched, and no adapter was
            // configured.
            None => match cfg.split_search.clone() {
                Some(search) => {
                    cfg.adapters_configured = Some(0);
                    search
                },
                None => anyhow::bail!(
                    "--targets requires adapter search settings (Config::split_search)"
                ),
            },
        };
        adapters.attach_split(&opts.sheet.primers);
        let splitter = split::Splitter::new(opts, &adapters)?;
        warn_close_primers(&splitter);
        counters
            .split
            .set(split::SplitCounters::new(splitter.keys.names.len()))
            .map_err(|_| anyhow::anyhow!("the split counters were initialized twice"))?;
        cfg.splitter = Some(Arc::new(splitter));
        cfg.adapters = Some(adapters);
    }
    cfg.trim_classes = trim_classes(cfg);
    cfg.render_workers = budget.render;
    Ok(Some(resolved.records))
}

/// Warns for every pair of sheet sequences of different keys closer than
/// `--target-margin` (`Bounds::close_pairs`): reads carrying either sequence
/// cannot be told apart by it.
fn warn_close_primers(splitter: &split::Splitter) {
    let opts = &splitter.opts;
    for &(a, b, distance) in splitter.bounds.close_pairs() {
        tracing::warn!(
            primer_a = %opts.sheet.primers[a].name,
            primer_b = %opts.sheet.primers[b].name,
            distance,
            margin = opts.rules.margin,
            "Target sequences of different keys are closer than --target-margin; their keys \
             may be called ambiguous"
        );
    }
}

/// Returns which sequence classes the resolved adapter set trims, as the
/// `adapter`, `primer` and `barcode` flags of `io::bam::merge_trim_mode`.
/// Under `--target-action retain` the split sheet primers are kept, so their
/// entries count for no class.
fn trim_classes(cfg: &Config) -> [bool; 3] {
    let retain = cfg
        .splitter
        .as_ref()
        .is_some_and(|s| s.opts.action == split::Action::Retain);
    let mut classes = [false; 3];
    let Some(adapters) = cfg.adapters.as_ref() else {
        return classes;
    };
    for (i, adapter) in adapters.adapters.iter().enumerate() {
        if retain && adapters.is_split(i) {
            continue;
        }
        let class = match adapter.role {
            adapter::Role::Adapter => 0,
            adapter::Role::Primer => 1,
            adapter::Role::Barcode => 2,
        };
        classes[class] = true;
    }
    classes
}

/// The resolved facts both entry points announce before processing starts.
struct Startup {
    /// The `Input:` line body: a path and size, `<stdin>`, or a folder's file
    /// count and total size.
    input_line: String,
    /// Input bytes, when known. Gives the periodic progress line its percentage
    /// and ETA; `None` leaves both out.
    total: Option<u64>,
    /// The input format, or a folder's format family.
    in_fmt: Format,
    /// The resolved output format.
    out_fmt: Format,
    /// The per-stage worker split shown in the `Threads:` line.
    budget: config::ThreadBudget,
    /// Advisories specific to this entry point, logged after the shared ones.
    warnings: Vec<String>,
}

/// Prints the startup banner and the deferred advisories, then starts progress.
///
/// The order is the output contract: `whittle {version}` and `Command:` (from
/// `main`), then the resolved config, then every advisory, then live progress,
/// so the run's provenance is at the top of the log.
/// Both entry points call this function, so an advisory is emitted on both
/// paths. Starting progress here rather than at the call sites makes the
/// ordering a property of this function.
fn announce(
    cfg: &mut Config,
    obs: &mut obs::ProgressHandle,
    counters: Arc<workflow::Counters>,
    s: &Startup,
) {
    if obs.shows_lines() {
        tracing::info!("{}", banner::operation_line(s.in_fmt, s.out_fmt));
        tracing::info!("{}", s.input_line);
        tracing::info!(
            "{}",
            banner::output_banner_line(cfg.io.output.as_deref(), s.out_fmt, cfg.compression_level)
        );
        tracing::info!("{}", banner::threads_banner_line(cfg.threads, s.budget));
        if let Some(p) = cfg.rejected_output.as_deref() {
            tracing::info!("Rejected: {}", p.display());
        }
        tracing::info!("{}", banner::filters_and_trim_line(&cfg.filter, &cfg.trim));
        for text in cfg.tag_filters.texts() {
            tracing::info!("Tag filter: {text}");
        }
        if let Some(line) = banner::adapter_banner_line(
            cfg.adapters.as_ref(),
            cfg.adapter_sample,
            cfg.adapter_infer,
        ) {
            tracing::info!("{line}");
        }
    }

    emit_advisories(&mut cfg.advisories);
    if let Some((requested, ncpu)) = cfg.threads_clamped {
        tracing::warn!(
            requested,
            ncpu,
            "Requested -t exceeds the CPU count; using the CPU count"
        );
    }
    for w in &s.warnings {
        tracing::warn!("{w}");
    }

    obs.start(s.total, counters);
}

/// Logs and drains the parse-time diagnostics held by `cli::parse` and
/// `obs::init` until the subscriber exists, so `--quiet` silences them and they
/// carry the standard prefix. Draining makes a second call a no-op, so `run`
/// prints only what the banner did not reach.
fn emit_advisories(advisories: &mut Vec<config::Advisory>) {
    for a in advisories.drain(..) {
        if a.warn {
            tracing::warn!("{}", a.message);
        } else {
            tracing::info!("{}", a.message);
        }
    }
}

/// True when the run neither trims nor filters, so the output mirrors the input
/// apart from format.
///
/// `same_format` is supplied by the caller because the two entry points answer
/// it differently: folder mode's family collapses `.fastq`, `.fastq.gz`, and
/// `.fastq.bgz` into one value, so comparing families there would classify a
/// decompression run as a no-op.
fn is_no_op(cfg: &Config, same_format: bool) -> bool {
    let no_trim = cfg.trim.head == 0 && cfg.trim.tail == 0 && cfg.trim.quality.is_none();
    let pass_through_filter = cfg.filter.min_length <= 1
        && cfg.filter.max_length == usize::MAX
        && cfg.filter.min_qual <= 0.0
        && cfg.filter.max_qual >= 1000.0
        && cfg.filter.max_expected_errors.is_none()
        && cfg.filter.min_gc.is_none()
        && cfg.filter.max_gc.is_none();
    no_trim
        && pass_through_filter
        && cfg.adapters.is_none()
        && cfg.split_opts.is_none()
        && cfg.remove_tags.is_empty()
        && cfg.tag_filters.is_empty()
        && same_format
}

/// Builds the run's output sinks. With one output, `open` builds its sink
/// over `-o` (stdout without one) as key 0. Under an output template, each
/// key's sink is built by `open` over the key's path when its first record
/// arrives, on the writer thread, once `split::route::OpenGuard` has created
/// the path's directories and checked it against `protected` and the paths
/// of earlier keys; a key no record reaches has no file. `open` is given the
/// output buffer capacity: `KEYED_OUTPUT_BUFFER_CAPACITY` for a key's file,
/// since every opened key keeps its buffer to the end of the run.
fn output_sinks<S: 'static>(
    cfg: &Config,
    protected: Vec<(String, PathBuf)>,
    mut open: impl FnMut(Option<&Path>, usize) -> anyhow::Result<S> + Send + 'static,
) -> anyhow::Result<workflow::KeyedSinks<S>> {
    let Some(splitter) = cfg.splitter.as_ref().filter(|s| s.opts.template.is_some()) else {
        return Ok(workflow::KeyedSinks::single(open(
            cfg.io.output.as_deref(),
            io::fastq::OUTPUT_BUFFER_CAPACITY,
        )?));
    };
    let splitter = Arc::clone(splitter);
    let mut guard = split::route::OpenGuard::new(protected, cfg.io.input.is_none());
    Ok(workflow::KeyedSinks::with_opener(Box::new(move |key| {
        let path = splitter.table.path(key);
        guard.admit(&path)?;
        open(Some(&path), KEYED_OUTPUT_BUFFER_CAPACITY)
    })))
}

/// Output buffer of each key's file under an output template, smaller than a
/// single output's, since a barcode panel can open hundreds of files.
const KEYED_OUTPUT_BUFFER_CAPACITY: usize = 128 << 10;

/// Checks, before any input is read, every path an output template without
/// `{barcode}` can expand to: two bins on one path, or a path naming a
/// protected file (`protected_paths`) or aliasing another bin's, stop the
/// run before a file is written. Directories are not created. A template
/// with `{barcode}` is checked per key as its files are opened.
fn guard_split_outputs(cfg: &Config, members: &[PathBuf]) -> anyhow::Result<()> {
    let Some(opts) = cfg.split_opts.as_ref() else {
        return Ok(());
    };
    let Some(template) = opts.template.as_ref().filter(|t| !t.barcode()) else {
        return Ok(());
    };
    let mut guard =
        split::route::OpenGuard::new(protected_paths(cfg, members), cfg.io.input.is_none());
    for path in template.bin_paths(&opts.sheet)? {
        guard.check(&path)?;
    }
    Ok(())
}

/// The files a split output must not overwrite, each with the description
/// an error names it by: the input file or the folder's read files
/// `members`, adapter and split sources, the rejected output and the summary file.
fn protected_paths(cfg: &Config, members: &[PathBuf]) -> Vec<(String, PathBuf)> {
    let mut out: Vec<(String, PathBuf)> = Vec::new();
    if let Some(p) = cfg.io.input.as_deref().filter(|p| !p.is_dir()) {
        out.push(("the input".into(), p.to_path_buf()));
    }
    for p in members {
        out.push(("an input file in the directory".into(), p.clone()));
    }
    if let Some(opts) = &cfg.split_opts {
        out.extend(
            opts.sources
                .iter()
                .map(|p| ("a --targets file".into(), p.clone())),
        );
    }
    for (what, path) in [
        ("the --adapter-fasta file", cfg.adapter_fasta.as_deref()),
        ("the --rejected-output file", cfg.rejected_output.as_deref()),
        ("the --summary-json file", cfg.summary_json.as_deref()),
    ] {
        if let Some(p) = path {
            out.push((what.into(), p.to_path_buf()));
        }
    }
    out
}

/// Finishes the rejected output, if one was opened.
fn finish_rejects(writer: Option<workflow::reject::RejectWriter>) -> anyhow::Result<()> {
    match writer {
        Some(writer) => writer.finish(),
        None => Ok(()),
    }
}

/// Warning for a run that neither trims nor filters.
const NO_OP_WARNING: &str =
    "No trimming or filtering options set; output will mostly mirror the input";

/// Warns when `--fastq-tags` was set to a non-default value (`none` or an
/// explicit list) on a path other than FASTQ output from BAM, CRAM or tagged FASTQ
/// input, where it has no effect. An explicit `all` equals the default and is
/// silent.
fn note_tags_ignored(cfg: &Config, in_fmt: Format, out_fmt: Format) {
    if !matches!(cfg.fastq_tags, config::FastqTags::All) {
        tracing::warn!(
            input = in_fmt.label(),
            output = out_fmt.label(),
            "--fastq-tags applies only to FASTQ output from BAM, CRAM or tagged FASTQ input and is \
             ignored"
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn a_read() -> record::ReadRecord {
        record::ReadRecord {
            name: b"r1".to_vec(),
            seq: b"ACGTACGTACGT".to_vec(),
            qual: vec![40; 12],
        }
    }

    /// `settle` is the one place both dispatch-time fields are written. A
    /// missing `render_workers` assignment would oversubscribe the render pool
    /// or run it single-threaded on the BAM full-window path.
    #[test]
    fn settle_sets_both_dispatch_fields() {
        let mut cfg = base_config();
        cfg.render_workers = 0;
        cfg.adapters = None;
        let budget = config::ThreadBudget {
            decode: 1,
            render: 5,
        };

        let records = vec![Ok(a_read())].into_iter();
        let got = settle(
            records,
            &mut cfg,
            budget,
            &workflow::Counters::default(),
            |r| Cow::Borrowed(r.seq.as_slice()),
            |r| (r.name.len() + r.seq.len() + r.qual.len(), r.seq.len()),
        )
        .expect("Settle succeeds")
        .expect("Records are returned when not in discover-only mode");

        assert_eq!(
            cfg.render_workers, 5,
            "Render pool size comes from the budget"
        );
        assert!(cfg.adapters.is_none(), "No adapters configured stays none");
        assert_eq!(got.count(), 1, "The record stream is handed back intact");
    }

    /// With no adapter work to do, the stream passes through untouched rather
    /// than being buffered.
    #[test]
    fn settle_passes_records_through_when_adapters_are_off() {
        let mut cfg = base_config();
        let budget = config::ThreadBudget {
            decode: 1,
            render: 1,
        };
        let records = (0..7).map(|_| Ok(a_read()));
        let got = settle(
            records,
            &mut cfg,
            budget,
            &workflow::Counters::default(),
            |r| Cow::Borrowed(r.seq.as_slice()),
            |r| (r.name.len() + r.seq.len() + r.qual.len(), r.seq.len()),
        )
        .unwrap()
        .unwrap();
        assert_eq!(got.count(), 7);
    }

    fn base_config() -> Config {
        Config {
            threads: 8,
            quiet: true,
            ..Config::default()
        }
    }
}
