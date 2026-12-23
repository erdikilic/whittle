# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Fixed
- The `ont` and `all` adapter presets hold no 16S or ITS primers. They neither
  trim these primers at the read ends nor split reads at their sites, which lie
  inside every read through an rRNA operon. The primers belong to `mab114`:
  naming it, alone or in a list such as `ont,mab114`, or giving the primers
  with `--adapter-fasta` trims them.

## [1.2.0] - 2026-12-08

### Added
- CRAM input and output. Unaligned CRAM is read and written in every pairing
  BAM supports: CRAM to CRAM, BAM or FASTQ, and BAM to CRAM, from a `.cram`
  path, the `CRAM` magic of a stream (stdin included) or `cram` as the format
  flag. Output is CRAM 3.0 with rANS 4x8 codecs and needs no reference.
  Containers are decoded and encoded on the worker pool, and CRAM input is
  decoded by half of the workers. As under samtools, an unmapped record reads
  back with MAPQ 0 and `RG` follows the other tags. Aligned CRAM is refused.

### Changed
- The minimum supported Rust version is 1.99, which noodles-cram requires.
- BAM input is scanned once per record for legacy tag forms, and a BAM batch
  holds up to 128 records, which lowers CPU time and output size on short
  reads.

## [1.1.0] - 2026-12-08

### Added
- Legacy tag forms are converted on input. The lowercase `Mm`/`Ml`
  modification tags are read as `MM`/`ML`, as htslib reads them, and written
  as `MM`/`ML` with `MN`; beside `MM`/`ML` they are dropped. An integer mean
  quality `qs` is written as a float, recomputed on trimmed reads. HiFi
  kinetics (`fi`, `fp`, `ri`, `rp`) that index the whole CCS read are cut to
  the read's bases by `qs`/`qe`. The run summary counts these reads
  (`warnings.legacy_tags_reads`) and the log reports them at the end of the
  run.
- Linux x86-64 release archives built for x86-64-v4 (suffix `-x86-64-v4`), in
  which the adapter search uses AVX-512. They run only on CPUs with AVX-512 and
  ship beside the x86-64-v3 archives.
- `--targets <SPEC>` (repeatable) assigns every output read, or
  chimera-split segment, to a target and tags it `wt:Z` with the target,
  `unassigned` or `ambiguous`. Each `SPEC` adds a source, merged into one
  sheet: an existing file path (a TSV sheet or annotated FASTA), the preset
  `mab114`, or an inline target `NAME:F:SEQ[,SEQ...]:R:SEQ[,SEQ...]`. A
  target holds a list of forward and a list of reverse sequences located at
  the segment ends, such as primers, barcodes or adapters, in which any
  forward sequence pairs with any reverse sequence: comma-separated lists
  inline and in the TSV `fwd` and `rev` cells, repeated `target=` and
  `end=` entries in a FASTA sheet. The variants of one target, such as the
  primers of a primer mix, never make a read ambiguous. Further inline
  pairs begun by `,F:` or `,R:` form a pool of targets `NAME.1`, `NAME.2`,
  ... in group `NAME`. The preset `mab114` holds the SQK-MAB114.24 16S and
  ITS primer mixes under their ONT names. Sheet sequences are located and
  trimmed with the primers of the adapter search.
  `--target-require` sets which end(s) need a located sequence,
  `--target-margin` the edit-cost margin of an assignment, and
  `--target-action retain` keeps the located sequences instead of trimming
  them. An `-o` template holding `{target}`, `{group}` or `{barcode}`
  writes each key to its own file; without one, every record is tagged and
  written to one output. `--target-discard` drops the `unassigned` or
  `ambiguous` bin instead of writing it. Unassigned segments are counted
  by reason: `no_match`, `missing_end`, `orientation` and `length`.
  Reported per key in the end-of-run log and as an additive `targets`
  object in `--summary-json`.
- The catalog lists the twelve SQK-MAB114.24 primers as ONT ships them,
  under their ONT names, for the `mab114` adapter preset and `--targets
  mab114`: the 16S mix `16S_mix_F`/`16S_mix_R` with its Borrelia, Chlamydia
  and Enterobacteriaceae variants, and the ITS mix `ITS1`/`ITS4` with its
  Fusarium, Malassezia and Pythium variants, in place of the classic 27F,
  1492R and ITS1F; `ITS4` keeps its classic name and sequence, joined by its
  new Pythium variant `ITS4_Pyt`. The marker-gene primers, which decide the
  amplicon judgement, primer pairing and discovery's insert boundary, are
  the twelve kit primers plus the community ITS1F and 22-base 1492R, which
  the kit does not hold; a sequence that matches several at the same cost is
  taken as the one nearest it in length. In the set-wide chance bounds the
  primers of one binding site count as one sequence, at one edit budget, the
  lowest of theirs, so the variants leave the budgets of the other entries
  where one primer per site puts them; each primer of a site also keeps no
  more than its budget with every variant counted separately. The kit's 16S
  mixes are more degenerate than the classic 27F and 1492R, and ITS1 is
  shorter than ITS1F; against a catalog of those four, this raises the pair
  budget of the `PCS114_UMI` pattern by one edit in reads of 8 to 16 kb
  under `ont` and `all`, lowers the interior budget of `MAB_rear` by one
  edit in the same reads under `all`, raises that of `RNA004_rear` by one
  edit in reads of 32 to 64 kb under `all`, and under `mab114` alone,
  where the kit's primers take the adapter role and join no chance family,
  moves the interior budget of `LSK109_front` and `MAB_rear` by one edit in
  two read-length classes each and of `LSK109_rear` by one edit in one
  read-length class. Every other budget outside the kit primers stays as
  that catalog sets it.
- `--update-moves` rewrites the ONT signal tags on FASTQ output too, from BAM
  and tagged FASTQ input, so every output format carries the same `mv`,
  `ts`, `ns`, `sp`, `pi`, poly-A and `st`/`du` values; it was BAM-to-BAM only
  and ignored with a warning on FASTQ output. The signal direction also comes
  from a dorado read-group id that names the model
  (`<run_id>_<model>[_<barcode>]`), which is how tagged FASTQ input, without
  a header, supplies it. Plain FASTQ input with `--update-moves` is refused
  once the stream shows no header tags, as for `--remove-tag`.

### Changed
- BGZF input (BAM and `.bgz` FASTQ) at `-t 2` to `-t 7` inflates on its
  decode thread ahead of the parser. The startup banner lists no decode
  threads for uncompressed input.
- Parallel runs reuse their batch buffers, rendered and compressed, instead
  of allocating them per batch.
- Each file of an output template under `--targets` buffers 128 KiB instead
  of 1 MiB, so a panel of hundreds of barcodes holds tens of megabytes of
  output buffers.
- A compressed `--rejected-output` of a parallel run compresses on its own
  threads, half the run's workers, so heavy rejection no longer limits the
  run to one compressing thread.
- Primer junction searches skip the opening strand when no closing hit can
  form a junction and otherwise search only the suffix that can hold a
  partner, including the context needed to preserve overlapping matches.
- Library API: `workflow::run_raw_bam` is no longer public,
  `obs::ProgressHandle::finish` takes `&Config`, `Stats` is no longer
  `Copy`, `Config::write_targets` yields its paths as `Cow<Path>`,
  `io::bam::BamSink::block_level` is removed, the `level` field of
  `BamSink::Blocks` is removed, `io::bam::encode_blocks` and
  `io::bam::quality_absent` are removed, `io::fastq::reader_from_bgzf`
  returns its record iterator without a `Result`,
  `adapter::infer::InferredAdapter` drops `assembled_seq` and
  `uncertain_bases`, since the trimming sequence spans the whole consensus,
  and `mods::ModCode::Chebi` holds the digits of the identifier as written
  (`Vec<u8>`) instead of a `u32`.
- The `--remove-tag` group `signal` is renamed `moves`; `signal` remains
  accepted.
- `--adapter-report` is renamed `--adapter-discover-only` (print the
  discovered FASTA and exit without trimming or writing reads); the old name
  remains accepted but is no longer listed in `--help`. `-o`,
  `--rejected-output` and `--summary-json` given with
  `--adapter-discover-only` are reported with the startup banner, before
  discovery runs. `params.adapters.infer` in the summary JSON reads `off` or
  `discover`, no longer `report`.
- The `--quality-mode` value `arithmetic` is renamed `phred-mean` and the
  `--quality-trim` method `best` is renamed `best-segment`; the old values
  remain accepted but are no longer listed in `--help`. `--head-crop` and
  `--tail-crop` remain accepted for `--trim-front` and `--trim-tail` but are
  no longer listed in `--help`.
- The summary JSON names each parameter after its flag:
  `params.min_quality`, `params.max_quality`, `params.quality_mode`,
  `params.trim_front`, `params.trim_tail`, `params.preserve_order` and
  `params.adapters.end_search` replace `min_qual`, `max_qual`,
  `qual_mode`, `head_crop`, `tail_crop`, `ordered` and `end_size`, and the
  file moves to `schema_version` 3.
- `-vv` traces the target call of every kept segment under `--targets`, with
  the reason of an unassigned one, and the filter decision of every read of
  a BAM run that copies records without trimming them. The per-offset
  `Mirror` lines of adapter discovery are logged at trace instead of debug.
### Removed
- The progress bar, the indicatif dependency and `--progress`. Logging
  follows `-v` and `--quiet` alone: info by default, debug with `-v`, trace
  with `-vv`, and warnings and errors only with `--quiet`. Progress is an
  info line every 30 s, or every 10 s at debug and trace, on a terminal and
  in a redirected log alike, and it now reports the output read count beside
  the input count. The `[LEVEL]` token is not colored when `NO_COLOR` is
  set. Library API: `config::ProgressMode`, `Config::progress` and
  `obs::ProgressHandle::is_bar` are removed.

### Fixed
- A CRLF FASTQ file whose last line has no line terminator reads its last
  record instead of failing with unequal sequence and quality lengths.
- FASTQ parse errors of a single input file name the file.
- Adapter discovery divides a path at native barcodes read at both ends of
  their molecules, so the adapter in front of them and each barcode are
  kept as layers of their own. A sample of two barcodes no longer loses its
  ligation adapter from the discovered set.
- A BGZF input that ends without its EOF block is reported with a warning,
  since reads after a cut at a block boundary are otherwise lost silently.
- An integer `qs` classifies a record as PacBio only together with `qe`, so
  ONT reads with an integer mean quality `qs` keep dorado's subread tags
  (`pi`, `rn`, `me`, `er`) on a split and a `qs` of their kept bases.
- The `rpb114` adapter preset holds what SQK-RPB114.24 reads carry, as
  dorado's `SQK-RPB114-24` arrangement and ONT's protocol list it. Barcode
  12 of the kit is `RLB12A`, not `BC12`. The PCR primers and barcode flank
  of the cDNA-PCR kits are no longer searched, nor is the rapid adapter
  `RAD`, the transposon end, of which the reads hold only the last 21
  bases. `RLB_rear` covers those bases: it adds the last base of the
  transposon end, which every read carries between the barcode primer and
  the insert, so trimming removes it. A dorado barcode call `barcode12`
  verifies a recorded barcode span against `RLB12A` as well. Under `ont`
  and `all`, the 21-base `RLB_rear` admits fewer chance matches than the
  20-base flank, so the set-wide interior bound leaves one edit more to
  `16S_Bor_R`, `16S_Chl_R` and `MAB_rear` in reads of 8 to 16 kb under
  `ont`, and to `ITS4`, `ITS4_Pyt` and `PacBio_C2` in reads of 16 to 32 kb
  and `RNA004_rear` in reads of 32 to 64 kb under `all`.
- The `rbk114` adapter preset holds the barcodes SQK-RBK114.96 reads carry,
  as dorado's `SQK-RBK114-96` arrangement lists them: barcodes 26, 39, 40,
  48, 54 and 60 of the kit are its own oligos `RBK26`, `RBK39`, `RBK40`,
  `RBK48`, `RBK54` and `RBK60`, not the `BC` oligos of those numbers, which
  the native kit keeps; SQK-RBK114.24 uses `BC01` to `BC24`. A dorado
  barcode call `barcode26` verifies a recorded barcode span against `RBK26`
  as well. Every budget of the `rbk114`, `ont` and `all` presets stays as it
  was.
- The `mab114` adapter preset no longer searches the rapid adapter `RAD`.
  The kit attaches its rapid adapter without a transposase, so its reads
  hold no transposon end. Without it, the set-wide interior bound of the
  preset leaves one edit more to `LSK109_front` in reads of 512 kb to 1 Mb
  and of 64 to 128 Mb, to `LSK109_rear` in reads of 2 to 4 Mb and to
  `LSK114_front` in reads of 1 Gb or more.
- Adapter discovery keeps a cDNA strand primer whole when the poly(A) tail
  behind it splits its assembly in two, as the SQK-PCS114 oligo(dT) VN
  primer at the 3' end of reads without a rear adapter. The k-mers that
  reach into the tail set the support floor of the primer's path above the
  rest of the primer. The outer piece, which opens the primer's
  strand-specific layer, joins the inner piece rather than standing for the
  primer alone, which left the primer's inner 11 bases in the reads.
- Adapter discovery reads a random tag, such as the SQK-PCS114 UMI behind
  the strand-switching primer, from reads with about 6% errors including
  indels. A deletion inside a run of the tag's degenerate positions carried
  the fixed base behind the run into the tally of the run's last position,
  which ended the tag after three bases; such a position is held open and
  every position is coded from one alignment of the whole tag per read.
- Adapter discovery keeps a primer outside the catalog that amplicons of
  several templates carry at both ends, behind an adapter that only the 5'
  end carries, and ends it where the templates begin. The two strands of
  each template open continuations behind the primer that are found in each
  other's reads, as the primers of two strands are, but hold only that
  template's share, while the starts of two templates are each found in
  reads that hold neither: the path divides into templates. Each other
  continuation of a division is paired with the path's own, and a
  continuation keeps a quarter of its opening support, as two template
  starts that open with the same base each do once they part. The primer
  was cut as insert and left in the reads.
- Adapter discovery keeps a flank that both read ends carry behind an
  adapter that only the 5' end carries, such as a barcode flank behind a
  rapid adapter, instead of cutting it as insert: its reverse complement at
  the 3' end lies at the same depth behind the layers explained at each end.
- Adapter discovery keeps both strand primers of a cDNA library whose reads
  often lack the rear adapter. Read starts that recur at two sequences behind
  one adapter open layers and mark no insert boundary behind that adapter,
  and read starts within that adapter mark none either.
- Adapter discovery keeps amplicon primers outside the catalog whole behind
  a rapid or ligation adapter. A path divides into the primers of the two
  strands, of any length, when each is found at the other end of the reads
  of the other, and into template starts, where the insert begins, when each
  is found in reads that hold neither, so the templates of an amplicon of a
  few templates are not learned as primers. A candidate ends at a
  marker-gene primer only where it holds the primer's inner end within half
  the error budget, which template sequence matches by chance far less often.
- Adapter discovery keeps the primers of ligated amplicon and cDNA libraries
  whose reads often lack the rear adapter. Such reads start at the primer, so
  an insert boundary from unprimed read starts behind the rear adapter yields
  to a template that begins further inward, and a sibling primer behind the
  same adapter no longer cuts the bases of the other from its end.
- Adapter discovery keeps a primer behind a rapid adapter that only the 5'
  end carries. A candidate that ends at an established insert boundary, such
  as a marker-gene primer, is no longer cut as insert because its reverse
  complement lies at a different depth at the 3' end; the primers of rapid
  amplicon libraries were left in the reads.
- Adapter discovery compares the support of a candidate and of the k-mer
  after it as shares of their windows. The k-mer count covered the whole
  sample and the candidate count at most 4,000 reads of it, so on a larger
  sample a candidate followed by a drop in support could pass for a layer
  joining a shared one; fragments such as partial rear adapters are no
  longer reported as layers.
- In adapter discovery, a known or first-layer sequence eroded at the
  physical read end moves the boundary even when another sequence shares
  its length, as one of a unique length already did; barcode panels stay
  excluded. Partial copies no longer assemble into short spurious layers,
  such as a barcode flank fused with insert bases.
- A discovered family whose heaviest reconstruction comes from the other
  read end is recorded at that end, so its insert boundary and other-end
  forms are read in the orientation of the sequence kept.
- A discovered adapter is named by the catalog entry that matches more of
  its bases when two match equally well: the kit 14 ligation adapter is
  `LSK114_front`, not the shorter `LSK109_rear` it contains.
- Retained primer bases count toward the final segment length filter for
  internal amplicons.
- Primer junction pairs split reads within the terminal search zones.
- Equally supported targets in one group prefer a compatible length window.
- Output collision checks protect split source files and detect hard links
  between split outputs.
- Rejected BAM and FASTQ records omit input target tags.
- A `--tag-filter` chain of several thousand conditions joined by `&&` or
  `||` no longer overflows the stack of a worker thread and aborts the run:
  a chain is one node of the parsed expression, so its length adds no depth.
- A `--targets` FASTA sheet with entries that carry no `target=` field
  reports their count in an info line, since they are trimmed only when the
  same file is also given to `--adapter-fasta`.
- Adapter discovery reads lowercase and mixed-case FASTQ as uppercase: it no
  longer panics when it clusters a barcode panel from lowercase reads, and it
  finds the same sequences as in the uppercased reads.
- `--adapter-discover-only` leaves the `--rejected-output` path alone: the
  file is no longer created or truncated, and its format family is not
  checked against the input.
- With `--adapter-discover` and `--adapter-preset` or `--adapter-fasta`, an
  input of fewer than 100 reads is trimmed with the configured sequences
  instead of being written untrimmed. The warning names what the run does
  instead of discovery.
- A `--targets` TSV sheet with a header but no target rows, a row whose
  `min_len` exceeds its `max_len`, and a FASTA entry with an empty `target=`
  are errors, instead of runs that leave every segment unassigned or create
  an unnamed target. An empty `group=` leaves the target in its own group.
- A `--targets` sheet file that starts with a UTF-8 byte order mark loads,
  and a sheet read through a pipe or process substitution (`/dev/stdin`,
  `<(...)`) loads as a file does.
- A `--target-margin` larger than the sheet sequences is applied at once,
  with the pairs and calls of any margin above their lengths, instead of
  hanging or exhausting memory in the close-pair search.
- A `--tag-filter` reject of a BAM record without base qualities (`*` QUAL)
  is written to a BAM `--rejected-output` as read, and a FASTQ
  `--rejected-output` run fails with the error that names such a read,
  instead of panicking.
- A failed write to `--rejected-output`, such as on a full disk, reports the
  file and the system error instead of "the rejected-record writer stopped".
- `--tag-filter` refuses an expression that joins a literal with `&&` or `||`,
  or compares a condition, such as `[qs] && 5` or `([qs]>10) == 1`, when it
  is parsed, instead of failing at the first read that reaches the operand.
- A recorded `bi` barcode span is verified with each `N` or other uncalled
  base costing an edit, as in every other adapter search, so a span masked
  with `N` is left untrimmed and counted as unverified instead of matching
  any barcode.
- `--adapter-discover-only` output cut off by a closed pipe exits 0 without a
  message, and a failed write to stdout is an error, instead of a panic.
- Under `-t > 1` a BAM `--rejected-output` is marked `SO:unsorted`, with or
  without `--preserve-order`, since rejected records are written in
  completion order.
- A read rejected whole on the BAM path that copies records without trimming
  them is written with its modification block rewritten as on the trimming
  path: a malformed `MM`/`ML` block is removed and a missing `MN` is added.
- A rejected FASTQ record whose input header holds a `wr` tag carries one
  `wr`, the new reason, instead of two, which made the file unreadable as
  tagged FASTQ.
- BAM-to-FASTQ output copies an `ML` or `MN` that a read carries without an
  `MM:Z` block, and the tags of a non-string `MM`, into the header as BAM
  output does, instead of dropping them.
- `--input-format fastq-gz` reads a stream that opens with a BGZF block as
  plain gzip, so a stream joined from BGZF and plain gzip files decodes whole
  instead of failing at the first plain member.
- An empty gzip input, a 0-byte `.gz` file or an empty stream under
  `--input-format fastq-gz`, is read as zero reads, as an empty plain FASTQ
  is, instead of failing with "unexpected end of file".
- A ChEBI modification code in `MM` is written back as the input spells it,
  instead of being rewritten when it has leading zeros or exceeds 4294967295.
- SAM text input, such as `samtools view -h` output, is refused with a message
  that names it instead of a FASTQ parse error, and a stream whose format is
  not detected is described, without advice to pass the `--input-format` a
  forced run already names.
- With `--targets` and no adapter source, the summary reports
  `params.adapters.configured` and `sample` as 0, since no adapter is
  configured and no read is sampled, instead of the sheet sequence count and
  2000; `--adapter-sample-reads` is no longer range-checked there, as it has
  no effect.
- Without `-c`, `--rejected-output` is compressed at the default level of its
  own format (4 for `.fastq.gz`, 6 for `.fastq.bgz` and BAM) instead of the
  main output's.
- A `WHITTLE_LOG` that names only targets, such as `whittle::adapter=trace`,
  logs every other target at the `-v`/`-vv` level instead of dropping its
  errors, warnings and banner.
- Errors name their source: a BAM record that fails to decode or rebuild
  names its read, an error in a member of a BAM folder names the file, an
  unreadable BAM header is named as such, and a tagged FASTQ record is named
  by its read id without the aux fields of its header.
- A highly degenerate `--targets` sequence is reported with a warning that
  names it, as a highly degenerate `--adapter-fasta` entry is.
- Tagged FASTQ input under `--tag-filter` logs the line that reports its
  tagged headers, as a run without the filter does.
- When the input `@PG` chain has a `PP` that names a missing record or forms
  a cycle, the warning that whittle's `@PG` record was not added is logged.
- `--input-format fastq-bgz` on a `.gz` path and `fastq-gz` on a `.bgz` path
  are accepted without an extension warning, since bgzip writes BGZF under
  `.gz` and the stream check refuses plain gzip under `fastq-bgz`.
- The startup banner gives the size of a regular input file only, instead of
  `(0 B)` for a pipe or process substitution.
- The `--fastq-tags` warning names FASTQ output from BAM or tagged FASTQ
  input as the case the flag applies to.

## [1.0.0] - 2026-11-08

### Added
- `--quality-trim segments` keeps every maximal scoring segment under the
  modified Mott score of `best` (Ruzzo and Tompa 1999) instead of the best
  one alone, so a read with a low-quality interior keeps both flanks.
  Segments scoring below 50 error-free bases are dropped; the kept segments
  are named, filtered and counted like the pieces of `runs`.
- `--max-expected-errors <E>` rejects an output segment whose expected
  errors, the sum of its per-base error probabilities (Edgar and Flyvbjerg
  2015), exceed E. Each segment is judged after all trimming and splitting;
  rejected segments are reported as `expected_errors` in `--rejected-output`
  and `segments_dropped.expected_errors`, and the bound as
  `params.max_expected_errors`.
- `--quality-end-cutoff <PHRED>` trims the ends of every piece of
  `--quality-trim segments` or `runs`, split or not, up to the first base at
  or above PHRED, so a read splits at `--quality-cutoff` while its ends are
  trimmed more strictly. It defaults to `--quality-cutoff`, which leaves the
  output unchanged, and is reported as `params.quality_trim.end_cutoff`.
- Adapter trimming is recorded in dorado's trim mode, merged with the input
  value in its `adapter,primer,barcode` grammar: the `tm` field of each `@RG`
  line in BAM output and the per-read `tm:Z` tag in tagged FASTQ output.
- `--tag-filter <EXPR>` keeps only reads whose aux tags satisfy a
  samtools-style expression (`[er]!="data_service_unblock_mux_change"`,
  `[dx]==1 || ([dx]==0 && [qs]>=15)`, `[rq]>=0.99 && [np]>=3`). Rejected
  reads are dropped before adapter discovery and trimming and reported as
  `Tag filtered` and `reads.tag_filtered`. BAM and tagged FASTQ input.
- `--rejected-output <PATH>` writes every input read or trimmed segment that
  does not reach the output to a second file in the output's format family,
  each with a `wr:Z` tag naming the reason (`tag_filter`,
  `trimmed_to_nothing`, `too_short`, `too_long`, `low_quality`,
  `high_quality`, `expected_errors`, `gc`).
- Tagged FASTQ input. A FASTQ whose headers carry SAM aux tags in the
  `samtools fastq -T` convention is trimmed on the BAM-to-FASTQ path: `MM`,
  `ML` and `MN` are rebuilt and per-base arrays sliced for every output
  segment, `--fastq-tags` selects the output tags, and barcode positions,
  `--remove-tag` applies. Each header is inspected;
  a field that does not parse as a SAM tag fails the run and names the read.

### Changed
- Quality trimming is selected with one method and one cutoff:
  `--quality-trim <ends|best|segments|runs>` with `--quality-cutoff <PHRED>`,
  which is required with it, and `--min-low-quality-run <BASES>` for `runs`.
  `--trim-quality Q` becomes `--quality-trim ends --quality-cutoff Q`,
  `--best-quality-segment Q` becomes `best`, `--split-quality Q` becomes
  `runs`, and `--split-min-low-quality-bases N` becomes
  `--min-low-quality-run N`. The old spellings are not accepted. The summary
  JSON reports `params.quality_trim` with `method`, `cutoff` and
  `min_low_quality_run` in place of `params.quality_op`.
- Primers and barcodes split a read at an interior hit, as adapters do. The
  barcodes of a panel leave the split to the barcode flanks when the set
  carries them; the universal 16S and ITS primers split alone only under an
  amplicon-only preset or in an amplicon library; and a primer or barcode
  splits only reads short
  enough for its exact matches to stay within the interior chance bound.
- The interior adapter search skips both end zones, where the terminal search
  applies.
- Plain gzip FASTQ input is inflated on its own thread, one of the `-t`
  workers, ahead of the parser. Multithreaded runs over gzip input finish
  about 10% sooner.
- Linux musl builds use mimalloc as the global allocator. Multithreaded runs
  take about 30% less CPU than with musl's allocator, at a higher peak
  memory.
- Integer tags and `B` arrays in tagged FASTQ headers are parsed from the
  bytes directly. Tagged FASTQ carrying a move table takes 20 to 40% less
  CPU.
- `--preserve-order` reorders batches through a sliding window instead of
  waiting for each group of batches to complete. Ordered multithreaded runs
  finish up to 10% sooner.
- The barcode panel is not searched at a read end already trimmed through a
  sequence that lies between the barcode and the insert: the native barcode
  construct, or the insert-side flank of the PCR, rapid and amplicon
  barcodes. Barcoded reads take 25 to 40% less CPU under the `ont` preset.
- The interior adapter search covers the whole read for an adapter whose
  exact seeds would open candidate windows over more than a quarter of it,
  such as `RAD`, `SMRTbell` and the ligation front adapters. Output is
  unchanged; adapter trimming with the `ont` preset takes about 30% less CPU.
- `--update-signal-tags` is renamed `--update-moves`, after the ONT move
  table it maintains. The old spelling is not accepted.
- `--remove-kinetics` is folded into `--remove-tag`, which now takes
  comma-separated lists and the group names `kinetics`, `mods` and `signal`.
  The summary JSON drops `params.strip_kinetics` and moves to
  `schema_version` 2.
- `--discover-adapters [trim|report]` is replaced by `--adapter-discover`
  (discover and trim) and `--adapter-report` (print the discovered FASTA and
  exit). `params.adapters.infer` in the summary JSON reads `off`, `discover`
  or `report`.
- `-t` bounds the working threads: BGZF input takes its decode workers out
  of the budget instead of adding them to the render pool.
- BGZF blocks are compressed with one libdeflate compressor per thread,
  reused across blocks, on every compressed output path.
- Trimmed BAM records are assembled from the input record's bytes: the
  sequence window, qualities and per-base arrays are sliced and only the
  rewritten tags are re-encoded. A single-threaded run writes an unchanged
  record as its input bytes, as a multithreaded run does.
- Terminal edit budgets are bounded by a chance-match null model that
  lowers the budget of the shortest patterns by one edit; catalog adapters,
  barcodes, flanks and primers keep their configured budget.
- BAM records whose QUAL field is absent (`0xFF`) are refused like records
  with a QUAL length mismatch, instead of being read as Phred 255.
- Folder-merge and output-creation errors name the file involved, and a
  FASTQ run rejected by a tag-flag guard finishes its output file first.
- Adapter discovery proceeds in layers from each read end. Each accepted
  layer moves the boundary inward and the next layer is assembled from the
  unexplained sequence, so adapters, barcode flanks, barcodes and primers are
  found in turn. A variable layer between a boundary and a constant layer
  behind it, such as a barcode panel between its flanks, is clustered from
  the reads and reported with the barcode role. A candidate whose inner
  segment mirrors at the opposite read end at a different depth is cut back
  to its outer part. The outermost discovered layer takes the adapter role;
  inner layers trim ends only.
- A preset or FASTA given with `--discover-adapters` is trimmed first and
  discovery continues beyond it. The final set is the union.
- Barcode positions recorded in the `bi` tag are used with any adapter
  source, and a recorded span is trimmed only where a barcode sequence is
  found at it. Unverified spans are counted under
  `warnings.barcode_tag_unverified_reads`.

### Removed
- `--trim-barcodes`. Barcode positions apply automatically with an adapter
  source.

### Fixed
- Trimmed or split reads no longer keep the fibertools footprint arrays
  `nl`, `as` and `al` with positions of the untrimmed read after the ONT
  signal rule removes the array `ns`. All four footprint arrays are removed
  and counted under `warnings.footprint_tags_dropped_reads`, and an array
  `ns` is never read as dorado's signal end.
- Discovery on amplicon libraries ends each primer where the insert begins
  and no longer learns the conserved start or end of the amplified gene, or
  sequences of single templates behind it, as technical layers. The start of
  the insert is placed from the reads: related templates share a conserved
  start, but its variable bases follow the template, each variant carried by
  reads whose sequence further inside the insert differs from that of the
  other variants, while the degenerate bases of a primer, sequencing errors
  and alternative technical sequences such as the primers of the two
  strands or the members of a barcode panel do not. A candidate is cut at
  the first such column, dropped when it lies behind one, and ends the
  layers at its end when the template begins right behind it; the inner end
  of a catalog marker primer also ends a candidate. A candidate that reads
  on past such a primer in the same reads, or past the reverse complement
  of a primer of the other read end, is cut where the primer ends, and an
  outer layer assembled with the first bases of the primer is continued to
  its inner end. Behind a preset or FASTA whose sequences end where the
  template begins, discovery adds no layer at that end. These sequences
  were trimmed from the read ends and split reads inside the gene.
- In an amplicon library, a marker-gene primer in the primer role (from
  discovery, a FASTA, or a preset that joins `mab114` to a genomic kit)
  splits a read at an interior hit by itself, as under the `mab114` preset
  alone, where the whole catalog primer aligns over the hit within its
  interior budget. The library counts as an amplicon library when the
  primers of the library, the catalog marker primers and any discovered or
  supplied primer families outside the catalog taken together, open at least
  60% of the sampled reads behind the other sequences of the set, and the
  reads share a few lengths. A primer outside the catalog counts only where
  the inserts behind it start alike. Both shares are logged. Chimeras joined
  by a single primer and foldback reads now split in amplicon libraries of
  one or several primer pairs; genomic and cDNA libraries keep the partner
  requirement.
- With `--adapter-discover`, the barcode constructs and barcode flanks of a
  preset that the sampled reads do not carry are dropped from the set trimmed
  against, and with them the absent barcodes once no flank or construct
  remains. A barcode panel whose flanks are absent from the reads splits its
  own junctions instead of leaving them to flanks that never match, and its
  absent barcodes no longer tighten the interior budgets of the splitting
  sequences. Discovery still starts behind every preset entry.
- Two marker-gene primers side by side in the orientation of a chimera
  junction split the read, the first reverse complemented as the end of one
  molecule holds it and the second reading into the next, within 11 bases of
  each other, whether the primers come from a preset, a FASTA or discovery.
  Each primer of such a pair may carry up to its terminal edit budget, under
  a pair budget that keeps chance pairs within the interior chance bound; a
  primer alone, or two primers facing each other as the sites of a gene do,
  still does not split. Junctions whose primers exceeded the interior budget
  of a primer alone were left joined.
- Discovery keeps the other read end's own form of an adapter family when
  the accepted form does not trim that end through it, as with a hairpin
  adapter read on the same strand at both ends. The form's first bases,
  which face the insert at that end, were left in the read, and no layer
  behind the adapter at that end was learned, so its primer stayed as well.
- Discovery keeps both forms of an adapter whose two read ends stop at
  different bases on the insert side, as the two strands of a Y adapter do.
  The other end's form, extended outward with the bases its reads carry, is
  reported beside the accepted one, so a junction holding the shorter form
  splits the read instead of paying edits for bases the form lacks.
- Discovery learns a random tag, such as a UMI, behind a known or discovered
  layer. The tag has no recurrent k-mers; it is read from the base
  composition of each position behind the layer, written with ambiguity
  codes, and trims read ends without splitting reads. Positions must exclude
  a base or hold a fixed one against the composition of the reads, and the
  tag's bases must not concentrate in a few combinations, so conserved,
  biased or barcoded sequence behind a layer is not taken for a tag.
- Discovery learns cDNA libraries whose adapter core is shared by both
  strands and followed by a different primer on each: a layer ends where its
  path divides into two continuations that recur reverse complemented at the
  other read end, the primers behind the core are layers of their own, and a
  poly(A) run behind a primer is left to the insert. On SQK-PCS114 reads,
  discovery found no complete layer and left the core and both primers in
  most reads.
- The `pcb114` (`pcs114`) preset trims the SQK-PCS114 UMI, `(VVVVTT)x4 T`,
  that follows the strand-switching primer, as dorado does; it was left at
  one end of most reads. The UMI trims read ends and does not split reads.
- Overlapping terminal hits of one sequence are placements of one occurrence,
  and only the cheapest applies; a pattern with a repeating unit, such as the
  UMI, no longer trims one unit past its end.
- A discovered sequence flush with the read end that is a 16S or ITS primer
  takes the primer role instead of the adapter role, so it does not split
  reads at the primer's sites inside genomic inserts.
- Discovery learns the primer at each end of a library whose two ends share
  an adapter but carry different primers, such as a SMRTbell library with
  16S primers. A layer candidate counts a read window as its own only where
  it aligns without a clipped end, so the adapter assembled with one end's
  primer no longer claims the other end's windows.
- Discovery with a preset no longer treats the native barcode construct as a
  known sequence, whose `N` block matched novel read ends and moved the
  discovery boundary into the read; the construct also no longer names
  inferred sequences.
- A 16S or ITS primer that discovery resolves from degenerate reads, whole or
  cut short at either end, is recognized as a marker-gene primer and takes the
  primer's ambiguity codes at its degenerate positions, so every variant of
  the primer matches.
- A marker-gene primer outside amplicon-only presets splits a read only beside
  another excision or the other end's primer, as at a chimera junction, and
  not at its sites inside genomic inserts.
- An interior hit whose alignment leaves 10 or more bases to clip no longer
  splits the read: an adapter assembled together with a primer split reads at
  the primer's genomic sites.
- A barcode cut short by the read end is trimmed when at least 10 of its
  bases align flush with the end, as a truncated adapter or primer is. Barcode
  panels without flanks, such as PacBio barcodes, left eroded barcodes behind.
- A crop keeps `sp` and `pi` without `--update-moves`: they place the read's
  unchanged raw signal in its parent read. With `--update-moves`, a crop that
  shortens `ns` scales `du` with it, so a later split derives the right sample
  rate from `ns` over `du`.
- The `nbd114` preset trims the 8 bp native barcode rear flank (`CAGCACCT`)
  with the barcode. The catalog carries the native barcode construct with the
  barcode written as `N`, so one hit spans both flanks.
- An adapter trim ends at the last well-aligned base of the hit. A catalog
  entry that shares its core with the sequence in the read and continues past
  it, such as `PCS110_front` over a `PBC_rear` primer or `LSK109_front` over
  `LSK114_front`, no longer trims the insert bases its extension was aligned
  against.
- FASTQ input with BAM output is refused before the run starts also when the
  input is a stream or a directory, with the same message as for a named file.
- An empty BGZF stream, such as the output of `bgzip` on an empty file, is read
  as empty input instead of failing with a read error.
- BAM quality values above 93 are written to FASTQ as 93 (`~`), the highest
  value Phred+33 FASTQ represents, instead of bytes outside the FASTQ range.
- `--tag-filter` rejects expressions nested more than 100 levels deep with a
  parse error instead of overflowing the stack, and a NaN tag value satisfies
  only `!=`. String tags of BAM records are compared without copying.
- A partial adapter hit that overhangs both ends of a short read is charged
  the overhang cost the search applies to each side, and a very large custom
  adapter set no longer exhausts the seed table.
- Terminal adapter matching bounds the expected chance matches per read over
  the whole set of distinct sequences rather than per sequence, so a large
  panel of short barcodes no longer trims read ends at chance hits deep in
  the end zone. A hit anchored at the read end, or directly behind an
  accepted hit, keeps the per-sequence budget.
- Interior adapter matching bounds the expected chance matches per read over
  the whole set of splitting sequences rather than per sequence, so a large
  panel searches the interior of a read with fewer edits. Longer exact seeds
  then leave fewer candidate windows, which makes trimming with a large
  panel of adapters up to about 2.5 times faster.
- Inferred sequences end at the last base their supporting reads conserve,
  judged against the base composition of the reads, so a short layer eroded
  at the physical read end no longer gains insert bases at its inner end,
  AT-rich inserts no longer hide its boundary, and a two-fold degenerate
  primer base still counts as conserved.
- Minority adapter discovery continues past weak graph fragments and validates
  read-end enrichment against interior sequence. Repeated k-mers count once
  per window; short tandem repeats and primer-adjacent insert fragments are
  excluded from inferred adapters.
- Internal adapter matching bounds the expected chance matches per read: the
  interior edit budget follows the adapter sequence and the read length
  instead of a fixed half of the terminal budget.
- Repeat-dominated read-end candidates are rejected before boundary analysis,
  and primer extension stops when the growing consensus becomes repetitive.
- Tagged FASTQ headers are detected per record, including after plain records
  in files or merged directories. Split suffixes precede header descriptions.
- Modification coordinates are validated against the sequence; impossible
  blocks are removed and counted on raw BAM and decoded output paths.
- Inclusive quality bounds tolerate numerical rounding in mean-error scores.
- RNA signal windows follow move-table direction. Signal rewriting requires
  resolvable DNA or RNA model metadata in the read groups.
- BAM folder output rejects incompatible read-group definitions, including
  conflicting metadata under the same ID.
- Cropping updates existing PacBio query intervals in read names.
- Unknown read bases cannot match adapter bases without consuming edit budget.
- Ordered output bounds in-flight batches and completed output buffering.
- A forced `--in-format` that disagrees with the stream is an error before any
  output is written; an output extension that names no format is reported;
  FASTQ-to-BAM output and `--update-moves` on FASTQ input are rejected at parse
  time; `--qual-split-window`, `--adapter-infer-policy` and `-t 0` errors name
  the flag.

### Changed
- Modification occurrences and signal boundaries are indexed once per read
  and reused across output segments. Parallel FASTQ rendering appends directly
  to batch buffers. GC scans run only after length and quality filters pass.
- Adapter sampling is bounded by 256 MiB of retained payload and 64 Mi bases,
  including complete terminal records, in addition to the requested read count.
- Adapter trimming handles partial adapters, classifies hits by position, and
  cleans up chimeric junctions. A rear adapter cut short by the read end, or a
  front adapter missing its first bases, is trimmed when at least 10 of its
  bases align flush with the end; the first 10 bases must match exactly and
  the error rate applies to the rest. A hit in the head zone trims the 5' end
  and a hit in the tail zone the 3' end, whichever catalog entry matched.
  Every piece an interior excision creates is searched again at its new end,
  so a primer, barcode, or truncated adapter next to a junction is trimmed as
  at a physical read end, and an adapter remnant followed by up to 36
  unalignable bases is found by a masked search. Excisions separated by fewer
  bases than `--min-length`, or by at most 11 bases, merge into one.
- `--adapter-preset` takes a comma-separated list of kit tokens: `lsk114`,
  `rad114` (`ulk114`), `rbk114`, `nbd114`, `pcb114` (`pcs114`), `rpb114`,
  `mab114`, `rna004`, `pacbio`, `ont` (every ONT kit), and `all`. A kit
  preset searches only the sequences its library can contain. Every catalog
  entry has a role: adapters split reads at interior hits, primers and
  barcodes trim read ends only, and an amplicon-only preset (`mab114`)
  promotes its primers to adapters. The catalog gains the MAB114 kit
  (degenerate 16S 27F/1492R and ITS1F/ITS4 primers, MAB flanks, 24 barcodes)
  and the PacBio SMRTbell adapter and C2 primer; the RAB 16S kit-9 entries
  are replaced by the degenerate primers.
- A FASTA entry whose header description contains the word `primer` or
  `barcode` is trimmed at read ends only; every other entry is an adapter.
  Entry names are the first word of the header.
- Conservative ab-initio inference splits reads on its end-facing anchor.
  A discovered consensus without a drop-trim boundary whose anchor lies
  inward of another candidate's anchor in the reads carrying both is dropped
  as that candidate's insert-facing remainder.
- `.fastq.gz` output is BGZF-framed gzip, written by the same libdeflate
  encoder as `.fastq.bgz` and BAM output. Every gzip reader accepts the
  file, whittle reads it back block-parallel, and the file is about 0.2%
  larger at the same compression level. The `gzp` dependency and its C build
  are gone, as are five other transitive crates.
- `WHITTLE_PROGRESS_INTERVAL` is removed; periodic progress lines are logged
  every 30 s, or every 10 s under `-v`. `WHITTLE_LOG` accepts target and
  level directives (`whittle::adapter=trace`) and no longer matches span
  fields.
- `elapsed_seconds` in `--summary-json` is always a number.
- In a folder of BAM inputs, the read-group mismatch warning is logged when
  the differing file is opened rather than before processing starts.

### Removed
- Internal code paths with no effect on output: the long-CIGAR expansion no
  unaligned record carries, a second MM grammar validator, adapter search
  batches for entries over 64 bp, and the mirror enums between the command
  line and the configuration. Output is byte-identical for every input.

## [0.2.0] - 2026-09-04

### Added
- `--remove-tag <TAG>` and `--strip-kinetics`: remove auxiliary tags from every
  output record. `--remove-tag` names one two-character tag and is repeatable;
  `--strip-kinetics` removes the nine per-base kinetics and alignment-count
  arrays (`ip`, `pw`, `fi`, `fp`, `ri`, `rp`, `sa`, `sm`, `sx`) in one flag, and
  both fill the same removal set. Removal runs after the rewrite of the tags
  whittle keeps in register, so removing `MM` still leaves a rebuilt `ML`/`MN`
  and removing one per-base array still slices the others. It applies on every
  BAM output path, including the untrimmed fast path, whose records are rebuilt
  rather than passed through when tags are removed, and to the tags carried into
  a BAM-to-FASTQ header. The resolved set is reported under
  `params.remove_tags`. BAM input only.
- `--trim-barcodes`: removes the barcode spans dorado recorded in the `bi` aux
  tag. The positions are read rather than the sequences searched for, so the cut
  is the one `dorado demux` would have made, and it runs through the same
  trimming machinery as every other stage, keeping `MM`/`ML`/`MN`, per-base
  kinetics and the ONT move table in register. It is the outermost stage, so
  `--head-crop` counts from the first base after the front barcode. A barcode dorado
  did not find leaves that end of the read alone; a `bi` that does not describe a
  window inside the read leaves it untrimmed and is counted under
  `warnings.barcode_tag_malformed_reads`. BAM input only.
- `--progress {auto,bar,plain,none}` selects how progress is reported,
  independently of the log level. `--progress none` keeps the banner and the run
  summary while reporting nothing in flight, which suits a pipeline log;
  `--quiet` drops the summary as well and outranks it.
- Adapter and primer sequences may use the full IUPAC alphabet. A degenerate
  primer now matches every variant its wobble positions cover, instead of being
  skipped as "non-ACGT". `U` folds to `T`; non-nucleotide characters are still
  skipped with a warning, and a pattern averaging two or more bases per position
  is searched but flagged as near-wildcard. An ambiguity code in a read is
  treated as a mismatch instead, so it costs error budget rather than matching
  for free: a stray `N` in a real adapter still matches, a run of them is not
  excised as one.
- `--summary-json <PATH>`: writes a machine-readable JSON summary of the run,
  covering the resolved settings (`params`) and the read, base, and per-reason
  segment-drop counters. Written on every dispatch path, folder merges included,
  and regardless of `--quiet` or the log level. `schema_version` is bumped only
  when an existing field changes meaning or disappears.
- A `whittle.1` man page, checked into `man/` and shipped in every release
  tarball. It is rendered from the live CLI definition by
  `cargo run --example gen-man`; `clap_mangen` is a dev-dependency, so the
  shipped binary is unchanged.
- `--ordered` writes records in input order when running with more than one
  thread, so output is byte-identical between runs and to a single-threaded run.
  Without it records are written as they finish, which is faster and uses less
  memory; a BAM written that way carries `SO:unsorted` in its header.

### Changed
- The progress bar shows the output count beside the input count, so a filter
  discarding everything is visible while the run is going rather than only in
  the summary. The percentage is right-aligned so the bar no longer shifts
  sideways as it passes 9% and 99%, and the first frame carries the same fields
  as every later one. Still ASCII, so it renders the same over SSH, `screen` and
  a non-UTF-8 console.
- `-vv` reports the per-read decisions: which adapter matched where and at what
  cost, the resulting action, and why each segment was kept or dropped, each
  line attributed to its read. There were previously no trace-level events at
  all, so `-vv` was indistinguishable from `-v`. `-v` gains the resolved thread
  budget and the run counters. Log events carry structured fields rather than
  preformatted prose. Measured at no cost to throughput at the default level.
- BAM to FASTQ no longer re-parses and re-serializes `MM`/`ML` for a record whose
  window is not being trimmed. Over the full window the reconstruction is the
  identity, so the source bytes are reused after an allocation-free `ML` length
  check. About 29% less CPU on an untrimmed conversion, with byte-identical
  output.
- `--summary-json` reports both adapter counts: `params.adapters.configured` is
  the set asked for, `params.adapters.count` the set trimmed against after
  presence detection or inference. The startup banner prints the former, so the
  two figures no longer look like a contradiction.
- Release tarballs now contain a versioned directory holding the binary, `man/`,
  and the README, CHANGELOG, and LICENSE, instead of a bare `whittle`
  executable.
- Documentation split: the README keeps the overview, install, and quick start;
  the full flag reference moved to `docs/cli.md`, the tag machinery to
  `docs/tags.md`, adapter trimming to `docs/adapters.md`, and the contributor
  policy to `CONTRIBUTING.md`.
- Comments, doc comments, and user-facing strings standardized to American
  English prose without em or en dashes.
- `noodles-bam`, `noodles-sam`, and `noodles-bgzf` updated to 0.95, 0.90, and
  0.51; `clap`, `anyhow`, `thiserror`, `crossbeam-channel`, `gzp`, `bstr`,
  `aho-corasick`, and `jiff` to their latest patch releases.
- The gzip decoder is zlib-rs rather than zlib-ng, which reads compressed FASTQ
  about 7 percent faster and drops a C build dependency from the decode path.
### Fixed
- `--summary-json` wrote its `command` field with the banner's `Command: ` label
  glued to the front of the value, so a consumer re-running the recorded
  invocation had to strip it first. The label now belongs to the banner line and
  the JSON carries the bare, shell-quoted argv it always documented.
- `thread_budget` allocated zero render workers at exactly `-t 3` with parallel
  decode and uncompressed output, so the banner reported `trim 0` and the
  workflow silently fell back to its own default. Every other thread count is
  unchanged; a property test now checks that no stage is ever allocated zero.
- Every base-modification record missed the untrimmed fast path, because the
  `MN` consistency check accepted only the `i` (Int32) subtype while SAM writes
  integers at the smallest width that fits, so dorado emits `MN:S`. A filter-only
  or pass-through BAM run therefore rebuilt `MM`/`ML` for every record and
  rewrote `MN` at the wider subtype. Recognizing every integer width cuts about
  27% of the CPU time from those runs and leaves `MN` at the width it arrived
  with. Decoded tag values are unchanged.
- Adapter trimming aborted the whole run with a panic, leaving a truncated
  output file, when any read contained an ambiguity code (`N`, `Y`, `R`, ...)
  near an end. Sassy's `Dna` profile panics during traceback on non-ACGT text,
  and the searcher fell back to exactly that profile whenever it detected one.
  Every searcher now uses the IUPAC profile, which is what tolerates ambiguity
  codes. Output on pure-ACGT input is byte-identical; adapter trimming is about
  19% slower.
- uBAM records flagged reverse-complemented (`0x4|0x10`) are refused rather than
  trimmed: htslib decodes their `MM` right to left with complemented bases and
  their stored `SEQ` is reverse-complemented, so trimming cropped the wrong ends
  and relocated every call.
- Records carrying the legacy lowercase `Mm`/`Ml` tags (old guppy, megalodon)
  are refused rather than copied through untouched onto a trimmed sequence.
  htslib still reads that spelling, so the calls decoded correctly elsewhere while
  pointing at the wrong bases.
- `--summary-json` could destroy the run's own output when reads went to a
  redirected stdout (`whittle --summary-json out.fastq > out.fastq`): the
  collision guard only covered the `-o` form.
- Folder mode's progress bar was pinned at 0%, because nothing on that path
  counted input bytes. Folder readers now wrap their files the way the
  single-file path does.
- A mistyped `--summary-json` path now fails during setup instead of after the
  reads are written, and `-o /dev/null --summary-json /dev/null` is no longer
  refused as a self-overwrite.
- Folder mode (`-i <dir>`) was missing two advisories the single-file path
  emits: the `--out-format` extension mismatch and the no-trimming no-op
  warning. It also rendered a bare spinner instead of a progress bar with a
  percentage and ETA, despite having already measured the input.
- Reverse-strand `MM` groups were counted against the complement of the
  fundamental base, so every call on a `-` strand group was relocated onto a
  different base, some were dropped, and the `ML` bytes shifted relative to
  their positions. htslib counts the literal base; whittle now matches it.
  `U` is folded to `T` (BAM's SEQ encoding has no `U`) and `N` counts every
  base, both of which previously deleted the whole group.
- BGZF compression and decompression ran single-threaded regardless of `-t`.
  The `noodles-bgzf` 0.48 API ignored its worker count and used Rayon's global
  pool, which whittle configured; 0.51 takes an explicit count and builds a
  private pool, defaulting to one worker. Measured 3.5x faster BAM-to-BAM at
  `-t 16`.
- whittle no longer overwrites a file it is also reading: `--summary-json`
  pointing at the input, the output, or a folder member; `-o` pointing at
  `--adapter-fasta`; or `-o` naming the file redirected onto stdin, which the
  path-based check could not see.
- A cyclic `@PG` chain that does not return to its entry node (`pgA` to `pgB`
  to `pgC` to `pgB`) hung the run at 100% CPU. The chain walk now tracks
  visited IDs.
- `--summary-json` reported `elapsed_seconds: null` under `--quiet`, and was
  silently skipped under `--adapter-infer report`, which now says the flag is
  ignored.
- Argument-parsing diagnostics bypassed the log level filter, printing even
  under `--quiet` without the standard prefix and ahead of the version line.
- PacBio reverse-strand kinetics (`ri`, `rp`) are sliced from the far end of the
  array, matching the last-base-first layout the PacBio BAM specification
  defines; trimmed HiFi reads previously carried shifted reverse IPD and pulse
  width values.
- The `qs` refresh applies only to a float mean-quality tag. PacBio `qs:i` and
  `qe:i` query coordinates pass through unchanged instead of being overwritten.
- Under `--adapter-preset ont`, reads shorter than about 175 bp that carry a
  normal front or rear adapter keep their insert. The rear catalog entries are
  reverse complements of the front entries, and a hit covered by both end zones
  was placed by its tag rather than its position, so the two trims met and the
  read was dropped.
- Adapters with IUPAC ambiguity codes split chimeras. The exact-seed filter
  expands ambiguity codes and the complement table covers the full IUPAC
  alphabet; previously such adapters trimmed at the ends but never matched an
  interior hit.
- A truncated or unreadable gzip input under `-t 2` or more exits with status 1
  and a message instead of panicking after writing partial output. A failing
  run also stops reading its input at the first error.
- An MM group whose positions all fall outside the kept window is emitted as an
  empty group rather than removed, so implicit-mode bases stay canonical. An
  `MN` that disagrees with the sequence length, an `ML` whose length disagrees
  with `MM`, an `MM` that does not parse to its end, or a non-`B:C` `ML` removes
  the modification block and is counted under `warnings.malformed_mod_reads` in
  the summary and in the end-of-run advisory, instead of being repaired or
  dropped silently.
- Quality bytes outside the Phred+33 range are an error naming the record and
  the byte, instead of being rewritten to Q0.
- A bgzip-compressed file named `.fastq.gz` is detected by its block header and
  read through the multithreaded BGZF decoder.
- Directory input skips hidden files and sorts members in natural order, so
  `run_2` precedes `run_10`.
- `-` names stdin for `-i` and stdout for `-o`. `-t 0` is rejected, quality
  bounds must be finite and non-negative, `--qual-split-window` and the adapter
  tuning flags require the flag they modify,
  and `--progress` conflicts with `--quiet`.
- A `WHITTLE_LOG` value that does not parse falls back to the verbosity level
  and is reported, instead of silencing every log line including errors.
- A missing input file error names the path; a closed downstream pipe exits
  quietly with status 0.
- The end-of-run `Completed` line prints after the summary JSON is written, so a
  failed write is not preceded by a success line.
- PacBio records are recognized by an integer `qs` or a PacBio read name, and
  follow the PacBio BAM specification: `qs`/`qe` are shifted to the kept
  window, split segments are named `{movie}/{zmw}/ccs/{qStart}_{qEnd}` (with a
  by-strand `fwd`/`rev` component kept before the interval) so pbbam parses
  them, `rn` (reverse passes) is left untouched, `du:Z` from pbmarkdup passes
  through, the run-length `sa` coverage array is re-sliced, `sm`/`sx` are
  sliced per base, and the `ds`/`ls` undo blobs are removed from trimmed reads
  and counted under `warnings.undo_tags_dropped_reads`, since `skera undo` and
  `lima-undo` would otherwise rebuild the wrong read.
- ONT split segments carry `pi` (the parent read id) on both outputs without
  `--update-moves`, `me:i:0` on every segment and `er:Z:unknown` on every
  segment but the last, matching dorado. Under `--update-moves` a split
  recomputes `st` and `du` from the parent's sample rate instead of dropping
  them, and `sp` includes the parent's trimmed-sample offset as dorado's
  splitter does.
- The `@PG` record carries the command line (`CL`); a repeat run gets a
  distinct ID and a `PP` link to the previous record.

## [0.1.1] - 2026-07-14

### Added
- Startup AVX2 capability check: on x86-64 builds compiled with AVX2 (the
  default, via `target-cpu=x86-64-v3`), whittle now verifies at launch that the
  running CPU supports AVX2 and exits with a clear message instead of crashing
  with an illegal instruction on older CPUs.

## [0.1.0] - 2026-07-14

### Added
- Long-read (ONT / PacBio) trimming for FASTQ, gzipped FASTQ, and
  unaligned BAM: fixed head/tail crop, quality trimming (Mott, best-segment,
  quality-split), and adapter trimming with interior-chimera splitting.
- Length / quality / GC filtering, applied per surviving segment after trimming.
- Trim-aware rewriting of base-modification (`MM`/`ML`/`MN`) and per-base
  kinetics/signal tags, so every trim and split keeps its tags valid.
- BAM-to-FASTQ conversion with selectable aux-tag carry-through.
- Folder-merge mode, parallel processing with a workload-aware thread budget,
  and a progress/summary UI.

[Unreleased]: https://github.com/erdikilic/whittle/compare/1.2.0...HEAD
[1.2.0]: https://github.com/erdikilic/whittle/compare/1.1.0...1.2.0
[1.1.0]: https://github.com/erdikilic/whittle/compare/1.0.0...1.1.0
[1.0.0]: https://github.com/erdikilic/whittle/compare/0.2.0...1.0.0
[0.2.0]: https://github.com/erdikilic/whittle/compare/0.1.1...0.2.0
[0.1.1]: https://github.com/erdikilic/whittle/compare/0.1.0...0.1.1
[0.1.0]: https://github.com/erdikilic/whittle/releases/tag/0.1.0
