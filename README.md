<div align="center">

# whittle

**Coordinate-consistent trimming of long-read uBAM and tagged FASTQ.**

[![CI](https://github.com/erdikilic/whittle/actions/workflows/ci.yml/badge.svg)](https://github.com/erdikilic/whittle/actions/workflows/ci.yml)
[![crates.io](https://img.shields.io/crates/v/whittle.svg)](https://crates.io/crates/whittle)
[![Bioconda](https://img.shields.io/conda/vn/bioconda/whittle.svg)](https://anaconda.org/bioconda/whittle)
[![License: Apache 2.0](https://img.shields.io/badge/license-Apache--2.0-blue.svg)](https://opensource.org/licenses/Apache-2.0)
![Rust](https://img.shields.io/badge/rust-2024%20edition-000000?logo=rust&logoColor=white)
![Long reads](https://img.shields.io/badge/long--reads-ONT%20%7C%20PacBio-1f6feb)

</div>

whittle filters, trims, and splits Oxford Nanopore and PacBio reads in FASTQ, compressed FASTQ, unaligned BAM (uBAM), and unaligned CRAM. Unaligned BAM carries per-read tags that are indexed by base position: base-modification calls (`MM`, `ML`, `MN`), per-base kinetics, and the ONT move table (`mv`, `ns`, `ts`). whittle rewrites these tags on every trim and split, so each output read stays consistent with its sequence.

## Features

- **Base-modification tags.** `MM`, `ML`, and `MN` are reconstructed for every trimmed or split uBAM read. The test suite checks the result against an independent `htslib` decoder.
- **Kinetics and signal tags.** Per-base arrays (`ip`, `pw`, and related) are sliced with the sequence. ONT signal tags (`mv`, `ts`, `ns`, and related) are removed by default or rewritten with `--update-moves`.
- **Adapter and primer trimming.** Terminal adapters, primers and barcodes, those truncated by the read end, and interior ones (chimera splitting with junction cleanup). Sequences come from built-in kit presets (ONT kit 14 ligation, rapid, barcoding, cDNA, and amplicon kits; RNA004; PacBio SMRTbell), a user FASTA with IUPAC codes, or de novo discovery. Presence detection restricts a preset to the sequences a library carries.
- **Read selection by tag.** `--tag-filter` keeps reads by an expression over their aux tags (end reason, duplex state, dorado Q-score, barcode call, HiFi accuracy and passes) before discovery and trimming.
- **Rejected output.** `--rejected-output` writes every dropped read and segment to a second file with a `wr:Z` tag naming the reason.
- **Quality trimming.** End trimming to a threshold, best-segment extraction, or splitting at consecutive low-quality bases. Every segment is filtered on its own.
- **Tagged FASTQ.** FASTQ whose headers carry SAM aux tags (`samtools fastq -T MM,ML,MN`) is trimmed with the same tag rewriting as uBAM: `MM`/`ML`/`MN` are rebuilt and per-base arrays sliced for every output segment.
- **Formats.** FASTQ, gzip and BGZF FASTQ, unaligned BAM, and unaligned CRAM as input; the same as output, with BAM and CRAM converting to each other and to FASTQ. CRAM needs no reference. Formats are detected from the path or the stream, including on stdin. A directory of files is merged in one run.
- **Pipeline integration.** `--summary-json` writes the resolved settings and all counters as JSON. `--preserve-order` keeps the input order under multithreading. Malformed tags are counted and reported rather than fatal.
- **Performance.** Multithreaded trimming, encoding, and decoding; `-t N` uses about N cores. Adapter search is SIMD bit-parallel ([sassy](https://github.com/RagnarGrootKoerkamp/sassy)). BAM and BGZF I/O use `noodles` with `libdeflate`. No `htslib` is required at build or run time.

## Installation

Bioconda:

```bash
conda install -c conda-forge -c bioconda whittle
```

Prebuilt binaries for Linux and macOS (x86-64 and arm64, glibc and static musl) are on the [Releases](https://github.com/erdikilic/whittle/releases) page. Each tarball includes the man page, which is also in [`man/`](man). Linux x86-64 archives ending in `-x86-64-v4` use AVX-512 in the adapter search and run only on CPUs with AVX-512 (`grep avx512f /proc/cpuinfo` prints a line on such a CPU).

crates.io. The adapter search requires AVX2 on x86-64, and `cargo install` does not read the repository's `.cargo/config.toml`, so the target is passed explicitly:

```bash
RUSTFLAGS="-C target-cpu=x86-64-v3" cargo install whittle
```

From source (Rust 1.99 or newer):

```bash
git clone https://github.com/erdikilic/whittle
cd whittle
cargo build --release   # target/release/whittle
```

## Usage

Filter and trim FASTQ: crop 20 bp from each end, quality-trim the ends below Q8, keep reads of at least 500 bp and Q10.

```bash
whittle -i reads.fastq.gz -o trimmed.fastq.gz --trim-front 20 --trim-tail 20 \
  --quality-trim ends --quality-cutoff 8 --min-length 500 --min-quality 10 -t 8
```

Trim unaligned BAM, split at low-quality interior regions, and rewrite the modification tags of every output read.

```bash
whittle -i reads.bam -o trimmed.bam --trim-front 10 --trim-tail 10 \
  --quality-trim segments --quality-cutoff 9 --min-length 1000
```

Trim FASTQ exported with its tags; the tags are rewritten the same way.

```bash
samtools fastq -T MM,ML,MN reads.bam | whittle -o trimmed.fastq.gz -H 10 -T 10 \
  --quality-trim ends --quality-cutoff 10
```

Trim adapters with a kit preset. Interior adapters split the read.

```bash
whittle -i reads.bam -o trimmed.bam --adapter-preset lsk114 -l 500
whittle -i reads.fastq.gz -o trimmed.fastq.gz --adapter-preset nbd114 -t 16
```

Trim amplicon primers with the `mab114` preset (the kit's seven 16S and five ITS primers) or a custom FASTA. IUPAC codes are accepted; `primer` or `barcode` in a header sets the entry's role. The presets `ont` and `all` leave 16S and ITS primers on the reads.

```bash
whittle -i 16s.fastq.gz -o trimmed.fastq.gz --adapter-preset mab114
whittle -i 16s.fastq.gz -o trimmed.fastq.gz -a primers.fa
```

```
>27F primer
AGAGTTTGATYMTGGCTCAG
>1492R primer
TACGGYTACCTTGTTACGACTT
```

Assign the reads of a pooled run to targets by the sequences at their ends:
`--targets` (repeatable) takes a TSV or FASTA sheet of forward and reverse
sequences (primer pairs, primer mixes, barcodes or adapters), the preset
`mab114` (the kit's 16S and ITS primer mixes), or an inline target such as
`16S:F:SEQ[,SEQ...]:R:SEQ[,SEQ...]`, and tags each record `wt:Z`; an `-o`
template writes each target to its own file.

```bash
whittle -i pool.bam -o out/{barcode}.{target}.fastq.gz --targets mab114
```

Trim PacBio SMRTbell adapters and split concatemers.

```bash
whittle -i hifi.bam -o trimmed.bam --adapter-preset pacbio
```

Discover adapters de novo: report the candidates, or trim with them directly.

```bash
whittle -i reads.fastq.gz --adapter-discover-only
whittle -i reads.fastq.gz -o trimmed.fastq.gz --adapter-discover
```

Discovery proceeds in layers from each read end: adapter, barcode flanks,
barcodes and primers, each accepted with its own read support and insert
boundary. Barcode panels are clustered from the reads between their flanks. A preset or FASTA given with `--adapter-discover` is trimmed first
and discovery continues beyond it, which recovers unknown primers behind a
known kit. It can recover multiple recurrent adapters and degenerate primers
from the same sample. Exact k-mer assembly and batched sassy alignments determine the sequences;
catalog matches provide names only. Minority families require independent read
support and enrichment near read ends; short repeats are excluded. Conserved
amplicon sequence is excluded when reads without a primer establish the insert
boundary. Candidates with unresolved boundaries are skipped. For known primers,
an explicit FASTA or kit preset remains the most direct choice; see
[adapter discovery](docs/adapters.md#adapter-discovery) for sampling
requirements and limitations.

Select reads by their aux tags before trimming: drop adaptive-sampling
rejects, or keep duplex reads only.

```bash
whittle -i reads.bam -o kept.bam --tag-filter '[er]!="data_service_unblock_mux_change"' -l 500
whittle -i reads.bam -o duplex.bam --tag-filter '[dx]==1' --rejected-output rejected.bam
```

Merge a directory, convert BAM to FASTQ, and write a machine-readable summary.

```bash
whittle -i fastq_pass/barcode03/ -o barcode03.fastq.gz --quality-trim ends --quality-cutoff 10
whittle -i reads.bam -o reads.fastq.gz -l 500 --quiet --summary-json qc.json
```

`whittle --help` lists every option; [docs/cli.md](docs/cli.md) describes them.

## Quality filtering and trimming

`--min-quality` and `--max-quality` filter each output segment using the
calculation selected by `--quality-mode`: `mean` (average error probability
converted to Phred, the default), `phred-mean` (average Phred score), or
`median`. This setting does not affect trimming or splitting.
`--max-expected-errors ERRORS` rejects a segment whose summed per-base error
probabilities exceed ERRORS, an absolute budget per segment meant for amplicons of
a fixed length ([details](docs/cli.md#quality-filtering-and-trimming)).

| Operation | Parameters | Behavior |
|---|---|---|
| Fixed crop | `--trim-front BASES`, `--trim-tail BASES` | Remove a fixed number of bases from each adapter-derived segment's 5' and 3' ends after barcode restriction |
| Quality end trimming | `--quality-trim ends --quality-cutoff PHRED` | Trim each end until reaching a base at or above the cutoff |
| Best segment | `--quality-trim best-segment --quality-cutoff PHRED` | Select the highest-scoring contiguous segment using cumulative error probabilities (modified Mott); bases below the cutoff can be retained |
| Maximal segments | `--quality-trim segments --quality-cutoff PHRED` | Keep every maximal-scoring segment under the best-segment score, so a low-quality interior region splits the read and both flanks are kept |
| Low-quality runs | `--quality-trim runs --quality-cutoff PHRED`, `--min-low-quality-run BASES` | Split at the specified number of consecutive bases below the cutoff; retain shorter internal stretches |

`--quality-trim` selects one of the four methods, and `--quality-cutoff` is
required with it. The method applies separately to each segment produced by
adapter processing, and the filters apply after it. `--min-length` sets the
minimum retained segment length; `--min-low-quality-run` sets the number of
consecutive low-quality bases that split a read under `runs`.
`--quality-end-cutoff` trims the ends of every `segments` or `runs` piece at
a stricter cutoff than the split, so a read splits only at long weak interior
regions while its ends are trimmed more strictly.

Notes on quality filtering ([details](docs/cli.md#quality-filtering-and-trimming)):

- The default `mean` averages per-base error probabilities and converts back to Phred, as dorado, chopper, NanoFilt and Filtlong do; `-q Q` then keeps segments whose expected error rate (expected errors divided by length) is at most `10^(-Q/10)`, the test of `vsearch --fastq_maxee_rate`. `phred-mean` averages Phred values, as fastp and fastplong do, and gives much higher values on reads with many bases at the quality cap.
- `--quality-mode` affects only `-q`/`-Q`. The trimming methods and `--max-expected-errors` use per-base qualities, and a recomputed dorado `qs` tag is always the error-probability mean of the kept segment.
- dorado computes `qs` over the bases after the first 60, so `-q` and a read's `qs` can differ; `--tag-filter '[qs]>=10'` filters on dorado's own value.
- PacBio HiFi base QVs are binned on current instruments and read accuracy is in the `rq` tag: filter HiFi reads with `--tag-filter '[rq]>=0.99'` rather than a mean recomputed from binned QVs. Quality trimming is rarely needed for HiFi.
- `-q` limits the error rate per base whatever the length; `--max-expected-errors` limits the total per segment, so long reads need a higher per-base accuracy to pass. Use it for fixed-length amplicons, not for genomic long reads.
- `--quality-trim ends` stops at the first base at or above the cutoff, so a single good base inside a low-quality tail ends trimming; `best-segment` and `segments` score the whole tail and do not stop there.
- Most long-read uses need no quality trimming, only a length and quality filter. Use `best-segment` for reads with low-quality ends and `segments` for reads with low-quality interior regions.

`--head-crop` and `--tail-crop` are accepted for `--trim-front` and
`--trim-tail` without appearing in `--help`; the short options are `-H` and
`-T`.

## Trimming pipeline

Adapter preparation loads a FASTA or preset, or discovers adapters from sampled
original reads. Sampled reads remain in the processing stream. Processing then
follows this order:

1. **Adapters.** Search the original read, trim terminal adapters, primers and barcodes, and split at interior ones. Clean each new end. Reads without a match continue as one segment.
2. **Barcodes.** Barcode spans recorded in the `bi` tag are removed where a barcode sequence is found at them.
3. **Fixed crop.** `--trim-front` and `--trim-tail` crop each retained adapter-derived segment once.
4. **Quality.** Apply the `--quality-trim` method to each cropped segment. `segments` and `runs` can produce further segments; these are not cropped again.
5. **Filter.** Each final segment must pass the length, quality, and GC bounds.
6. **Output.** Rewrite tags against each surviving interval and write the records.

Final segments are numbered once, in their order along the original read.
Existing PacBio query intervals in read names are updated on crops as well as
splits. Tagged FASTQ headers are detected per record, including after plain
records in a merged directory.

Two adapter segments that each split into two quality segments produce
`<read>_segment_1` through `<read>_segment_4`. Filtering preserves the indices
of surviving segments. PacBio records use final query-coordinate names.
Every stage retains original-read coordinates, and tags are rewritten once
against each final interval ([docs/tags.md](docs/tags.md)).

## Formats

| input \ output | FASTQ | FASTQ.gz | FASTQ.bgz | BAM | CRAM |
|---|:---:|:---:|:---:|:---:|:---:|
| FASTQ, FASTQ.gz, FASTQ.bgz | yes | yes | yes | no | no |
| unaligned BAM | yes | yes | yes | yes | yes |
| unaligned CRAM | yes | yes | yes | yes | yes |

Formats are taken from the path extension, a stream sniff, or `--input-format`/`--output-format`. FASTQ-to-BAM and FASTQ-to-CRAM are not supported, since a FASTQ read carries no header from which to build a record. CRAM output is CRAM 3.0 with rANS codecs and needs no reference ([docs/cli.md](docs/cli.md#cram)).

## Documentation

| Page | Contents |
|---|---|
| [docs/cli.md](docs/cli.md) | Options, format selection, directory input, summary JSON, logging and progress |
| [docs/adapters.md](docs/adapters.md) | Adapter roles, partial adapters, chimera splitting, presence detection, de novo inference, kit catalog |
| [docs/tags.md](docs/tags.md) | Handling of `MM`/`ML`/`MN`, kinetics, and ONT signal tags |
| [CHANGELOG.md](CHANGELOG.md) | Release history |
| [CONTRIBUTING.md](CONTRIBUTING.md) | Building, testing, commit conventions, style |

## Limitations

- **Unaligned BAM and CRAM only.** Aligned records are refused; there is no CIGAR or POS adjustment for mapped reads.
- **No FASTQ-to-BAM or FASTQ-to-CRAM.** BAM- and CRAM-to-FASTQ are supported.
- **`--min-length` applies after trimming**, per output segment, not to the raw read.
- **BAM and CRAM folder output requires matching read groups.** Conflicting definitions are rejected.
- **Signal rewriting requires model direction.** `--update-moves` uses a DNA or RNA `basecall_model` in the BAM read-group description, or the model a dorado read-group id names (`<run_id>_<model>`), which is all tagged FASTQ input carries.
- **One quality-trim method per run.** `--quality-trim` takes one method; `-H`/`-T` combine with any of them.

## Citation

If you use whittle, please cite the preprint:

Kılıç E, Otlu B. whittle: annotation-preserving trimming and filtering of long reads. bioRxiv
(2026). https://doi.org/10.64898/2026.11.27.769621

The software archive is available on Zenodo: https://doi.org/10.5281/zenodo.21355498

## License

[Apache-2.0](LICENSE). Copyright 2026 Erdi Kılıç.
