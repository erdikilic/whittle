//! End-to-end CRAM coverage through the compiled binary: CRAM input and
//! output in every pairing with BAM and FASTQ, container record counters,
//! stdin detection, rejected output and the refusals.

use std::io::Write as _;
use std::path::Path;

use assert_cmd::Command;
use noodles_bam as bam;
use noodles_cram as cram;
use noodles_sam::alignment::RecordBuf;
use noodles_sam::alignment::io::Write as _;
use noodles_sam::alignment::record::Flags;
use noodles_sam::alignment::record::data::field::Tag;
use noodles_sam::alignment::record_buf::data::field::Value;
use noodles_sam::alignment::record_buf::data::field::value::Array;
use noodles_sam::{self as sam};

/// Reads in the fixture: more than one CRAM container's worth, so record
/// counters and container order are exercised.
const READS: usize = 2500;

/// Builds read `i` of the fixture: a varying length, an adapter-free
/// sequence, mods on every other read and an `xs` integer tag.
fn fixture_record(i: usize) -> RecordBuf {
    let len = 60 + (i * 37) % 140;
    let bases = b"ACGT";
    let sequence: Vec<u8> = (0..len)
        .map(|j| bases[(i * 7 + j * 3 + j / 5) % 4])
        .collect();
    let mut record = RecordBuf::default();
    *record.flags_mut() = Flags::UNMAPPED;
    *record.name_mut() = Some(format!("read{i}").into_bytes().into());
    *record.quality_scores_mut() = (0..len)
        .map(|j| ((i + j) % 40) as u8 + 2)
        .collect::<Vec<_>>()
        .into();
    let cs = sequence.iter().filter(|&&b| b == b'C').count();
    *record.sequence_mut() = sequence.into();
    let data = record.data_mut();
    if i.is_multiple_of(2) && cs > 0 {
        data.insert(
            Tag::BASE_MODIFICATIONS,
            Value::String(format!("C+m?{};", ",0".repeat(cs)).into_bytes().into()),
        );
        data.insert(
            Tag::BASE_MODIFICATION_PROBABILITIES,
            Value::Array(Array::UInt8(
                (0..cs).map(|k| (k * 13 % 256) as u8).collect(),
            )),
        );
    }
    data.insert(Tag::new(b'x', b's'), Value::Int32(i as i32));
    record
}

fn write_bam(path: &Path) {
    let header = sam::Header::default();
    let mut writer = bam::io::Writer::new(std::fs::File::create(path).unwrap());
    writer.write_header(&header).unwrap();
    for i in 0..READS {
        writer
            .write_alignment_record(&header, &fixture_record(i))
            .unwrap();
    }
    writer.try_finish().unwrap();
}

/// A record reduced to what BAM and CRAM must agree on: name, flags,
/// sequence, qualities and the tags in tag order. CRAM stores `RG` as its own
/// data series and no mapping quality for an unmapped record, so tag order and
/// MAPQ are left out.
type Comparable = (Vec<u8>, u16, Vec<u8>, Vec<u8>, Vec<(Tag, String)>);

fn comparable(record: &RecordBuf) -> Comparable {
    let mut tags: Vec<(Tag, String)> = record
        .data()
        .iter()
        .map(|(tag, value)| (tag, format!("{value:?}")))
        .collect();
    tags.sort_by_key(|(tag, _)| *tag);
    (
        record.name().map_or_default(|n| n.to_vec()),
        u16::from(record.flags()),
        record.sequence().as_ref().to_vec(),
        record.quality_scores().as_ref().to_vec(),
        tags,
    )
}

fn read_bam(path: &Path) -> Vec<Comparable> {
    let mut reader = bam::io::Reader::new(std::fs::File::open(path).unwrap());
    let header = reader.read_header().unwrap();
    reader
        .record_bufs(&header)
        .map(|r| comparable(&r.unwrap()))
        .collect()
}

fn read_cram(path: &Path) -> Vec<Comparable> {
    let mut reader = cram::io::reader::Builder::default()
        .build_from_path(path)
        .unwrap();
    let header = reader.read_header().unwrap();
    reader
        .records(&header)
        .map(|r| comparable(&r.unwrap()))
        .collect()
}

/// Checks the container record counters run 0, n1, n1 + n2, ... and returns
/// the number of data containers.
fn assert_record_counters(path: &Path, records: usize) -> usize {
    let mut reader = cram::io::reader::Builder::default()
        .build_from_path(path)
        .unwrap();
    reader.read_header().unwrap();
    let mut container = cram::io::reader::Container::default();
    let (mut expected, mut containers) = (0u64, 0);
    while reader.read_container(&mut container).unwrap() != 0 {
        let header = container.header();
        assert_eq!(header.record_counter(), expected, "container {containers}");
        expected += header.record_count() as u64;
        containers += 1;
    }
    assert_eq!(expected, records as u64);
    containers
}

/// Reads of the fixture shorter than 100 bases, which `-l 100` drops.
fn dropped_by_min_length() -> u64 {
    (0..READS).filter(|&i| 60 + (i * 37) % 140 < 100).count() as u64
}

fn whittle() -> Command {
    let mut cmd = Command::cargo_bin("whittle").unwrap();
    cmd.env_remove("WHITTLE_LOG").arg("--quiet");
    cmd
}

fn run(input: &Path, output: &Path, threads: &str) {
    whittle()
        .args([
            "-t",
            threads,
            "-l",
            "100",
            "--trim-front",
            "3",
            "--preserve-order",
            "-i",
        ])
        .arg(input)
        .arg("-o")
        .arg(output)
        .assert()
        .success();
}

#[test]
fn cram_output_and_input_match_the_bam_path() {
    let dir = tempfile::tempdir().unwrap();
    let bam_in = dir.path().join("in.bam");
    write_bam(&bam_in);
    let reference = dir.path().join("ref.bam");
    run(&bam_in, &reference, "1");
    let expected = read_bam(&reference);

    for threads in ["1", "4"] {
        // BAM to CRAM.
        let cram_out = dir.path().join(format!("out{threads}.cram"));
        run(&bam_in, &cram_out, threads);
        assert_eq!(read_cram(&cram_out), expected, "BAM to CRAM, -t {threads}");
        assert!(assert_record_counters(&cram_out, expected.len()) > 1);

        // CRAM to BAM, from an untrimmed CRAM of the input.
        let cram_in = dir.path().join(format!("in{threads}.cram"));
        whittle()
            .args(["-t", threads, "--preserve-order", "-i"])
            .arg(&bam_in)
            .arg("-o")
            .arg(&cram_in)
            .assert()
            .success();
        let bam_out = dir.path().join(format!("out{threads}.bam"));
        run(&cram_in, &bam_out, threads);
        assert_eq!(read_bam(&bam_out), expected, "CRAM to BAM, -t {threads}");

        // CRAM to CRAM.
        let cram_cram = dir.path().join(format!("cc{threads}.cram"));
        run(&cram_in, &cram_cram, threads);
        assert_eq!(
            read_cram(&cram_cram),
            expected,
            "CRAM to CRAM, -t {threads}"
        );
    }
}

#[test]
fn cram_to_fastq_matches_bam_to_fastq() {
    let dir = tempfile::tempdir().unwrap();
    let bam_in = dir.path().join("in.bam");
    write_bam(&bam_in);
    let cram_in = dir.path().join("in.cram");
    whittle()
        .args(["--preserve-order", "-i"])
        .arg(&bam_in)
        .arg("-o")
        .arg(&cram_in)
        .assert()
        .success();
    let from_bam = dir.path().join("bam.fastq");
    let from_cram = dir.path().join("cram.fastq");
    for (input, output) in [(&bam_in, &from_bam), (&cram_in, &from_cram)] {
        whittle()
            .args([
                "-t",
                "4",
                "-l",
                "100",
                "--preserve-order",
                "--fastq-tags",
                "all",
                "-i",
            ])
            .arg(input)
            .arg("-o")
            .arg(output)
            .assert()
            .success();
    }
    let from_bam = std::fs::read_to_string(&from_bam).unwrap();
    let from_cram = std::fs::read_to_string(&from_cram).unwrap();
    assert_eq!(from_bam.lines().count(), from_cram.lines().count());
    for (a, b) in from_bam.lines().zip(from_cram.lines()) {
        assert_eq!(a, b);
    }
}

#[test]
fn cram_on_stdin_is_detected_by_its_magic() {
    let dir = tempfile::tempdir().unwrap();
    let bam_in = dir.path().join("in.bam");
    write_bam(&bam_in);
    let cram_in = dir.path().join("in.cram");
    whittle()
        .args(["--preserve-order", "-i"])
        .arg(&bam_in)
        .arg("-o")
        .arg(&cram_in)
        .assert()
        .success();
    let out = dir.path().join("out.bam");
    whittle()
        .args(["-l", "100", "--preserve-order", "-o"])
        .arg(&out)
        .write_stdin(std::fs::read(&cram_in).unwrap())
        .assert()
        .success();
    assert_eq!(
        read_bam(&out).len() as u64,
        READS as u64 - dropped_by_min_length()
    );
}

#[test]
fn rejected_reads_of_a_cram_run_can_be_written_as_cram() {
    let dir = tempfile::tempdir().unwrap();
    let bam_in = dir.path().join("in.bam");
    write_bam(&bam_in);
    let out = dir.path().join("out.cram");
    let rejected = dir.path().join("rejected.cram");
    whittle()
        .args(["-t", "4", "-l", "100", "-i"])
        .arg(&bam_in)
        .arg("-o")
        .arg(&out)
        .arg("--rejected-output")
        .arg(&rejected)
        .assert()
        .success();
    let rejected = read_cram(&rejected);
    assert_eq!(rejected.len() as u64, dropped_by_min_length());
    let reason = Tag::new(b'w', b'r');
    assert!(rejected.iter().all(|r| {
        r.4.iter()
            .any(|(tag, v)| *tag == reason && v.contains("too_short"))
    }));
}

#[test]
fn fastq_to_cram_is_refused() {
    let dir = tempfile::tempdir().unwrap();
    let fastq = dir.path().join("in.fastq");
    let mut f = std::fs::File::create(&fastq).unwrap();
    writeln!(f, "@r1\nACGT\n+\nIIII").unwrap();
    whittle()
        .arg("-i")
        .arg(&fastq)
        .arg("-o")
        .arg(dir.path().join("out.cram"))
        .assert()
        .failure()
        .stderr(predicates::str::contains(
            "FASTQ-to-CRAM conversion is not supported",
        ));
}

#[test]
fn aligned_cram_is_refused() {
    use std::num::NonZero;

    use noodles_core::Position;
    use noodles_fasta as fasta;
    use noodles_sam::alignment::record::cigar::Op;
    use noodles_sam::alignment::record::cigar::op::Kind;
    use noodles_sam::header::record::value::Map;
    use noodles_sam::header::record::value::map::ReferenceSequence;

    let dir = tempfile::tempdir().unwrap();
    let reference: Vec<u8> = (0..200).map(|i| b"ACGT"[i % 4]).collect();
    let repository = fasta::Repository::new(vec![fasta::Record::new(
        fasta::record::Definition::new("chr1", None),
        fasta::record::Sequence::from(reference.clone()),
    )]);
    let header = sam::Header::builder()
        .add_reference_sequence(
            "chr1",
            Map::<ReferenceSequence>::new(NonZero::new(reference.len()).unwrap()),
        )
        .build();
    let mut record = RecordBuf::default();
    *record.name_mut() = Some(b"r1".into());
    *record.reference_sequence_id_mut() = Some(0);
    *record.alignment_start_mut() = Position::new(11);
    *record.cigar_mut() = [Op::new(Kind::Match, 50)].into_iter().collect();
    *record.sequence_mut() = reference[10..60].to_vec().into();
    *record.quality_scores_mut() = vec![30; 50].into();

    let path = dir.path().join("aligned.cram");
    let mut writer = cram::io::writer::Builder::default()
        .set_reference_sequence_repository(repository)
        .build_from_path(&path)
        .unwrap();
    writer.write_header(&header).unwrap();
    writer.write_alignment_record(&header, &record).unwrap();
    writer.try_finish(&header).unwrap();
    drop(writer);

    for threads in ["1", "4"] {
        whittle()
            .args(["-t", threads, "-i"])
            .arg(&path)
            .arg("-o")
            .arg(dir.path().join("out.bam"))
            .assert()
            .failure()
            .stderr(predicates::str::contains("holds aligned records"));
    }
}

#[test]
fn keyed_targets_cram_outputs_count_from_zero_per_file() {
    let dir = tempfile::tempdir().unwrap();
    let bam_in = dir.path().join("in.bam");
    let header = sam::Header::default();
    let fwd_a = b"ACGTACGTACGTACGTAC";
    let rev_a = b"TGCATGCATGCATGCATG";
    let fwd_b = b"GGCCAAGGCCAAGGCCAA";
    let rev_b = b"CCTTGACCTTGACCTTGA";
    let mut writer = bam::io::Writer::new(std::fs::File::create(&bam_in).unwrap());
    writer.write_header(&header).unwrap();
    let body = b"ATGCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATC";
    for i in 0..2400usize {
        let mut seq = Vec::new();
        if i % 2 == 0 {
            seq.extend_from_slice(fwd_a);
            seq.extend_from_slice(body);
            seq.extend_from_slice(rev_a);
        } else {
            seq.extend_from_slice(fwd_b);
            seq.extend_from_slice(body);
            seq.extend_from_slice(rev_b);
        }
        let mut rec = RecordBuf::default();
        *rec.flags_mut() = Flags::UNMAPPED;
        *rec.name_mut() = Some(format!("r{i}").into_bytes().into());
        *rec.quality_scores_mut() = vec![30; seq.len()].into();
        *rec.sequence_mut() = seq.into();
        writer.write_alignment_record(&header, &rec).unwrap();
    }
    writer.try_finish().unwrap();

    for threads in ["1", "4"] {
        let out_dir = dir.path().join(format!("split_{threads}"));
        let template = out_dir.join("{target}.cram");
        whittle()
            .args([
                "-t",
                threads,
                "--targets",
                "A:F:ACGTACGTACGTACGTAC:R:TGCATGCATGCATGCATG",
                "--targets",
                "B:F:GGCCAAGGCCAAGGCCAA:R:CCTTGACCTTGACCTTGA",
                "-i",
            ])
            .arg(&bam_in)
            .arg("-o")
            .arg(&template)
            .assert()
            .success();
        let a = out_dir.join("A.cram");
        let b = out_dir.join("B.cram");
        assert_eq!(read_cram(&a).len(), 1200);
        assert_eq!(read_cram(&b).len(), 1200);
        assert!(assert_record_counters(&a, 1200) >= 1);
        assert!(assert_record_counters(&b, 1200) >= 1);
    }
}

#[test]
fn mixed_bam_and_cram_folder_merges_cleanly() {
    let dir = tempfile::tempdir().unwrap();
    let folder = dir.path().join("in");
    std::fs::create_dir(&folder).unwrap();
    let bam_part = folder.join("part_1.bam");
    write_bam(&bam_part);
    let cram_part = folder.join("part_2.cram");
    whittle()
        .args(["--preserve-order", "-i"])
        .arg(&bam_part)
        .arg("-o")
        .arg(&cram_part)
        .assert()
        .success();

    let out_cram = dir.path().join("merged.cram");
    whittle()
        .args(["-t", "4", "-l", "100", "--preserve-order", "-i"])
        .arg(&folder)
        .arg("-o")
        .arg(&out_cram)
        .assert()
        .success();
    let kept = READS - dropped_by_min_length() as usize;
    assert_eq!(read_cram(&out_cram).len(), kept * 2);
    assert!(assert_record_counters(&out_cram, kept * 2) > 1);
}

#[test]
fn cram_missing_sequence_and_empty_output_match_bam() {
    let dir = tempfile::tempdir().unwrap();
    let header = sam::Header::default();

    // Missing sequence (`*`) alongside a normal record: the empty read is
    // dropped as trimmed_to_nothing and the normal record survives.
    let cram_in = dir.path().join("with_empty.cram");
    let mut w = cram::io::writer::Builder::default()
        .build_from_path(&cram_in)
        .unwrap();
    w.write_header(&header).unwrap();
    let mut empty = RecordBuf::default();
    *empty.flags_mut() = Flags::UNMAPPED;
    *empty.name_mut() = Some(b"empty".into());
    w.write_alignment_record(&header, &empty).unwrap();
    let mut full = RecordBuf::default();
    *full.flags_mut() = Flags::UNMAPPED;
    *full.name_mut() = Some(b"full".into());
    *full.sequence_mut() = b"ACGTACGT".to_vec().into();
    *full.quality_scores_mut() = vec![30; 8].into();
    w.write_alignment_record(&header, &full).unwrap();
    w.try_finish(&header).unwrap();
    drop(w);

    let out = dir.path().join("out.cram");
    whittle()
        .args(["-t", "4", "-i"])
        .arg(&cram_in)
        .arg("-o")
        .arg(&out)
        .assert()
        .success();
    let got = read_cram(&out);
    assert_eq!(got.len(), 1);
    assert_eq!(got[0].0, b"full");
    assert_eq!(assert_record_counters(&out, 1), 1);

    // Filtering out every read still writes a valid empty CRAM with its EOF container.
    let empty_out = dir.path().join("empty_out.cram");
    whittle()
        .args(["-t", "4", "-l", "999999", "-i"])
        .arg(&cram_in)
        .arg("-o")
        .arg(&empty_out)
        .assert()
        .success();
    assert_eq!(read_cram(&empty_out).len(), 0);
    assert_eq!(assert_record_counters(&empty_out, 0), 0);
}

#[cfg(unix)]
#[test]
fn cram_missing_qualities_is_refused() {
    use rust_htslib::bam::{self as hts, Format as HtsFormat, Header as HtsHeader};

    let dir = tempfile::tempdir().unwrap();
    let no_qual = dir.path().join("no_qual.cram");
    let mut writer = hts::Writer::from_path(&no_qual, &HtsHeader::new(), HtsFormat::Cram).unwrap();
    let mut rec = hts::Record::new();
    rec.set(b"noq", None, b"ACGTACGT", &[0xff; 8]);
    rec.set_unmapped();
    writer.write(&rec).unwrap();
    drop(writer);

    whittle()
        .args(["-t", "4", "-i"])
        .arg(&no_qual)
        .arg("-o")
        .arg(dir.path().join("should_fail.cram"))
        .assert()
        .failure()
        .stderr(predicates::str::contains("QUAL length 0"));
}

#[test]
fn cram_discover_only_and_cross_format_rejected_output() {
    let dir = tempfile::tempdir().unwrap();
    let bam_in = dir.path().join("in.bam");
    write_bam(&bam_in);
    let cram_in = dir.path().join("in.cram");
    whittle()
        .args(["-i"])
        .arg(&bam_in)
        .arg("-o")
        .arg(&cram_in)
        .assert()
        .success();

    // Discover-only stops early on a multithreaded CRAM stream without writing `-o`.
    let untouched = dir.path().join("untouched.cram");
    whittle()
        .args([
            "-t",
            "4",
            "--adapter-discover-only",
            "--adapter-sample-reads",
            "100",
            "-i",
        ])
        .arg(&cram_in)
        .arg("-o")
        .arg(&untouched)
        .assert()
        .success();
    assert!(!untouched.exists());

    // BAM main output with CRAM rejected output, and CRAM main with BAM rejected.
    let kept_bam = dir.path().join("kept.bam");
    let rej_cram = dir.path().join("rej.cram");
    whittle()
        .args(["-t", "4", "-l", "100", "-i"])
        .arg(&cram_in)
        .arg("-o")
        .arg(&kept_bam)
        .arg("--rejected-output")
        .arg(&rej_cram)
        .assert()
        .success();
    assert_eq!(read_cram(&rej_cram).len() as u64, dropped_by_min_length());

    let kept_cram = dir.path().join("kept.cram");
    let rej_bam = dir.path().join("rej.bam");
    whittle()
        .args(["-t", "4", "-l", "100", "-i"])
        .arg(&cram_in)
        .arg("-o")
        .arg(&kept_cram)
        .arg("--rejected-output")
        .arg(&rej_bam)
        .assert()
        .success();
    assert_eq!(read_bam(&rej_bam).len() as u64, dropped_by_min_length());
}
