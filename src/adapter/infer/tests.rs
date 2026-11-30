use super::*;

fn random_bases(mut state: u64, len: usize) -> Vec<u8> {
    (0..len)
        .map(|_| {
            state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = state;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            z ^= z >> 31;
            b"ACGT"[(z >> 62) as usize]
        })
        .collect()
}

fn infer_owned(reads: &[Vec<u8>]) -> Vec<InferredAdapter> {
    infer_with_known(reads, Vec::new())
}

fn infer_with_known(reads: &[Vec<u8>], known: Vec<Adapter>) -> Vec<InferredAdapter> {
    let sample: Vec<&[u8]> = reads.iter().map(Vec::as_slice).collect();
    discover(
        &sample,
        &AdapterConfig {
            adapters: known,
            error_rate: 0.2,
            end_size: 150,
            split: true,
            min_piece: 20,
            candidate_index: std::sync::OnceLock::new(),
            amplicon: false,
            split_of: Vec::new(),
            split_opens: Vec::new(),
        },
    )
}

#[test]
fn recovers_three_distinct_adapters_without_length_cap() {
    let adapters: Vec<Vec<u8>> = [27, 43, 71]
        .into_iter()
        .enumerate()
        .map(|(i, len)| random_bases(313 + i as u64, len))
        .collect();
    let reads: Vec<Vec<u8>> = (0..900)
        .map(|i| {
            let mut read = adapters[i % 3].clone();
            read.extend(random_bases(4321 + i as u64, 250));
            read
        })
        .collect();
    let found = infer_owned(&reads);
    for seq in &adapters {
        assert!(
            found.iter().any(|d| d.adapter.seq == *seq),
            "missing {}: {found:?}",
            String::from_utf8_lossy(seq)
        );
    }
    assert_eq!(found.len(), 3);
}

#[test]
fn recovers_minority_adapter_beside_a_dominant_family() {
    let common = random_bases(47319, 31);
    let rare = random_bases(18971, 43);
    let reads: Vec<Vec<u8>> = (0..2000)
        .map(|i| {
            let mut read = match i % 100 {
                0..=69 => common.clone(),
                70..=74 => rare.clone(),
                _ => Vec::new(),
            };
            read.extend(random_bases(18231 + i, 420));
            read
        })
        .collect();
    let found = infer_owned(&reads);
    assert!(found.iter().any(|d| d.adapter.seq == common), "{found:?}");
    assert!(found.iter().any(|d| d.adapter.seq == rare), "{found:?}");
    assert_eq!(found.len(), 2, "{found:?}");
}

#[test]
fn tandem_repeat_ends_do_not_produce_adapters() {
    let reads: Vec<Vec<u8>> = (0..600)
        .map(|i| {
            let mut read = b"TTAGGG".repeat(10);
            if i % 3 == 0 {
                read[19] = b'C';
            }
            read.extend(random_bases(87123 + i, 400));
            read
        })
        .collect();
    let found = infer_owned(&reads);
    assert!(found.is_empty(), "{found:?}");
}

#[test]
fn minority_primer_uses_unprimed_insert_boundaries() {
    let primer = random_bases(88971, 24);
    let anchor = random_bases(34723, 140);
    let reads: Vec<Vec<u8>> = (0..2000)
        .map(|i| {
            let mut read = if i % 20 == 0 {
                primer.clone()
            } else {
                Vec::new()
            };
            read.extend_from_slice(&anchor);
            read.extend(random_bases(8921 + i, 300));
            read
        })
        .collect();
    let found = infer_owned(&reads);
    assert_eq!(found.len(), 1, "{found:?}");
    assert_eq!(found[0].adapter.seq, primer);
}

#[test]
fn kmer_support_counts_independent_windows() {
    let seed = b"ACGTCAGTGCATGACT";
    let repeated = seed.repeat(5);
    let windows = vec![repeated.as_slice(), seed.as_slice()];
    let counts = top_kmers(&windows, 16, 500);
    assert_eq!(
        counts
            .iter()
            .find(|(key, _)| *key == encode_kmer(seed).unwrap())
            .unwrap()
            .1,
        2
    );
    assert!(top_kmers(&[b"TTAGGGTTAGGGTTAGGG"], 16, 500).is_empty());
}

#[test]
fn clean_conserved_inserts_are_not_adapters() {
    let prefix = random_bases(7877, 140);
    let suffix = random_bases(4512, 140);
    let reads: Vec<Vec<u8>> = (0..400)
        .map(|i| {
            let mut read = prefix.clone();
            read.extend(random_bases(915 + i, 200));
            read.extend_from_slice(&suffix);
            read
        })
        .collect();
    assert!(infer_owned(&reads).is_empty());
}

#[test]
fn variable_conserved_inserts_extend_beyond_assembly_windows() {
    let anchors: Vec<_> = (0..4)
        .map(|i| (random_bases(7877 + i, 120), random_bases(4512 + i, 120)))
        .collect();
    let reads: Vec<Vec<u8>> = (0..2000)
        .map(|i| {
            let (prefix, suffix) = &anchors[i % anchors.len()];
            let mut read = prefix.clone();
            read.extend(random_bases(915 + i as u64, 300));
            read.extend_from_slice(suffix);
            let mutations = random_bases(54371 + i as u64, read.len() * 5);
            let mut mutated = Vec::new();
            for (&base, event) in read.iter().zip(mutations.as_chunks::<5>().0) {
                match encode_kmer(&event[..4]).unwrap() {
                    0..=4 => mutated.push(event[4]),
                    5..=6 => {},
                    7 => mutated.extend_from_slice(&[base, event[4]]),
                    _ => mutated.push(base),
                }
            }
            mutated
        })
        .collect();
    let found = infer_owned(&reads);
    assert!(found.is_empty(), "{found:?}");
}

#[test]
fn recovers_degenerate_primers_at_conserved_insert_boundaries() {
    let front = b"TCGATGARYCTACGTGACCT";
    let rear = b"GCTAGTACCGATGCTAGTCA";
    let prefix = random_bases(712, 140);
    let suffix = random_bases(815, 140);
    let reads: Vec<Vec<u8>> = (0..500usize)
        .map(|i| {
            let mut read = Vec::new();
            if i % 5 != 0 {
                read.extend_from_slice(front);
                read[7] = b"AG"[(i / 5) % 2];
                read[8] = b"CT"[(i / 10) % 2];
            }
            read.extend_from_slice(&prefix);
            read.extend(random_bases(9712 + i as u64, 200));
            read.extend_from_slice(&suffix);
            if i % 5 != 0 {
                read.extend_from_slice(rear);
            }
            read
        })
        .collect();
    let found = infer_owned(&reads);
    assert!(found.iter().any(|d| d.adapter.seq == front), "{found:?}");
    assert!(found.iter().any(|d| d.adapter.seq == rear), "{found:?}");
    assert_eq!(found.len(), 2, "{found:?}");
}

#[test]
fn ambiguity_codes_cover_exactly_the_voted_bases() {
    for mask in 1..16 {
        let bases = crate::adapter::search::iupac_bases(ambiguity_code(mask)).unwrap();
        let actual = bases
            .iter()
            .fold(0usize, |m, &b| m | (1 << encode_kmer(&[b]).unwrap()));
        assert_eq!(actual, mask);
    }
}

#[test]
fn distinct_primers_at_one_insert_boundary_remain_distinct() {
    let primers = [random_bases(7651, 22), random_bases(2157, 24)];
    let insert = random_bases(2871, 140);
    let reads: Vec<Vec<u8>> = (0..600)
        .map(|i| {
            let mut read = Vec::new();
            if i % 5 != 0 {
                read.extend_from_slice(&primers[i % 2]);
            }
            read.extend_from_slice(&insert);
            read.extend(random_bases(159 + i as u64, 200));
            read
        })
        .collect();
    let found = infer_owned(&reads);
    for primer in &primers {
        assert!(found.iter().any(|d| d.adapter.seq == *primer), "{found:?}");
    }
    assert_eq!(found.len(), 2);
}

#[test]
fn truncated_insert_anchor_recovers_distinct_upstream_primers() {
    let primers = [random_bases(7651, 22), random_bases(2157, 24)];
    let insert = random_bases(2871, 140);
    let reads: Vec<Vec<u8>> = (0..600)
        .map(|i| {
            let mut read = Vec::new();
            if i % 5 != 0 {
                read.extend_from_slice(&primers[i % 2]);
            }
            read.extend_from_slice(&insert);
            read.truncate(WINDOW_LEN);
            read
        })
        .collect();
    let windows: Vec<&[u8]> = reads.iter().map(Vec::as_slice).collect();
    let found = contrast_boundary(&insert[1..90], &windows, End::Five, 0.2)
        .unwrap()
        .primers;
    assert_eq!(found.len(), 2);
    for primer in &primers {
        assert!(found.contains(primer), "{found:?}");
    }
}

/// Encoding then decoding a k-mer is the identity.
#[test]
fn kmer_codec_roundtrips() {
    let k = b"ACGTACGTACGTACGT"; // 16bp
    let code = encode_kmer(k).unwrap();
    assert_eq!(decode_kmer(code, 16), k);
}

/// `encode_kmer` rejects ambiguity codes, lowercase bases and over-long
/// k-mers.
#[test]
fn encode_rejects_non_acgt() {
    assert_eq!(encode_kmer(b"ACGTN"), None);
    assert_eq!(encode_kmer(b"acgt"), None); // lowercase not accepted
    assert_eq!(encode_kmer(&[b'A'; 33]), None); // > 32 bases rejected
}

/// A short read yields itself as both windows and an empty read yields
/// nothing.
#[test]
fn end_windows_slices_both_ends() {
    let r1: &[u8] = b"AAAACCCCGGGGTTTTACGTACGT"; // 24bp
    let r2: &[u8] = b"TTTT"; // 4bp, below w: the whole read at both ends
    let sample: Vec<&[u8]> = vec![r1, r2, b""]; // empty skipped
    let (five, three) = end_windows(&sample, 8);
    assert_eq!(five, vec![&r1[..8], r2]); // first 8, then the whole short read
    assert_eq!(three, vec![&r1[16..], r2]); // last 8, then the whole short read
}

/// A window holding an ambiguity code is dropped from that end only.
#[test]
fn end_windows_drop_windows_holding_ambiguity_codes() {
    let r1: &[u8] = b"AAAANCCCGGGGTTTTACGTACGT"; // `N` in the 5' window only
    let r2: &[u8] = b"acgtacgtacgtacgtacgtacgn"; // `n` in the 3' window only
    let sample: Vec<&[u8]> = vec![r1, r2];
    let (five, three) = end_windows(&sample, 8);
    assert_eq!(five, vec![&r2[..8]]);
    assert_eq!(three, vec![&r1[16..]]);
}

/// A 16-mer planted in every window ranks first over unique filler.
#[test]
fn top_kmers_ranks_planted_over_background() {
    let planted = b"ACGTCAGTGCATGACT";
    let mut owned: Vec<Vec<u8>> = Vec::new();
    for i in 0..50u8 {
        let mut wnd = planted.to_vec();
        // An uncalled separator prevents shifted copies of the seed.
        wnd.push(b'N');
        wnd.extend_from_slice(&[b'B' + (i % 4), b'C', b'G', b'T']);
        owned.push(wnd);
    }
    let windows: Vec<&[u8]> = owned.iter().map(Vec::as_slice).collect();
    let ranked = top_kmers(&windows, 16, 500);
    assert_eq!(decode_kmer(ranked[0].0, 16), planted);
    assert_eq!(ranked[0].1, 50);
}

/// A homopolymer window contributes no k-mer.
#[test]
fn top_kmers_drops_homopolymer() {
    let windows: Vec<&[u8]> = vec![b"AAAAAAAAAAAAAAAA"]; // pure homopolymer, 16bp
    assert!(
        top_kmers(&windows, 16, 500).is_empty(),
        "Low-complexity k-mer dropped"
    );
}

/// Each window counts once however often the k-mer occurs, and a
/// reverse-complement occurrence does not count.
#[test]
fn windows_containing_counts_windows_once_and_ignores_rc() {
    use crate::adapter::search::new_searcher_fwd;
    // The k-mer is not its own reverse complement, so the RC case is
    // meaningful: revcomp(AAAACCCCGGGGTATG) = CATACCCCGGGGTTTT.
    let kmer = b"AAAACCCCGGGGTATG"; // 16bp
    let w0v = b"TTAAAACCCCGGGGTATGTT".to_vec(); // exact occurrence
    let w1v = b"TTAAAACACCGGGGTATGTT".to_vec(); // 1 substitution (C to A)
    let mut w2v = b"AAAACCCCGGGGTATG".to_vec(); // k-mer twice; counted once
    w2v.extend_from_slice(b"GGGGAAAACCCCGGGGTATG");
    let w3v = b"TTCATACCCCGGGGTTTTTT".to_vec(); // reverse-complement only
    let windows: Vec<&[u8]> = vec![&w0v, &w1v, &w2v, &w3v];
    let mut s = new_searcher_fwd();
    // w0 (exact), w1 (1 edit) and w2 (twice, counted once) give 3; w3 (RC
    // only) is excluded.
    assert_eq!(windows_containing(&mut s, kmer, &windows, 2), 3);
}

/// Overlapping 4-mers that tile ACGTACG with descending weights along the
/// intended path reconstruct it: ACGT(9), CGTA(8), GTAC(7), TACG(6).
#[test]
fn bounded_heaviest_path_reconstructs_known_consensus() {
    let mk = |s: &[u8], w: u32| (encode_kmer(s).unwrap(), w);
    let nodes = vec![
        mk(b"ACGT", 9),
        mk(b"CGTA", 8),
        mk(b"GTAC", 7),
        mk(b"TACG", 6),
    ];
    let (cons, profile, weight) = bounded_heaviest_path(&nodes, 4, 100).unwrap();
    assert_eq!(cons, b"ACGTACG"); // ACGT + C + A + G: 4 nodes give 7 nt
    assert_eq!(profile.len(), cons.len());
    assert_eq!(weight, 9 + 8 + 7 + 6);
}

/// On the 2-node cycle ATAT, TATA, ATAT (k = 4) the visited set stops the
/// walk after each node is used once, so the consensus is a short simple
/// path rather than a repeat filling `lmax`.
#[test]
fn bounded_heaviest_path_terminates_on_cycle() {
    let mk = |s: &[u8], w: u32| (encode_kmer(s).unwrap(), w);
    let nodes = vec![mk(b"ATAT", 5), mk(b"TATA", 5)];
    let (cons, _profile, _w) = bounded_heaviest_path(&nodes, 4, 12).unwrap();
    assert!(cons.len() <= 12, "No loop: each node used at most once");
    assert!(cons.starts_with(b"ATAT") || cons.starts_with(b"TATA"));
}

/// Two non-overlapping tilings with different bases peel as two adapters.
#[test]
fn peel_extracts_two_distinct_adapters() {
    let mk = |s: &[u8], w: u32| (encode_kmer(s).unwrap(), w);
    let nodes = vec![
        // Adapter 1: ACGTACG..., high weight.
        mk(b"ACGT", 100),
        mk(b"CGTA", 99),
        mk(b"GTAC", 98),
        // Adapter 2: TTGGTTG..., lower weight.
        mk(b"TTGG", 90),
        mk(b"TGGT", 89),
        mk(b"GGTT", 88),
    ];
    let paths = peel_paths(nodes, 4, End::Five);
    assert_eq!(paths.len(), 2);
    assert!(paths[0].starts_with(b"ACGT"));
    assert!(paths[1].starts_with(b"TTGG"));
}

/// An exact catalog sequence is named at 100 percent identity.
#[test]
fn name_against_matches_catalog_entry() {
    let refs = vec![Adapter {
        name: "SQK-TEST".into(),
        seq: b"ACGTACGTACGTACGT".to_vec(),
        role: Role::Adapter,
    }];
    let hits = name_against(b"ACGTACGTACGTACGT", &refs, 0.2);
    assert_eq!(hits[0].0, "SQK-TEST");
    assert!((hits[0].1 - 100.0).abs() < 1e-3);
}

/// A consensus that matches a primer mix and one of its variants at the same
/// identity is named after the mix, the primer listed first in
/// `catalog::MARKER_PRIMERS`, and not after the alphabetically first name.
#[test]
fn name_against_breaks_identity_ties_by_marker_primer_order() {
    let refs = crate::adapter::preset::preset(crate::adapter::preset::Kit::ALL);
    let hits = name_against(b"AGAGTTTGATCATGGCTCAG", &refs, 0.2);
    let tied: Vec<&str> = hits
        .iter()
        .filter(|(_, pct)| (pct - hits[0].1).abs() < 1e-3)
        .map(|(name, _)| name.as_str())
        .collect();
    assert!(tied.len() >= 2, "{hits:?}");
    assert_eq!(hits[0].0, "16S_mix_F", "{hits:?}");
}

/// On a 20 bp reference with a budget of floor(0.2 * 20) = 4 edits, two
/// substitutions (90 percent) name it, three (85 percent) still do, and
/// four (80 percent) do not.
#[test]
fn name_against_requires_high_identity() {
    let reference = b"GGGGTTTTGGGGTTTTGGGG";
    let refs = vec![Adapter {
        name: "REF".into(),
        seq: reference.to_vec(),
        role: Role::Adapter,
    }];
    let mutate = |count: usize| -> Vec<u8> {
        let mut seq = reference.to_vec();
        for i in 0..count {
            seq[3 + 5 * i] = b'C';
        }
        seq
    };
    assert_eq!(name_against(&mutate(2), &refs, 0.2).len(), 1);
    assert_eq!(name_against(&mutate(3), &refs, 0.2).len(), 1);
    assert!(
        name_against(&mutate(4), &refs, 0.2).is_empty(),
        "80 percent identity is below the naming floor"
    );
}

/// Reads starting with an exact catalog adapter (`LSK109_front`) yield an
/// adapter named `inferred_1` that carries the catalog match separately.
#[test]
fn discovered_adapters_are_named_by_order_with_catalog_annotation() {
    let adapter: &[u8] = b"AATGTACTTCGTTCAGTTACGTATTGCT";
    let mut owned: Vec<Vec<u8>> = Vec::new();
    for i in 0..300usize {
        let mut read = adapter.to_vec();
        let mut state = 0x9e37_79b9_7f4a_7c15u64.wrapping_add(i as u64);
        for _ in 0..120usize {
            state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = state;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            z ^= z >> 31;
            read.push(b"ACGT"[((z >> 62) & 0b11) as usize]);
        }
        owned.push(read);
    }
    let sample: Vec<&[u8]> = owned.iter().map(Vec::as_slice).collect();
    let base = AdapterConfig {
        adapters: vec![],
        error_rate: 0.2,
        end_size: 150,
        split: true,
        min_piece: 1,
        candidate_index: std::sync::OnceLock::new(),
        amplicon: false,
        split_of: Vec::new(),
        split_opens: Vec::new(),
    };
    let found = discover(&sample, &base);
    assert!(!found.is_empty(), "The planted adapter is discovered");
    for (i, d) in found.iter().enumerate() {
        assert_eq!(d.adapter.name, format!("inferred_{}", i + 1));
    }
    assert_eq!(
        found[0].name_hits.first().map(|(name, _)| name.as_str()),
        Some("LSK109_front"),
        "The catalog match is an annotation: {:?}",
        found[0].name_hits
    );
}

/// Sixty `N`s then random bases: windows holding the run are dropped, so
/// no poly-A-leading consensus is assembled from them.
#[test]
fn discover_finds_nothing_in_ambiguity_runs() {
    let mut owned: Vec<Vec<u8>> = Vec::new();
    for i in 0..200usize {
        let mut read = vec![b'N'; 60];
        let mut state = 0x9e37_79b9_7f4a_7c15u64.wrapping_add(i as u64);
        for _ in 0..100usize {
            state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = state;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            z ^= z >> 31;
            read.push(b"ACGT"[((z >> 62) & 0b11) as usize]);
        }
        owned.push(read);
    }
    let sample: Vec<&[u8]> = owned.iter().map(Vec::as_slice).collect();
    let base = AdapterConfig {
        adapters: vec![],
        error_rate: 0.2,
        end_size: 150,
        split: true,
        min_piece: 1,
        candidate_index: std::sync::OnceLock::new(),
        amplicon: false,
        split_of: Vec::new(),
        split_opens: Vec::new(),
    };
    let found = discover(&sample, &base);
    assert!(
        found.is_empty(),
        "An N run is not adapter evidence (got {found:?})"
    );
}

/// A catalog-like adapter planted at the 5' end of 500 synthetic reads with
/// about 10 percent substitution error is recovered within a small edit
/// distance. The noise is a fixed permutation of error positions per read
/// index, with no RNG.
#[test]
fn discover_recovers_planted_adapter_under_error() {
    let adapter: &[u8] = b"AATGTACTTCGTTCAGTTACGTATTGCT"; // 28bp, SQK-NSK007-like
    let mut owned: Vec<Vec<u8>> = Vec::new();
    for i in 0..500usize {
        let mut read = adapter.to_vec();
        // Deterministic genomic tail from a splitmix64-style mix. A formula
        // linear in the position modulo 4 collapses to a phase-rotated ACGT
        // tandem repeat, which is a spurious signal in 100% of reads that
        // crowds out the planted adapter.
        let mut state = 0x9e37_79b9_7f4a_7c15u64.wrapping_add(i as u64);
        for _ in 0..120usize {
            state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = state;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            z ^= z >> 31;
            read.push(b"ACGT"[((z >> 62) & 0b11) as usize]);
        }
        // Deterministic substitutions at roughly 10% of adapter positions.
        for p in (0..adapter.len()).step_by(10) {
            let q = (p + i) % adapter.len();
            read[q] = b"ACGT"[(read[q] as usize + 1) % 4];
        }
        owned.push(read);
    }
    let sample: Vec<&[u8]> = owned.iter().map(Vec::as_slice).collect();
    let base = AdapterConfig {
        adapters: vec![],
        error_rate: 0.2,
        end_size: 150,
        split: true,
        min_piece: 1,
        candidate_index: std::sync::OnceLock::new(),
        amplicon: false,
        split_of: Vec::new(),
        split_opens: Vec::new(),
    };
    let found = discover(&sample, &base);
    assert!(!found.is_empty(), "At least one adapter discovered");
    // The top candidate is close to the planted sequence.
    let top = &found[0];
    assert!(top.adapter.seq.len() >= MIN_PATTERN_LEN);
    // Near-match to the planted adapter; recovery is approximate.
    let mut s = new_ambiguous_searcher();
    let k = (0.25 * adapter.len() as f64).ceil() as usize;
    assert!(
        !hits(&mut s, &top.adapter.seq, adapter, k).is_empty()
            || !hits(&mut s, adapter, &top.adapter.seq, k).is_empty(),
        "Recovered adapter is within 25% edit distance of the planted one"
    );
}

/// `adapter` is planted at the 5' end with heavy substitutions (weak
/// recovery) and its exact reverse complement at the 3' end (strong
/// recovery) of every read. The noisy 5' and exact 3' reconstructions are
/// one family, which discovery reports once, with the support of the
/// stronger 3' end.
#[test]
fn discover_dual_end_adapter_gets_max_support() {
    let adapter: &[u8] = b"AATGTACTTCGTTCAGTTACGTATTGCT"; // 28bp
    let rc: Vec<u8> = adapter
        .iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            _ => unreachable!("Adapter is pure ACGT"),
        })
        .collect();
    let mut owned: Vec<Vec<u8>> = Vec::new();
    for i in 0..200usize {
        // 5' copy: deterministic substitutions at every 6th (shifted)
        // position; weak but still independently recoverable.
        let mut read = adapter.to_vec();
        for p in (0..adapter.len()).step_by(6) {
            let q = (p + i) % adapter.len();
            read[q] = b"ACGT"[(read[q] as usize + 1) % 4];
        }
        // Deterministic non-periodic genomic middle, from the same
        // splitmix64 mix as the other `discover_*` fixtures.
        let mut state = 0x9e37_79b9_7f4a_7c15u64.wrapping_add(i as u64);
        for _ in 0..150usize {
            state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = state;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            z ^= z >> 31;
            read.push(b"ACGT"[((z >> 62) & 0b11) as usize]);
        }
        // 3' copy: exact reverse complement with no error, giving strong
        // recovery.
        read.extend_from_slice(&rc);
        owned.push(read);
    }
    let sample: Vec<&[u8]> = owned.iter().map(Vec::as_slice).collect();
    let base = AdapterConfig {
        adapters: vec![],
        error_rate: 0.2,
        end_size: 150,
        split: true,
        min_piece: 1,
        candidate_index: std::sync::OnceLock::new(),
        amplicon: false,
        split_of: Vec::new(),
        split_opens: Vec::new(),
    };
    let found = discover(&sample, &base);

    // The merged entry is the one near the planted adapter; recovery is
    // approximate, so the match is within 25% edit distance.
    let mut s = new_ambiguous_searcher();
    let k = (0.25 * adapter.len() as f64).ceil() as usize;
    let near: Vec<&InferredAdapter> = found
        .iter()
        .filter(|d| {
            !hits(&mut s, &d.adapter.seq, adapter, k).is_empty()
                || !hits(&mut s, adapter, &d.adapter.seq, k).is_empty()
        })
        .collect();
    assert_eq!(
        near.len(),
        1,
        "The shared 5'/3' adapter is discovered as a single entry: {found:?}"
    );

    // The reported support reflects the stronger 3' end, not the weaker 5'
    // end alone (about 0.18).
    assert!(
        near[0].support > 0.7,
        "Merged adapter's support ({}) must reflect the max across ends \
             (the 3' end recovers at about 1.0), not the weaker 5' end alone (about 0.18)",
        near[0].support
    );
}

/// Deterministic non-periodic background (SplitMix64-derived bases) yields
/// no adapter.
#[test]
fn discover_finds_nothing_in_clean_reads() {
    let mut owned: Vec<Vec<u8>> = Vec::new();
    for i in 0..300usize {
        let mut read = Vec::new();
        let mut state = 0x9e37_79b9_7f4a_7c15u64.wrapping_add(i as u64);
        for _ in 0..200usize {
            state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = state;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            z ^= z >> 31;
            read.push(b"ACGT"[((z >> 62) & 0b11) as usize]);
        }
        owned.push(read);
    }
    let sample: Vec<&[u8]> = owned.iter().map(Vec::as_slice).collect();
    let base = AdapterConfig {
        adapters: vec![],
        error_rate: 0.2,
        end_size: 150,
        split: true,
        min_piece: 1,
        candidate_index: std::sync::OnceLock::new(),
        amplicon: false,
        split_of: Vec::new(),
        split_opens: Vec::new(),
    };
    let found = discover(&sample, &base);
    assert!(
        found.is_empty(),
        "No spurious adapter in clean reads (got {found:?})"
    );
}

/// With `len <= cap` every window is returned in order (step 1).
#[test]
fn stride_sample_is_identity_when_within_cap() {
    let a: &[u8] = b"A";
    let b: &[u8] = b"C";
    let c: &[u8] = b"G";
    let windows: Vec<&[u8]> = vec![a, b, c];
    assert_eq!(stride_sample(&windows, 4), windows);
}

/// A four-element sample spans all 13 input positions rather than a prefix.
#[test]
fn stride_sample_spans_the_whole_range_not_just_a_prefix() {
    let bytes: Vec<u8> = (0..13u8).map(|i| b'A' + i).collect();
    let windows: Vec<&[u8]> = bytes.iter().map(std::slice::from_ref).collect();
    let sampled = stride_sample(&windows, 4);
    assert!(sampled.len() <= 4);
    // Expected indices: 0, 4, 8, 12.
    assert_eq!(
        sampled,
        vec![windows[0], windows[4], windows[8], windows[12]]
    );
    let last_idx = 12usize; // index of the last sampled window
    assert!(
        last_idx >= (13usize * 2).div_ceil(3),
        "Last sampled window must fall in the last third of the range, not a prefix"
    );
    assert_eq!(*sampled.last().unwrap(), windows[last_idx]);
}

/// The adapter occurs only in the latter half of an 8001-read sample, so
/// the bounded recount has to cover the complete input range. Ignored by
/// default; `cargo test --lib` runs it only when `--ignored` is passed
/// through to the test binary.
#[test]
#[ignore]
fn discover_is_not_order_biased_by_recount_window_cap() {
    // 28 bp, as in the other discover_* fixtures.
    let adapter: &[u8] = b"AATGTACTTCGTTCAGTTACGTATTGCT";
    let n_clean = RECOUNT_WINDOWS + 1;
    let n_planted = RECOUNT_WINDOWS; // 4000

    // Deterministic non-periodic background, from the same splitmix64 mix
    // as the other `discover_*` fixtures.
    let splitmix_tail = |i: usize, len: usize| -> Vec<u8> {
        let mut state = 0x9e37_79b9_7f4a_7c15u64.wrapping_add(i as u64);
        let mut out = Vec::with_capacity(len);
        for _ in 0..len {
            state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = state;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            z ^= z >> 31;
            out.push(b"ACGT"[((z >> 62) & 0b11) as usize]);
        }
        out
    };

    let mut owned: Vec<Vec<u8>> = Vec::with_capacity(n_clean + n_planted);
    for i in 0..n_clean {
        owned.push(splitmix_tail(i, 40)); // pure background, no adapter
    }
    for i in 0..n_planted {
        let mut read = adapter.to_vec();
        read.extend(splitmix_tail(n_clean + i, 12));
        owned.push(read);
    }
    let sample: Vec<&[u8]> = owned.iter().map(Vec::as_slice).collect();
    let base = AdapterConfig {
        adapters: vec![],
        error_rate: 0.2,
        end_size: 150,
        split: true,
        min_piece: 1,
        candidate_index: std::sync::OnceLock::new(),
        amplicon: false,
        split_of: Vec::new(),
        split_opens: Vec::new(),
    };
    let found = discover(&sample, &base);
    assert!(
        !found.is_empty(),
        "Adapter present in a clear majority of reads after the first \
             RECOUNT_WINDOWS must be discovered (got {found:?})"
    );
    let mut s = new_ambiguous_searcher();
    let k = (0.25 * adapter.len() as f64).ceil() as usize;
    assert!(
        found.iter().any(|d| {
            !hits(&mut s, &d.adapter.seq, adapter, k).is_empty()
                || !hits(&mut s, adapter, &d.adapter.seq, k).is_empty()
        }),
        "Discovered adapters must include one within 25% edit distance \
             of the planted adapter: {found:?}"
    );
}

/// Lowercase reads produce the same inferred adapter as uppercase DNA, and
/// the discovered sequence is uppercase.
#[test]
fn discover_recovers_planted_adapter_from_lowercase_reads() {
    let adapter: &[u8] = b"AATGTACTTCGTTCAGTTACGTATTGCT"; // 28bp
    let mut owned: Vec<Vec<u8>> = Vec::new();
    for i in 0..500usize {
        let mut read = adapter.to_vec();
        let mut state = 0x9e37_79b9_7f4a_7c15u64.wrapping_add(i as u64);
        for _ in 0..120usize {
            state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = state;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            z ^= z >> 31;
            read.push(b"ACGT"[((z >> 62) & 0b11) as usize]);
        }
        let lower: Vec<u8> = read.iter().map(u8::to_ascii_lowercase).collect();
        owned.push(lower);
    }
    let sample: Vec<&[u8]> = owned.iter().map(Vec::as_slice).collect();
    let base = AdapterConfig {
        adapters: vec![],
        error_rate: 0.2,
        end_size: 150,
        split: true,
        min_piece: 1,
        candidate_index: std::sync::OnceLock::new(),
        amplicon: false,
        split_of: Vec::new(),
        split_opens: Vec::new(),
    };
    let found = discover(&sample, &base);
    assert!(
        !found.is_empty(),
        "Lowercase reads must be inferable (got {found:?})"
    );
    let top = &found[0];
    let mut s = new_ambiguous_searcher();
    let k = (0.25 * adapter.len() as f64).ceil() as usize;
    assert!(
        !hits(&mut s, &top.adapter.seq, adapter, k).is_empty()
            || !hits(&mut s, adapter, &top.adapter.seq, k).is_empty(),
        "Discovered adapter (seq {:?}) must be within 25% edit distance \
             of the uppercase planted adapter",
        String::from_utf8_lossy(&top.adapter.seq)
    );
    // The discovered sequence is uppercase ACGT and carries no lowercase
    // byte through from the input.
    assert!(
        top.adapter.seq.iter().all(u8::is_ascii_uppercase),
        "Discovered sequence must be uppercase: {:?}",
        String::from_utf8_lossy(&top.adapter.seq)
    );
}

fn rc(seq: &[u8]) -> Vec<u8> {
    crate::adapter::reverse_complement(seq)
}

fn contains(hay: &[u8], needle: &[u8]) -> bool {
    needle.len() <= hay.len() && hay.windows(needle.len()).any(|w| w == needle)
}

#[test]
fn known_adapter_precedes_a_discovered_primer_layer() {
    let adapter = random_bases(5011, 30);
    let primer = random_bases(5023, 22);
    let reads: Vec<Vec<u8>> = (0..600)
        .map(|i| {
            let mut read = adapter.clone();
            read.extend_from_slice(&primer);
            read.extend(random_bases(7000 + i, 400));
            read
        })
        .collect();
    let known = vec![Adapter {
        name: "known".into(),
        seq: adapter,
        role: Role::Adapter,
    }];
    let found = infer_with_known(&reads, known);
    assert_eq!(found.len(), 1, "{found:?}");
    assert_eq!(found[0].adapter.seq, primer);
    assert_eq!(found[0].adapter.role, Role::Primer);
    assert_eq!(found[0].layer, 0);
}

/// Reads holding an adapter, a flank, one of eight barcodes and a second
/// flank in front of a random insert, with the parts they are built from.
struct FlankedBarcodes {
    reads: Vec<Vec<u8>>,
    adapter: Vec<u8>,
    flank1: Vec<u8>,
    flank2: Vec<u8>,
    barcodes: Vec<Vec<u8>>,
}

/// The reads of `discovers_barcode_layer_between_flanks`.
fn flanked_barcode_reads() -> FlankedBarcodes {
    let adapter = random_bases(6011, 30);
    let flank1 = random_bases(6023, 16);
    let flank2 = random_bases(6031, 32);
    let barcodes: Vec<Vec<u8>> = (0..8).map(|i| random_bases(6100 + i, 24)).collect();
    let reads: Vec<Vec<u8>> = (0..1600)
        .map(|i| {
            let mut read = adapter.clone();
            read.extend_from_slice(&flank1);
            read.extend_from_slice(&barcodes[i % 8]);
            read.extend_from_slice(&flank2);
            read.extend(random_bases(9000 + i as u64, 400));
            read
        })
        .collect();
    FlankedBarcodes {
        reads,
        adapter,
        flank1,
        flank2,
        barcodes,
    }
}

#[test]
fn discovers_barcode_layer_between_flanks() {
    let FlankedBarcodes {
        reads,
        adapter,
        flank1,
        flank2,
        barcodes,
    } = flanked_barcode_reads();
    let found = infer_owned(&reads);
    for d in &found {
        let technical = barcodes.iter().any(|b| {
            contains(
                &[&adapter[..], &flank1, b, &flank2].concat(),
                &d.adapter.seq,
            )
        });
        assert!(technical, "{:?}", String::from_utf8_lossy(&d.adapter.seq));
        let expected = if contains(&d.adapter.seq, &adapter[..16]) {
            Role::Adapter
        } else if barcodes.iter().any(|b| contains(&d.adapter.seq, &b[4..20])) {
            Role::Barcode
        } else {
            Role::Primer
        };
        assert_eq!(d.adapter.role, expected, "{d:?}");
    }
    assert!(
        found
            .iter()
            .any(|d| d.layer == 0 && contains(&d.adapter.seq, &adapter[..16]))
    );
    assert!(
        found
            .iter()
            .any(|d| d.layer > 0 && contains(&d.adapter.seq, &flank2)),
        "{found:?}"
    );
    let recovered = barcodes
        .iter()
        .filter(|b| {
            found
                .iter()
                .any(|d| d.adapter.role == Role::Barcode && contains(&d.adapter.seq, &b[4..20]))
        })
        .count();
    assert!(recovered >= 6, "{recovered} barcodes recovered: {found:?}");
    let cfg = AdapterConfig {
        adapters: found.into_iter().map(|d| d.adapter).collect(),
        error_rate: 0.2,
        end_size: 150,
        split: true,
        min_piece: 20,
        candidate_index: std::sync::OnceLock::new(),
        amplicon: false,
        split_of: Vec::new(),
        split_opens: Vec::new(),
    };
    for read in reads.iter().take(16) {
        let segments = crate::adapter::adapter_segments(read, &cfg);
        assert_eq!(segments, vec![(102, read.len())], "{segments:?}");
    }
}

/// Lowercase reads resolve a variable layer to the same sequences as the
/// uppercase reads, including the clustered barcode panel.
#[test]
fn lowercase_reads_resolve_the_barcode_layer() {
    let reads = flanked_barcode_reads().reads;
    let lower: Vec<Vec<u8>> = reads.iter().map(|r| r.to_ascii_lowercase()).collect();
    let sequences = |found: Vec<InferredAdapter>| -> Vec<(Vec<u8>, Role, usize)> {
        found
            .into_iter()
            .map(|d| (d.adapter.seq, d.adapter.role, d.layer))
            .collect()
    };
    let upper = sequences(infer_owned(&reads));
    assert!(upper.iter().any(|d| d.1 == Role::Barcode), "{upper:?}");
    assert_eq!(sequences(infer_owned(&lower)), upper);
}

/// A candidate held by too few sample windows to measure its depth is
/// dropped with the fragments in the gap of a variable layer.
#[test]
fn variable_layer_drops_a_candidate_without_depth() {
    let flank = random_bases(6031, 32);
    let barcodes: Vec<Vec<u8>> = (0..4).map(|i| random_bases(6100 + i, 24)).collect();
    let reads: Vec<Vec<u8>> = (0..400)
        .map(|i| {
            let mut read = barcodes[i % 4].clone();
            read.extend_from_slice(&flank);
            read.extend(random_bases(9000 + i as u64, 150));
            read
        })
        .collect();
    let windows: Vec<&[u8]> = reads.iter().map(|r| &r[..200]).collect();
    let absent = random_bases(7777, 24);
    let candidates: Vec<Candidate> = vec![
        (flank.clone(), 1.0, false, 1000, false, Vec::new()),
        (absent.clone(), 0.05, false, 10, false, Vec::new()),
    ];
    let (kept, members) = with_variable_layer(
        &mut new_ambiguous_searcher(),
        candidates,
        &windows,
        &windows,
        End::Five,
        0.2,
    );
    assert_eq!(members.len(), 4, "{members:?}");
    assert!(kept.iter().any(|c| c.0 == flank));
    assert!(!kept.iter().any(|c| c.0 == absent));
}

#[test]
fn eroded_short_barcodes_end_at_the_insert_boundary() {
    let barcodes: Vec<Vec<u8>> = (0..12).map(|i| random_bases(8100 + i, 16)).collect();
    let reads: Vec<Vec<u8>> = (0..2400)
        .map(|i| {
            let barcode = &barcodes[i % 12];
            let mut read = barcode[(i / 12) % 2..].to_vec();
            read.extend(random_bases(12000 + i as u64, 400));
            read
        })
        .collect();
    let found = infer_owned(&reads);
    for d in &found {
        assert!(
            barcodes.iter().any(|b| contains(b, &d.adapter.seq)),
            "{:?}",
            String::from_utf8_lossy(&d.adapter.seq)
        );
    }
    let recovered = barcodes
        .iter()
        .filter(|b| found.iter().any(|d| contains(&d.adapter.seq, &b[1..])))
        .count();
    assert!(recovered >= 10, "{recovered} barcodes recovered: {found:?}");
}

#[test]
fn conservation_is_judged_against_the_background_composition() {
    let uniform = [0.25; 4];
    let at_rich = [0.4, 0.1, 0.1, 0.4];
    assert!(conserved([97, 1, 1, 1], uniform));
    assert!(conserved([3, 90, 3, 4], at_rich));
    assert!(
        conserved([1, 48, 1, 50], uniform),
        "two-fold degenerate base"
    );
    assert!(
        conserved([1, 48, 1, 50], at_rich),
        "two-fold degenerate base"
    );
    assert!(!conserved([25, 25, 25, 25], uniform));
    assert!(!conserved([30, 20, 20, 30], uniform));
    assert!(!conserved([40, 10, 10, 40], at_rich));
    assert!(!conserved([47, 8, 5, 40], at_rich));
}

/// Returns `len` bases of which about 78% are A or T, the composition of
/// the most AT-rich sequenced genomes.
fn at_rich_bases(seed: u64, len: usize) -> Vec<u8> {
    let first = random_bases(seed ^ 0x5555, len);
    let second = random_bases(seed ^ 0xaaaa, len);
    random_bases(seed, len)
        .into_iter()
        .zip(first.into_iter().zip(second))
        .map(|(base, draws)| match (base, draws) {
            (b'C' | b'G', (b'A' | b'G' | b'T', b'A' | b'G')) => b'A',
            (b'C' | b'G', (b'A' | b'G' | b'T', b'T')) => b'T',
            _ => base,
        })
        .collect()
}

#[test]
fn eroded_short_barcodes_end_at_an_at_rich_insert_boundary() {
    let barcodes: Vec<Vec<u8>> = (0..12).map(|i| random_bases(8300 + i, 16)).collect();
    let reads: Vec<Vec<u8>> = (0..2400)
        .map(|i| {
            let barcode = &barcodes[i % 12];
            let mut read = barcode[(i / 12) % 2..].to_vec();
            read.extend(at_rich_bases(14000 + i as u64, 400));
            read
        })
        .collect();
    let found = infer_owned(&reads);
    for d in &found {
        assert!(
            barcodes.iter().any(|b| contains(b, &d.adapter.seq)),
            "{:?}",
            String::from_utf8_lossy(&d.adapter.seq)
        );
    }
    let recovered = barcodes
        .iter()
        .filter(|b| found.iter().any(|d| contains(&d.adapter.seq, &b[1..])))
        .count();
    assert!(recovered >= 10, "{recovered} barcodes recovered: {found:?}");
}

#[test]
fn conserved_insert_mirrored_at_truncated_read_ends_is_excluded() {
    let adapter = random_bases(7011, 30);
    let primer = random_bases(7023, 20);
    let conserved = random_bases(7031, 40);
    let reads: Vec<Vec<u8>> = (0..800)
        .map(|i| {
            let mut read = adapter.clone();
            read.extend_from_slice(&primer);
            read.extend_from_slice(&conserved);
            read.extend(random_bases(11000 + i as u64, 300));
            read.extend(rc(&conserved));
            read.extend_from_slice(&rc(&primer)[..7]);
            read
        })
        .collect();
    let found = infer_owned(&reads);
    assert!(!found.is_empty());
    let technical = [&adapter[..], &primer].concat();
    for d in &found {
        assert!(
            contains(&technical, &d.adapter.seq),
            "{:?}",
            String::from_utf8_lossy(&d.adapter.seq)
        );
    }
    assert!(
        found.iter().any(|d| contains(&d.adapter.seq, &adapter)),
        "{found:?}"
    );
}

/// A barcode construct names no inferred sequence: its `N` block would match
/// any sequence at full identity.
#[test]
fn barcode_construct_names_no_inferred_sequence() {
    let construct = Adapter {
        name: "NB_construct".into(),
        seq: b"ATTGCTAAGGTTAANNNNNNNNNNNNNNNNNNNNNNNNCAGCACCT".to_vec(),
        role: Role::Barcode,
    };
    assert!(name_against(b"TGACTCCTCGCTTTCGA", &[construct], 0.15).is_empty());
}

/// A pattern that shares its outer part with a window and pays for a
/// different inner part in edits does not cover the window; the same pattern
/// covers a window holding all of it.
#[test]
fn windows_covered_requires_the_whole_pattern() {
    let shared = b"ATCTCTCTCAACAACAACAACGGAGGAGGAGGAAAAGAGAGAGAT";
    let mut pattern = shared.to_vec();
    pattern.extend_from_slice(b"TACGGCTACCTTGTTACGACTT");
    let mut other = shared.to_vec();
    other.extend_from_slice(b"AGAGTTTGATCCTGGCTCAGTTACCGATGG");
    let mut own = pattern.clone();
    own.extend_from_slice(b"GGATCCATTAC");
    let mut searcher = crate::adapter::search::new_searcher_fwd();
    let k = edit_budget(0.2, pattern.len());
    let covered = windows_covered(&mut searcher, &pattern, &[&other, &own], k);
    assert_eq!(covered, [false, true]);
}

/// Returns a splitmix64 draw from `state`, advanced in place.
fn draw(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

/// Copies `seq` with `per_mille` errors per thousand bases, a third each
/// substitutions, deletions and insertions.
fn with_errors(seq: &[u8], seed: u64, per_mille: u64) -> Vec<u8> {
    let mut state = seed;
    let mut out = Vec::with_capacity(seq.len() + 8);
    for &base in seq {
        let roll = draw(&mut state) % 3000;
        let pick = b"ACGT"[(draw(&mut state) % 4) as usize];
        if roll < per_mille {
            out.push(if pick == base {
                b"ACGT"[(pick as usize + 1) % 4]
            } else {
                pick
            });
        } else if roll < 2 * per_mille {
        } else if roll < 3 * per_mille {
            out.extend_from_slice(&[base, pick]);
        } else {
            out.push(base);
        }
    }
    out
}

/// Reads of both strands of a cDNA library with 3% errors: the outer
/// adapter, noisier and eroded by a geometric number of bases, a shared core,
/// then one strand primer at the 5' end and the other, reverse complemented,
/// at the 3' end, where less outer adapter remains. The reverse strand primer
/// is followed by a poly(T) run of varying length.
fn strand_primer_reads() -> (Vec<Vec<u8>>, Vec<u8>, Vec<u8>, Vec<u8>) {
    let outer = random_bases(8101, 45);
    let core = random_bases(8111, 40);
    let forward = random_bases(8121, 25);
    let reverse = random_bases(8131, 30);
    let reads = (0..1500u64)
        .map(|i| {
            let mut state = 30_000 + i;
            let mut erosion = 0;
            while erosion < 30 && !draw(&mut state).is_multiple_of(5) {
                erosion += 1;
            }
            let mut read = with_errors(&outer[erosion..], 40_000 + i, 120);
            let mut rest = core.clone();
            rest.extend_from_slice(&forward);
            rest.extend(random_bases(20_000 + i, 400));
            rest.extend(std::iter::repeat_n(b'A', 12 + (i % 9) as usize));
            rest.extend(rc(&reverse));
            rest.extend(rc(&core));
            read.extend(with_errors(&rest, 50_000 + i, 30));
            read.extend(with_errors(
                &rc(&outer)[..5 + (i % 7) as usize],
                60_000 + i,
                120,
            ));
            if i % 2 == 1 { rc(&read) } else { read }
        })
        .collect();
    (reads, core, forward, reverse)
}

/// A shared adapter core that divides into the primers of the two strands
/// is one layer, and each primer is the next; the poly(T) behind the reverse
/// primer is left to the insert. The core lies deeper at the 5' end than its
/// mirror at the 3' end, which keeps less outer adapter.
#[test]
fn shared_core_divides_into_strand_primers() {
    let (reads, core, forward, reverse) = strand_primer_reads();
    let found = infer_owned(&reads);
    let seqs: Vec<Vec<u8>> = found.iter().map(|d| d.adapter.seq.clone()).collect();
    let overlap = |part: &[u8], seq: &[u8]| {
        longest_common_substring(part, seq).max(longest_common_substring(part, &rc(seq)))
    };
    for (part, least) in [(&core, 30), (&forward, 22), (&reverse, 25)] {
        assert!(
            seqs.iter().any(|s| overlap(part, s) >= least),
            "{:?}",
            String::from_utf8_lossy(part)
        );
    }
    for s in &seqs {
        assert!(
            !contains(s, b"TTTTTTTT") && !contains(s, b"AAAAAAAA"),
            "{:?}",
            String::from_utf8_lossy(s)
        );
    }
}

/// A path divides where two continuations keep their support; a degenerate
/// base opens a bubble that rejoins the path and does not divide it.
#[test]
fn division_needs_continuations_that_do_not_rejoin() {
    let shared = random_bases(8201, 30);
    let left = random_bases(8211, 40);
    let right = random_bases(8221, 40);
    let tail = random_bases(8231, 40);
    let mut windows: Vec<Vec<u8>> = Vec::new();
    for i in 0..200 {
        let mut divided = shared.clone();
        divided.extend_from_slice(if i % 2 == 0 { &left } else { &right });
        windows.push(divided);
        let mut bubble = shared.clone();
        bubble.push(if i % 2 == 0 { b'A' } else { b'C' });
        bubble.extend_from_slice(&tail);
        windows.push(bubble);
    }
    let (divided, bubbled): (Vec<&[u8]>, Vec<&[u8]>) = (
        windows.iter().step_by(2).map(Vec::as_slice).collect(),
        windows
            .iter()
            .skip(1)
            .step_by(2)
            .map(Vec::as_slice)
            .collect(),
    );
    let mut cons = shared.clone();
    cons.extend_from_slice(&left);
    let counts = kmer_counts(&divided, KMER_K);
    let edge = division_point(&cons, &counts, 0, cons.len(), End::Five);
    assert_eq!(edge.first().map(|(edge, _)| *edge), Some(shared.len()));

    let mut cons = shared;
    cons.push(b'A');
    cons.extend_from_slice(&tail);
    let counts = kmer_counts(&bubbled, KMER_K);
    assert!(division_point(&cons, &counts, 0, cons.len(), End::Five).is_empty());
}

/// The homopolymer run on the insert-facing side of a sequence is measured
/// from the inner end.
#[test]
fn inner_run_measures_the_insert_facing_homopolymer() {
    assert_eq!(inner_run(b"ACGTTTTTT", End::Five), 6);
    assert_eq!(inner_run(b"AAAAACGT", End::Three), 5);
    assert_eq!(inner_run(b"ACGT", End::Five), 1);
}

/// Returns a random tag of the form `(VVVVTT)x3 VVVVTTT`, drawing each `V`
/// from A, C and G.
fn random_tag(state: &mut u64) -> Vec<u8> {
    let mut tag = Vec::new();
    for block in 0..4 {
        for _ in 0..4 {
            tag.push(b"ACG"[(draw(state) % 3) as usize]);
        }
        tag.extend_from_slice(if block == 3 { b"TTT" } else { b"TT" });
    }
    tag
}

/// The bases behind the primer of a tagged read: a random tag and `GGG`.
fn tag_and_ggg(i: u64) -> Vec<u8> {
    let mut state = 90_000 + i;
    let mut tail = random_tag(&mut state);
    tail.extend_from_slice(b"GGG");
    tail
}

/// Reads of both strands with `per_mille` errors per thousand bases: an
/// adapter, a primer, then `behind(i)` and a 400-base insert. Returns the
/// reads and the adapter followed by the primer.
fn primed_reads(behind: impl Fn(u64) -> Vec<u8>, per_mille: u64) -> (Vec<Vec<u8>>, Vec<u8>) {
    let mut head = random_bases(9101, 30);
    head.extend(random_bases(9111, 24));
    let reads = (0..2000u64)
        .map(|i| {
            let mut read = head.clone();
            read.extend(behind(i));
            read.extend(random_bases(70_000 + i, 400));
            let read = with_errors(&read, 80_000 + i, per_mille);
            if i % 2 == 1 { rc(&read) } else { read }
        })
        .collect();
    (reads, head)
}

/// Windows read inward from each end of `reads`, as discovery orients them.
fn oriented_windows(reads: &[Vec<u8>]) -> Vec<Vec<u8>> {
    reads
        .iter()
        .flat_map(|read| {
            let n = read.len().min(MIRROR_WINDOW);
            [read[..n].to_vec(), rc(&read[read.len() - n..])]
        })
        .collect()
}

/// Returns the degenerate layer behind the primer of `head` in `reads`.
fn layer_behind_primer(reads: &[Vec<u8>], head: &[u8]) -> Option<(Vec<u8>, usize)> {
    let windows = oriented_windows(reads);
    let windows: Vec<&[u8]> = windows.iter().map(Vec::as_slice).collect();
    degenerate_layer(
        &mut crate::adapter::search::new_searcher_fwd(),
        &head[30..],
        &windows,
        base_composition(&windows),
        0.2,
    )
}

/// A random tag behind a primer, with a constrained base set at each
/// position, is a degenerate layer written with ambiguity codes. The layer
/// ends with the `TTT` spacer that closes the tag; the `GGG` behind it is
/// left to the insert.
#[test]
fn random_tag_behind_a_primer_is_a_degenerate_layer() {
    let (reads, head) = primed_reads(tag_and_ggg, 10);
    let (layer, present) = layer_behind_primer(&reads, &head).expect("degenerate layer");
    assert_eq!(layer, b"VVVVTTVVVVTTVVVVTTVVVVTTT");
    assert!(present >= 1800, "{present}");
}

/// At 6% errors, a third of them indels, a deletion inside a run of the
/// tag's degenerate positions lets the realigned tag end short of the run's
/// end, so the tally of the run's last position holds the spacer base behind
/// it; the columns of the whole tag decide that position, and the tag is
/// read whole.
#[test]
fn random_tag_with_indels_is_a_degenerate_layer() {
    let (reads, head) = primed_reads(tag_and_ggg, 60);
    let (layer, present) = layer_behind_primer(&reads, &head).expect("degenerate layer");
    assert_eq!(layer, b"VVVVTTVVVVTTVVVVTTVVVVTTT");
    assert!(present >= 1800, "{present}");
}

/// Discovery reports the degenerate layer behind the primer, and trimming
/// with the discovered set removes the tag and keeps the `GGG` behind it.
#[test]
fn discovery_trims_a_random_tag_behind_a_primer() {
    let (reads, head) = primed_reads(tag_and_ggg, 10);
    let found = infer_owned(&reads);
    let tag = b"VVVVTTVVVVTTVVVVTTVVVVTTT";
    let layer = found
        .iter()
        .find(|d| d.adapter.seq == tag || d.adapter.seq == rc(tag))
        .unwrap_or_else(|| panic!("{found:?}"));
    assert_eq!(layer.adapter.role, Role::Primer);
    let cfg = AdapterConfig {
        adapters: found.into_iter().map(|d| d.adapter).collect(),
        error_rate: 0.2,
        end_size: 150,
        split: true,
        min_piece: 20,
        candidate_index: std::sync::OnceLock::new(),
        amplicon: false,
        split_of: Vec::new(),
        split_opens: Vec::new(),
    };
    for i in 0..16u64 {
        let mut read = head.clone();
        let tagged = read.len() + tag.len();
        read.extend(tag_and_ggg(i));
        read.extend(random_bases(70_000 + i, 400));
        let segments = crate::adapter::adapter_segments(&read, &cfg);
        assert_eq!(segments, vec![(tagged, read.len())], "{segments:?}");
        let reverse = rc(&read);
        let segments = crate::adapter::adapter_segments(&reverse, &cfg);
        assert_eq!(segments, vec![(0, reverse.len() - tagged)], "{segments:?}");
    }
    // A tag alone inside an insert does not split the read.
    let mut state = 1;
    let mut read = random_bases(71_000, 600);
    read.extend(random_tag(&mut state));
    read.extend(random_bases(72_000, 600));
    assert_eq!(
        crate::adapter::adapter_segments(&read, &cfg),
        vec![(0, read.len())]
    );
}

/// A random tag behind a known primer is discovered as the first layer; a
/// known pattern of the tag leaves nothing to discover.
#[test]
fn random_tag_behind_a_known_primer() {
    let (reads, head) = primed_reads(tag_and_ggg, 10);
    let known = |seq: &[u8], role| Adapter {
        name: "known".into(),
        seq: seq.to_vec(),
        role,
    };
    let tag = b"VVVVTTVVVVTTVVVVTTVVVVTTT";
    let found = infer_with_known(&reads, vec![known(&head, Role::Adapter)]);
    let layer = found
        .iter()
        .find(|d| d.adapter.seq == tag || d.adapter.seq == rc(tag))
        .unwrap_or_else(|| panic!("{found:?}"));
    assert_eq!(layer.layer, 0);

    let found = infer_with_known(
        &reads,
        vec![
            known(&head, Role::Adapter),
            known(b"TTTVVVVTTVVVVTTVVVVTTVVVVTTT", Role::Primer),
        ],
    );
    assert!(
        found.iter().all(|d| is_plain_acgt(&d.adapter.seq)),
        "{found:?}"
    );
}

/// Sequence behind a primer that is not a random tag yields no degenerate
/// layer, at 1% and at 6% errors: a random or AT-rich insert, the conserved
/// starts of a few species, which exclude bases at many positions but
/// concentrate in a few combinations, and two alternative primers.
#[test]
fn conserved_or_biased_sequence_behind_a_primer_is_not_a_degenerate_layer() {
    let species: Vec<Vec<u8>> = (0..6).map(|i| random_bases(9200 + i, 60)).collect();
    let alternatives = [random_bases(9301, 40), random_bases(9311, 40)];
    type Behind<'a> = Box<dyn Fn(u64) -> Vec<u8> + 'a>;
    let cases: [(&str, Behind); 4] = [
        ("random insert", Box::new(|_| Vec::new())),
        (
            "AT-rich insert",
            Box::new(|i| at_rich_bases(95_000 + i, 60)),
        ),
        ("species", Box::new(|i| species[(i % 6) as usize].clone())),
        (
            "alternative primers",
            Box::new(|i| alternatives[(i % 2) as usize].clone()),
        ),
    ];
    for (name, behind) in cases {
        for per_mille in [10, 60] {
            let (reads, head) = primed_reads(&behind, per_mille);
            let found = layer_behind_primer(&reads, &head);
            assert!(found.is_none(), "{name} at {per_mille}: {found:?}");
        }
    }
}

/// Discovery reports no degenerate layer behind a primer followed by an
/// AT-rich insert.
#[test]
fn discovery_adds_no_degenerate_layer_before_an_at_rich_insert() {
    let (reads, _) = primed_reads(|i| at_rich_bases(95_000 + i, 60), 10);
    let found = infer_owned(&reads);
    for d in &found {
        assert!(
            is_plain_acgt(&d.adapter.seq),
            "{:?}",
            String::from_utf8_lossy(&d.adapter.seq)
        );
    }
}

/// Returns the configuration that trims with the discovered sequences.
fn trimming_with(found: Vec<InferredAdapter>) -> AdapterConfig {
    AdapterConfig {
        adapters: found.into_iter().map(|d| d.adapter).collect(),
        error_rate: 0.2,
        end_size: 150,
        split: true,
        min_piece: 20,
        candidate_index: std::sync::OnceLock::new(),
        amplicon: false,
        split_of: Vec::new(),
        split_opens: Vec::new(),
    }
}

/// Reads with 2% errors whose adapter is read in two forms, as a sequencer
/// reads the two strands of a Y adapter: the whole front form at every 5'
/// end, and at every 3' end a rear form that lacks the first five bases and
/// the last base of the front form. Both ends are eroded by a few bases.
/// Returns the reads and the two forms.
fn two_form_reads() -> (Vec<Vec<u8>>, Vec<u8>, Vec<u8>) {
    let front = random_bases(9401, 28);
    let rear = rc(&front[5..27]);
    let reads = (0..1500u64)
        .map(|i| {
            let mut read = front[(i % 3) as usize..].to_vec();
            read.extend(random_bases(96_000 + i, 1200));
            read.extend_from_slice(&rear[..rear.len() - (i % 4) as usize]);
            with_errors(&read, 97_000 + i, 20)
        })
        .collect();
    (reads, front, rear)
}

/// An adapter whose rear form ends at a different base on the insert side
/// is discovered in both forms, so a junction holding the rear form splits
/// as one holding the front form does.
#[test]
fn each_end_keeps_its_own_form_of_a_shared_adapter() {
    let (reads, front, rear) = two_form_reads();
    let cfg = trimming_with(infer_owned(&reads));
    for (seed, junction) in (0..16).map(|seed| (seed, if seed % 2 == 0 { &front } else { &rear })) {
        let left = random_bases(98_001 + seed, 6000);
        let right = random_bases(98_101 + seed, 6000);
        let mut read = front.clone();
        read.extend_from_slice(&left);
        read.extend_from_slice(junction);
        read.extend_from_slice(&right);
        read.extend_from_slice(&rear);
        let segments = crate::adapter::adapter_segments(&read, &cfg);
        assert_eq!(segments.len(), 2, "{segments:?} {:?}", cfg.adapters);
        let cut = front.len() + left.len();
        let rejoin = cut + junction.len();
        assert!(
            segments[0].1.abs_diff(cut) <= 3 && segments[1].0.abs_diff(rejoin) <= 6,
            "{segments:?}"
        );
    }
}

/// Reads of both strands with 2% errors of an amplicon library: the 16S
/// 27F primer at the 5' end, the insert, and the 1492R primer at the 3' end.
fn amplicon_reads() -> Vec<Vec<u8>> {
    (0..1500u64)
        .map(|i| {
            let mut read = b"AGAGTTTGATCCTGGCTCAG"[(i % 3) as usize..].to_vec();
            read.extend(random_bases(99_000 + i, 1400));
            read.extend_from_slice(b"AAGTCGTAACAAGGTAACCGTA");
            let read = with_errors(&read, 99_500 + i, 20);
            if i % 2 == 1 { rc(&read) } else { read }
        })
        .collect()
}

/// Marker-gene primers discovered at the read ends keep the primer role: a
/// primer alone inside a read, as at the rRNA operon site of a genomic
/// insert, does not split it; beside the other primer, as at a junction of
/// two amplicons, it does.
#[test]
fn discovered_marker_primers_split_only_beside_a_partner() {
    let found = infer_owned(&amplicon_reads());
    let markers: Vec<&InferredAdapter> = found
        .iter()
        .filter(|d| crate::adapter::matches_marker_primer(&d.adapter.seq, 0.2))
        .collect();
    assert_eq!(markers.len(), 2, "{found:?}");
    assert!(
        markers.iter().all(|d| d.adapter.role == Role::Primer),
        "{found:?}"
    );
    let cfg = trimming_with(found);
    let (left, right) = (random_bases(99_901, 1500), random_bases(99_902, 1500));
    let mut site = left.clone();
    site.extend_from_slice(b"AGAGTTTGATCCTGGCTCAG");
    site.extend_from_slice(&right);
    assert_eq!(
        crate::adapter::adapter_segments(&site, &cfg),
        vec![(0, site.len())]
    );
    let mut junction = left;
    junction.extend_from_slice(b"AAGTCGTAACAAGGTAACCGTA");
    junction.extend_from_slice(b"AGAGTTTGATCCTGGCTCAG");
    junction.extend_from_slice(&right);
    assert_eq!(
        crate::adapter::adapter_segments(&junction, &cfg).len(),
        2,
        "{:?}",
        crate::adapter::adapter_segments(&junction, &cfg)
    );
}

/// The 3' windows of reads with 2% errors that carry one hairpin adapter on
/// the same strand at both ends, as a polymerase reads it: the insert, then
/// the adapter from its first base, eroded at the physical end by up to 7
/// bases.
fn hairpin_three_windows(hairpin: &[u8]) -> Vec<Vec<u8>> {
    (0..600u64)
        .map(|i| {
            let mut window = random_bases(9600 + i, 150);
            window.extend_from_slice(&hairpin[..hairpin.len() - (i % 8) as usize]);
            with_errors(&window, 9700 + i, 20)
        })
        .collect()
}

/// A hairpin adapter whose 5' form lacks its first bases leaves them at
/// every 3' end, where they face the insert: the 3' candidate that holds
/// them is that end's own layer. A 3' candidate that the 5' form trims
/// through is not.
#[test]
fn other_end_keeps_a_form_the_accepted_sequence_does_not_trim() {
    let hairpin = random_bases(9501, 45);
    let windows = hairpin_three_windows(&hairpin);
    let windows: Vec<&[u8]> = windows.iter().map(Vec::as_slice).collect();
    let base = trimming_with(Vec::new());
    let accepted = hairpin[10..].to_vec();
    let own = hairpin[..38].to_vec();
    let candidates = vec![(own.clone(), 0.9, 1000, End::Three)];
    let found = untrimmed_other_end(&accepted, End::Five, &candidates, &windows, &base);
    assert_eq!(found, Some((own, 0.9, End::Three)));

    let covered = hairpin[12..38].to_vec();
    let candidates = vec![(covered, 0.9, 1000, End::Three)];
    assert!(untrimmed_other_end(&accepted, End::Five, &candidates, &windows, &base).is_none());
}

/// Returns `seq` with the variable bases of lineage `lineage` changed: the
/// base at each of `sites` is replaced when the lineage carries the bit that
/// the site follows, so the sites mark nested groups of templates.
fn with_lineage(seq: &[u8], sites: &[usize], lineage: u64) -> Vec<u8> {
    let mut out = seq.to_vec();
    for (bit, &site) in sites.iter().enumerate() {
        if (lineage >> (bit % 4)) & 1 == 1 {
            out[site] = b"CGTA"[encode_kmer(&out[site..=site]).unwrap() as usize];
        }
    }
    out
}

/// The 16 templates of an amplicon: a conserved start and end, each with
/// variable bases that follow the template's lineage, around an interior of
/// the template's own.
fn community_templates() -> Vec<Vec<u8>> {
    let start = random_bases(61_001, 30);
    let end = random_bases(61_002, 30);
    (0..16u64)
        .map(|lineage| {
            let mut template = with_lineage(&start, &[0, 3, 11, 19, 26], lineage);
            template.extend(random_bases(61_100 + lineage, 1200));
            template.extend(with_lineage(&end, &[4, 10, 18, 27, 29], lineage));
            template
        })
        .collect()
}

/// Reads with 2% errors of both strands of an amplicon library of the
/// `community_templates`: a forward primer whose ninth base is C or T, the
/// template, and the reverse complement of a reverse primer whose eleventh
/// base is A or G, eroded by up to three bases at the 5' end. The primers are
/// returned with their ambiguity codes.
fn community_amplicon_reads() -> (Vec<Vec<u8>>, Vec<u8>, Vec<u8>) {
    let mut forward = random_bases(61_011, 20);
    forward[8] = b'Y';
    let mut reverse = random_bases(61_012, 22);
    reverse[10] = b'R';
    let templates = community_templates();
    let mut state = 61_500u64;
    let reads = (0..2400u64)
        .map(|i| {
            let mut molecule = forward.clone();
            molecule[8] = b"CT"[(draw(&mut state) % 2) as usize];
            molecule.extend_from_slice(&templates[(i % 16) as usize]);
            let mut back = reverse.clone();
            back[10] = b"AG"[(draw(&mut state) % 2) as usize];
            molecule.extend(rc(&back));
            let read = if (i / 16) % 2 == 1 {
                rc(&molecule)
            } else {
                molecule
            };
            with_errors(&read[(draw(&mut state) % 4) as usize..], 62_000 + i, 20)
        })
        .collect();
    (reads, forward, reverse)
}

/// Returns whether each base of `seq` is one of the bases of the IUPAC code
/// at its position in `pattern`.
fn iupac_compatible(seq: &[u8], pattern: &[u8]) -> bool {
    let bases = |c| crate::adapter::search::iupac_bases(c).unwrap_or(&[]);
    seq.len() == pattern.len()
        && seq
            .iter()
            .zip(pattern)
            .all(|(&s, &p)| bases(s).iter().all(|b| bases(p).contains(b)))
}

/// Returns whether `seq`, on either strand, is the inner part of `primer`:
/// its bases up to the last one, where the insert begins.
fn ends_at_primer(seq: &[u8], primer: &[u8]) -> bool {
    [seq.to_vec(), rc(seq)]
        .iter()
        .any(|s| s.len() <= primer.len() && iupac_compatible(s, &primer[primer.len() - s.len()..]))
}

/// Discovery in an amplicon library of related templates ends each primer
/// where the templates begin, although the templates share their first and
/// last bases, and learns no template sequence: the variable bases of the
/// conserved stretches follow the template, while the degenerate primer bases
/// do not.
#[test]
fn amplicon_primers_end_where_the_templates_begin() {
    let (reads, forward, reverse) = community_amplicon_reads();
    let found = infer_owned(&reads);
    for d in &found {
        assert!(
            ends_at_primer(&d.adapter.seq, &forward) || ends_at_primer(&d.adapter.seq, &reverse),
            "{} is not a primer: {found:?}",
            String::from_utf8_lossy(&d.adapter.seq)
        );
    }
    for primer in [&forward, &reverse] {
        assert!(
            found.iter().any(|d| d.adapter.seq.len() >= MIN_PATTERN_LEN
                && ends_at_primer(&d.adapter.seq, primer)),
            "{} not found: {found:?}",
            String::from_utf8_lossy(primer)
        );
    }
    let cfg = trimming_with(found);
    for (lineage, template) in community_templates().iter().enumerate() {
        let mut molecule = forward.clone();
        molecule[8] = b"CT"[lineage % 2];
        molecule.extend_from_slice(template);
        let mut back = reverse.clone();
        back[10] = b'A';
        molecule.extend(rc(&back));
        assert_eq!(
            crate::adapter::adapter_segments(&molecule, &cfg),
            vec![(forward.len(), forward.len() + template.len())],
            "template {lineage}"
        );
    }
}

/// With the primers of an amplicon library known, discovery adds nothing
/// behind them: the templates begin at the boundary they leave.
#[test]
fn known_amplicon_primers_leave_nothing_to_discover() {
    let (reads, forward, reverse) = community_amplicon_reads();
    let known = [forward, reverse]
        .into_iter()
        .enumerate()
        .map(|(i, seq)| Adapter {
            name: format!("primer_{i}"),
            seq,
            role: Role::Primer,
        })
        .collect();
    let found = infer_with_known(&reads, known);
    assert!(found.is_empty(), "{found:?}");
}

/// A column whose bases follow the template lies behind the primer of an
/// amplicon, and the degenerate base of the primer does not follow it. The
/// bases of a primer cut short are not the template.
#[test]
fn template_begins_behind_the_primer_not_at_its_degenerate_base() {
    let (reads, forward, _) = community_amplicon_reads();
    let windows: Vec<&[u8]> = reads.iter().map(|r| &r[..200.min(r.len())]).collect();
    let mut primer = forward;
    primer[8] = b'C';
    assert_eq!(
        template_start(&primer, &windows, End::Five, 0.2).0,
        Some(TemplateStart::Behind)
    );
    assert_eq!(
        template_start(&primer[..14], &windows, End::Five, 0.2).0,
        None
    );
    let mut into_template = primer.clone();
    into_template.extend_from_slice(&community_templates()[0][..12]);
    assert_eq!(
        template_start(&into_template, &windows, End::Five, 0.2).0,
        Some(TemplateStart::Inside(primer.len()))
    );
}

/// A candidate that reads on past the inner end of a sequence ending at the
/// insert boundary ends there, from a whole copy of that end or from an
/// eroded one at its outer end.
#[test]
fn candidates_end_at_a_known_insert_boundary() {
    let primer = b"AGAGTTTGATYMTGGCTCAG";
    let mut through = b"TTTGATCATGGCTCAG".to_vec();
    through.extend_from_slice(b"GACGAACG");
    assert_eq!(past_boundary(&through, primer, End::Five), Some(16));
    let eroded = b"TGGCTCAGGACGAACGCTGG";
    assert_eq!(past_boundary(eroded, primer, End::Five), Some(8));
    let rear = rc(primer);
    let mut three = b"CGTTCGTC".to_vec();
    three.extend_from_slice(&rear[..9]);
    assert_eq!(past_boundary(&three, &rear, End::Three), Some(9));
    assert_eq!(past_boundary(b"TTTGATCATGGCTCAG", primer, End::Five), None);
}

/// Windows with 2% errors that begin at a boundary behind which each strand
/// of the `community_templates` is read from its start: the forward primer
/// then the template, or the reverse primer then the template's reverse
/// complement, or the same without the primers when `primed` is false.
fn boundary_windows(primed: bool) -> Vec<Vec<u8>> {
    let templates = community_templates();
    let (forward, reverse) = (random_bases(61_011, 20), random_bases(61_012, 22));
    (0..1600u64)
        .map(|i| {
            let template = &templates[(i % 16) as usize];
            let (primer, insert) = if (i / 16) % 2 == 0 {
                (&forward, template[..180].to_vec())
            } else {
                (&reverse, rc(template)[..180].to_vec())
            };
            let mut window = if primed { primer.clone() } else { Vec::new() };
            window.extend_from_slice(&insert);
            with_errors(&window, 63_000 + i, 20)
        })
        .collect()
}

/// Behind a boundary followed by the primers of the two strands, the first
/// columns hold alternative primers, not the template. Where the boundary is
/// the start of the templates, read from either end of the gene, the
/// template begins there.
#[test]
fn template_begins_at_a_boundary_only_behind_the_primers() {
    let primed = boundary_windows(true);
    let primed: Vec<&[u8]> = primed.iter().map(Vec::as_slice).collect();
    assert!(!template_at_boundary(&primed, End::Five));
    let inserts = boundary_windows(false);
    let inserts: Vec<&[u8]> = inserts.iter().map(Vec::as_slice).collect();
    assert!(template_at_boundary(&inserts, End::Five));
}

/// The rise rule compares shares of windows: a k-mer after a candidate
/// rises past it when its share of the assembly windows is `RUN_JUMP` times
/// the candidate's share of the validation windows, however many of the
/// assembly windows the validation sample holds.
#[test]
fn jump_compares_shares_of_windows() {
    // A candidate in every read, followed in 40% of the reads.
    assert!(!jumps_past(4000, 4000, 16_000, 40_000));
    assert!(!jumps_past(400, 400, 160, 400));
    // A barcode in 4% of the reads joining a shared layer.
    assert!(jumps_past(160, 4000, 40_000, 40_000));
    assert!(jumps_past(16, 400, 400, 400));
    // At one scale, the bound is inclusive.
    assert!(jumps_past(100, 1000, 400, 1000));
    assert!(!jumps_past(101, 1000, 400, 1000));
}

/// An eroded copy of a pattern that shares its length with another advances
/// the boundary, as one of a unique length does: here 6 to 10 bases of a
/// 22-base pattern are lost at the physical read end, more than its edit
/// budget, so only an overhanging hit finds it. A panel member does not.
#[test]
fn eroded_patterns_of_a_shared_length_advance_the_boundary() {
    let pattern = random_bases(77_001, 22);
    let same_length = random_bases(77_002, 22);
    let reads: Vec<Vec<u8>> = (0..40u64)
        .map(|i| {
            let mut read = pattern[6 + (i % 5) as usize..].to_vec();
            read.extend(random_bases(77_100 + i, 400));
            read
        })
        .collect();
    let sample: Vec<&[u8]> = reads.iter().map(Vec::as_slice).collect();
    let patterns = vec![pattern, same_length];
    let active = vec![true; sample.len()];
    for (panel, advanced) in [([false, false], true), ([true, true], false)] {
        let mut bounds = Boundaries::new(&sample);
        let moved = advance_boundaries(
            &sample,
            &mut bounds,
            &patterns,
            &panel,
            0.2,
            &active,
            false,
            true,
        );
        assert_eq!(
            moved.iter().filter(|&&m| m).count(),
            if advanced { 40 } else { 0 }
        );
        if advanced {
            for (i, &five) in bounds.five.iter().enumerate() {
                assert_eq!(five, 16 - i % 5, "read {i}");
            }
        }
    }
}

/// A heavier reconstruction of a family from the other read end represents
/// the family with that end, so the end follows the orientation of the
/// sequence kept.
#[test]
fn a_family_takes_the_end_of_its_heaviest_reconstruction() {
    let adapter = random_bases(78_001, 36);
    let rear = crate::adapter::reverse_complement(&adapter[10..]);
    let candidates = vec![
        (adapter.clone(), 0.5, 900, true, 1000, End::Five),
        (rear.clone(), 0.6, 950, false, 2000, End::Three),
    ];
    let merged = merge_families(candidates, &[], 0.2);
    assert_eq!(merged, vec![(rear, 0.6, 2000, true, End::Three)]);
    let candidates = vec![
        (adapter.clone(), 0.5, 900, true, 3000, End::Five),
        (
            crate::adapter::reverse_complement(&adapter[10..]),
            0.6,
            950,
            false,
            2000,
            End::Three,
        ),
    ];
    let merged = merge_families(candidates, &[], 0.2);
    assert_eq!(merged, vec![(adapter, 0.5, 3000, true, End::Five)]);
}

/// The kit 14 ligation adapter's top strand holds both `LSK114_front` and
/// the reverse complement of the shorter `LSK109_rear` without an edit; it
/// is named by the entry that matches more of its bases.
#[test]
fn a_discovery_is_named_by_the_longest_exact_entry() {
    let refs = crate::adapter::preset::preset(crate::adapter::preset::Kit::ALL);
    let top = b"TTTTTTTTCCTGTACTTCGTTCAGTTACGTATTGCT";
    let named = name_against(top, &refs, 0.2);
    assert_eq!(named[0], ("LSK114_front".to_string(), 100.0), "{named:?}");
    assert!(
        named.iter().any(|(name, _)| name == "LSK109_rear"),
        "{named:?}"
    );
}

/// Amplicons of six templates with one marker-gene primer at both ends,
/// behind a rapid adapter that only the 5' end carries: the primer lies
/// deeper at the 5' end than its mirror at the 3' end, by the adapter's
/// length. The insert begins at the primer's inner end, so the primer is
/// kept rather than cut as insert.
#[test]
fn a_primer_behind_a_one_sided_adapter_is_kept() {
    let adapter = random_bases(79_001, 44);
    let primer = b"AGAGTTTGATCATGGCTCAG".to_vec();
    let templates: Vec<Vec<u8>> = (0..6).map(|t| random_bases(79_100 + t, 600)).collect();
    let reads: Vec<Vec<u8>> = (0..1200u64)
        .map(|i| {
            let template = &templates[(i % 6) as usize];
            let body = if i % 2 == 0 {
                template.clone()
            } else {
                rc(template)
            };
            let read = [&adapter[..], &primer, &body, &rc(&primer)].concat();
            with_errors(&read, 79_200 + i, 20)
        })
        .collect();
    let found = infer_owned(&reads);
    assert!(
        found
            .iter()
            .any(|d| longest_common_substring(&primer, &d.adapter.seq) >= 18
                || longest_common_substring(&rc(&primer), &d.adapter.seq) >= 18),
        "the primer is not recovered: {found:?}"
    );
}

/// Returns whether `seq`, on either strand, holds every base of `primer` as
/// one of the bases of the IUPAC code at its position.
fn holds_whole(seq: &[u8], primer: &[u8]) -> bool {
    [seq.to_vec(), rc(seq)].iter().any(|s| {
        s.windows(primer.len())
            .any(|window| iupac_compatible(primer, window))
    })
}

/// Ligated 16S amplicons of six templates, read from either strand: the Y
/// adapter's top strand, a forward or a reverse primer, the template, the
/// other primer and, in seven reads of ten, part of the rear adapter. Reads
/// without the rear adapter end at the primer, so unprimed read starts would
/// place the insert boundary behind the rear adapter; the template that
/// begins behind each primer places it there instead, and each primer is
/// kept whole.
#[test]
fn ligated_amplicon_primers_are_kept_whole() {
    let top = b"TTTTTTTTCCTGTACTTCGTTCAGTTACGTATTGCT";
    let rear = b"AGCAATACGTAACTGAACGAAGTACAGG";
    let forward = b"AGAGTTTGATCATGGCTCAG".to_vec();
    let reverse = b"CGGTTACCTTGTTACGACTT".to_vec();
    let templates: Vec<Vec<u8>> = (0..6).map(|t| random_bases(80_100 + t, 600)).collect();
    let reads: Vec<Vec<u8>> = (0..1500u64)
        .map(|i| {
            let template = &templates[(i % 6) as usize];
            let (outer, body, inner) = if (i / 6) % 2 == 0 {
                (&forward, template.clone(), rc(&reverse))
            } else {
                (&reverse, rc(template), rc(&forward))
            };
            let kept = if i % 10 < 7 {
                8 + (i as usize * 7) % 21
            } else {
                0
            };
            let read = [&top[..], outer, &body, &inner, &rear[..kept]].concat();
            with_errors(&read, 80_200 + i, 20)
        })
        .collect();
    let found = infer_owned(&reads);
    for primer in [&forward, &reverse] {
        assert!(
            found.iter().any(|d| holds_whole(&d.adapter.seq, primer)),
            "{:?} is not recovered whole: {:?}",
            String::from_utf8_lossy(primer),
            found
                .iter()
                .map(|d| String::from_utf8_lossy(&d.adapter.seq).into_owned())
                .collect::<Vec<_>>()
        );
    }
}

/// Reads with 2% errors that carry a flank at both ends of a random insert,
/// behind a known short layer at both ends and a known adapter, longer than
/// the depth tolerance, that only the 5' end carries. The flank lies deeper
/// at the 5' end than its mirror at the 3' end by the adapter's length, and
/// at the same depth behind the known layers of each end, so it is kept.
#[test]
fn a_flank_behind_a_one_sided_adapter_is_kept() {
    let adapter = random_bases(81_001, 40);
    let tag = random_bases(81_002, 15);
    let flank = random_bases(81_003, 21);
    let reads: Vec<Vec<u8>> = (0..1500u64)
        .map(|i| {
            let read = [
                &adapter[(i % 4) as usize..],
                &tag,
                &flank,
                &random_bases(810_000 + i, 600),
                &rc(&flank),
                &rc(&tag),
            ]
            .concat();
            with_errors(&read, 820_000 + i, 20)
        })
        .collect();
    let known = vec![
        Adapter {
            name: "adapter".into(),
            seq: adapter,
            role: Role::Adapter,
        },
        Adapter {
            name: "tag".into(),
            seq: tag,
            role: Role::Primer,
        },
    ];
    let found = infer_with_known(&reads, known);
    assert!(
        found.iter().any(|d| {
            longest_common_substring(&flank, &d.adapter.seq) >= 19
                || longest_common_substring(&rc(&flank), &d.adapter.seq) >= 19
        }),
        "the flank is not recovered: {found:?}"
    );
}

/// The bases of a strand-switched cDNA molecule read from either strand:
/// the strand-switching primer, `transcript` and a poly(A) tail of `tail`
/// bases, then the reverse complement of the oligo(dT) primer; the other
/// strand reads the oligo(dT) primer, poly(T) and the reverse complement of
/// the rest. Returns the outer primer, the insert with its tail, and the
/// reverse complement of the inner primer.
fn strand_switched(
    forward: bool,
    transcript: &[u8],
    tail: usize,
    ssp: &[u8],
    vnp: &[u8],
) -> (Vec<u8>, Vec<u8>, Vec<u8>) {
    if forward {
        let mut body = transcript.to_vec();
        body.extend(std::iter::repeat_n(b'A', tail));
        (ssp.to_vec(), body, rc(vnp))
    } else {
        let mut body = vec![b'T'; tail];
        body.extend(rc(transcript));
        (vnp.to_vec(), body, rc(ssp))
    }
}

/// Discovery keeps both strand primers of a cDNA library whose reads often
/// lack the rear adapter. Reads with 2% errors carry the Y adapter's top
/// strand, eroded by up to 14 bases in a third of them, then either strand
/// of the molecule, and in half of them the first 8 to 28 bases of the rear
/// adapter. The reads without it end at either primer, behind the one rear
/// adapter, so those read starts mark no insert boundary behind it, and
/// trimming with the discovered set keeps the insert with its poly(A) or
/// poly(T) tail.
#[test]
fn strand_primers_are_kept_when_reads_lack_the_rear_adapter() {
    let top = b"TTTTTTTTCCTGTACTTCGTTCAGTTACGTATTGCT";
    let rear = b"AGCAATACGTAACTGAACGAAGTACAGG";
    let ssp = b"TTTCTGTTGGTGCTGATATTGCTGGG";
    let vnp = b"ACTTGCCTGTCGCTCTATCTTC";
    let reads: Vec<Vec<u8>> = (0..2000u64)
        .map(|i| {
            let mut state = 81_000 + i;
            let tail = 10 + (draw(&mut state) % 21) as usize;
            let transcript = random_bases(82_000 + i, 500);
            let (outer, body, inner) = strand_switched(i % 2 == 0, &transcript, tail, ssp, vnp);
            let kept = if draw(&mut state).is_multiple_of(2) {
                8 + (draw(&mut state) % 21) as usize
            } else {
                0
            };
            let eroded = if draw(&mut state).is_multiple_of(3) {
                1 + (draw(&mut state) % 14) as usize
            } else {
                0
            };
            let read = [&top[eroded..], &outer, &body, &inner, &rear[..kept]].concat();
            with_errors(&read, 83_000 + i, 20)
        })
        .collect();
    let found = infer_owned(&reads);
    for primer in [&ssp[..], &vnp[..]] {
        assert!(
            found.iter().any(|d| {
                longest_common_substring(primer, &d.adapter.seq) == primer.len()
                    || longest_common_substring(&rc(primer), &d.adapter.seq) == primer.len()
            }),
            "{:?} is not recovered whole: {found:?}",
            String::from_utf8_lossy(primer)
        );
    }
    let cfg = trimming_with(found);
    for i in 0..8u64 {
        let transcript = random_bases(84_000 + i, 500);
        let (outer, body, inner) = strand_switched(i % 2 == 0, &transcript, 20, ssp, vnp);
        let kept = if i % 4 < 2 { 0 } else { 20 };
        let read = [&top[..], &outer, &body, &inner, &rear[..kept]].concat();
        let start = top.len() + outer.len();
        assert_eq!(
            crate::adapter::adapter_segments(&read, &cfg),
            vec![(start, start + body.len())],
            "read {i}: {:?}",
            cfg.adapters
        );
    }
}

/// Reads, the forward and the reverse primer, and the templates of an
/// amplicon library.
type AmpliconReads = (Vec<Vec<u8>>, Vec<u8>, Vec<u8>, Vec<Vec<u8>>);

/// Reads with 2.5% errors of amplicons of six templates of 300 to 600 bases
/// whose two primers are outside the catalog, read from either strand:
/// `front`, the forward or the reverse primer, the template, the other
/// primer reverse complemented and, with `rear`, part of `rear` in seven
/// reads of ten.
fn custom_primer_reads(front: &[u8], rear: Option<&[u8]>) -> AmpliconReads {
    let forward = random_bases(81_001, 20);
    let reverse = random_bases(81_002, 20);
    let mut state = 81_010u64;
    let templates: Vec<Vec<u8>> = (0..6)
        .map(|t| random_bases(81_100 + t, 300 + (draw(&mut state) % 301) as usize))
        .collect();
    let reads = (0..900u64)
        .map(|i| {
            let template = &templates[(i % 6) as usize];
            let (outer, body, inner) = if (i / 6) % 2 == 0 {
                (&forward, template.clone(), rc(&reverse))
            } else {
                (&reverse, rc(template), rc(&forward))
            };
            let kept = match rear {
                Some(rear) if i % 10 < 7 => &rear[..8 + (i as usize * 7) % (rear.len() - 7)],
                _ => &[][..],
            };
            let read = [front, outer, &body, &inner, kept].concat();
            with_errors(&read, 81_200 + i, 25)
        })
        .collect();
    (reads, forward, reverse, templates)
}

/// Amplicons of two primers outside the catalog, behind a rapid adapter
/// that only the 5' end carries or behind a Y adapter: each primer is kept
/// whole, and no sequence from the starts of the templates is learned.
#[test]
fn custom_primers_behind_an_adapter_are_kept_whole() {
    let rapid = random_bases(81_301, 44);
    let top = b"TTTTTTTTCCTGTACTTCGTTCAGTTACGTATTGCT".to_vec();
    let rear = b"AGCAATACGTAACTGAACGAAGTACAGG".to_vec();
    for (front, rear) in [(rapid, None), (top, Some(rear))] {
        let (reads, forward, reverse, templates) = custom_primer_reads(&front, rear.as_deref());
        let found: Vec<Vec<u8>> = infer_owned(&reads)
            .into_iter()
            .map(|d| d.adapter.seq)
            .collect();
        let shown: Vec<String> = found
            .iter()
            .map(|s| String::from_utf8_lossy(s).into_owned())
            .collect();
        for primer in [&forward, &reverse] {
            assert!(
                found.iter().any(|s| holds_whole(s, primer)),
                "{:?} is not recovered whole: {shown:?}",
                String::from_utf8_lossy(primer)
            );
        }
        for start in templates
            .iter()
            .flat_map(|t| [t[..100].to_vec(), rc(t)[..100].to_vec()])
        {
            for word in start.windows(KMER_K) {
                assert!(
                    !found
                        .iter()
                        .any(|s| contains(s, word) || contains(&rc(s), word)),
                    "template sequence {:?} is learned: {shown:?}",
                    String::from_utf8_lossy(word)
                );
            }
        }
    }
}

/// Reads of a cDNA library read without a rear adapter: the Y adapter's top
/// strand, then either strand of a strand-switched molecule
/// (`strand_switched`) between the strand-switching primer `ssp` and the
/// oligo(dT) primer `vnp`, with a poly(A) tail of 20 to 40 bases. The
/// adapter and the primers carry 5.6% errors, a third of them indels, and a
/// quarter of the reads lose 1 to 6 bases at the 3' end; the insert carries
/// no errors.
fn poly_a_cdna_reads(ssp: &[u8], vnp: &[u8]) -> Vec<Vec<u8>> {
    let top = b"TTTTTTTTCCTGTACTTCGTTCAGTTACGTATTGCT";
    (0..2000u64)
        .map(|i| {
            let mut state = 85_000 + i;
            let tail = 20 + (draw(&mut state) % 21) as usize;
            let transcript = random_bases(86_000 + i, 500);
            let (outer, body, inner) = strand_switched(i % 2 == 0, &transcript, tail, ssp, vnp);
            let front = with_errors(&[&top[..], &outer].concat(), 87_000 + i, 56);
            let mut back = with_errors(&inner, 89_000 + i, 56);
            if draw(&mut state).is_multiple_of(4) {
                back.truncate(back.len() - 1 - (draw(&mut state) % 6) as usize);
            }
            [front, body, back].concat()
        })
        .collect()
}

/// The k-mers over the junction of the poly(A) tail and the oligo(dT)
/// primer at the 3' end hold fewer primer bases, and so fewer of its
/// errors, than the primer's own k-mers, and set the support floor of the
/// primer's path above most of them: the path ends inside the primer, and
/// the rest of the primer is assembled from the k-mers left as an outer
/// piece that opens the primer's strand-specific layer. The outer piece
/// runs into the inner one and joins it, so the primer is discovered whole
/// and trimming with the discovered set keeps no primer base, and the
/// insert with its tail but for the tail base or two that the inner end of
/// the primer may take.
#[test]
fn a_strand_primer_split_at_its_poly_a_tail_is_joined_whole() {
    let top = b"TTTTTTTTCCTGTACTTCGTTCAGTTACGTATTGCT";
    let ssp = b"TTTCTGTTGGTGCTGATATTGCTTT";
    let vnp = b"ACTTGCCTGTCGCTCTATCTTCAGAGGAGAGTCCGCCGCCCGCAAG";
    let found = infer_owned(&poly_a_cdna_reads(ssp, vnp));
    let shown: Vec<String> = found
        .iter()
        .map(|d| String::from_utf8_lossy(&d.adapter.seq).into_owned())
        .collect();
    assert!(
        found.iter().any(|d| holds_whole(&d.adapter.seq, vnp)),
        "the oligo(dT) primer is not recovered whole: {shown:?}"
    );
    let cfg = trimming_with(found);
    for i in 0..8u64 {
        let transcript = random_bases(88_000 + i, 500);
        let (outer, body, inner) = strand_switched(i % 2 == 0, &transcript, 30, ssp, vnp);
        let read = [&top[..], &outer, &body, &inner].concat();
        let start = top.len() + outer.len();
        let stop = start + body.len();
        let segments = crate::adapter::adapter_segments(&read, &cfg);
        assert!(
            matches!(segments[..], [(first, last)]
                if (start..=start + 2).contains(&first) && (stop - 2..=stop).contains(&last)),
            "read {i}: {segments:?} for {:?}: {shown:?}",
            (start, stop)
        );
    }
}

/// Reads, the adapter, the primer and the templates of an amplicon library
/// with one primer at both ends.
type OnePrimerReads = (Vec<Vec<u8>>, Vec<u8>, Vec<u8>, Vec<Vec<u8>>);

/// Reads with 2.5% errors of amplicons of two templates of 600 bases with
/// one primer outside the catalog at both ends, read from either strand: a
/// rapid adapter that only the 5' end carries, eroded by up to three bases,
/// the primer, the template, and the primer reverse complemented. Both
/// strands of a template open with the same base, so each base behind the
/// primer opens the reads of one template.
fn one_primer_reads() -> OnePrimerReads {
    let adapter = random_bases(86_001, 44);
    let primer = random_bases(86_002, 20);
    let templates: Vec<Vec<u8>> = [(b'A', b'T'), (b'C', b'G')]
        .into_iter()
        .zip(0..)
        .map(|((first, last), t)| {
            let mut template = vec![first];
            template.extend(random_bases(86_100 + t, 598));
            template.push(last);
            template
        })
        .collect();
    let reads = (0..1000u64)
        .map(|i| {
            let template = &templates[(i % 2) as usize];
            let body = if (i / 2) % 2 == 0 {
                template.clone()
            } else {
                rc(template)
            };
            let read = [&adapter[(i % 4) as usize..], &primer, &body, &rc(&primer)].concat();
            with_errors(&read, 86_200 + i, 25)
        })
        .collect();
    (reads, adapter, primer, templates)
}

/// Amplicons of two templates with one primer outside the catalog at both
/// ends, behind a rapid adapter that only the 5' end carries. The two strands
/// of each template open continuations behind the primer that pair at
/// opposite read ends as the primers of two strands do, but each pair holds
/// the reads of one template only, and the starts of the two templates are
/// each found in reads that hold neither: the insert begins behind the
/// primer. The primer is kept whole, no sequence of the templates is
/// learned, and trimming leaves the template.
#[test]
fn one_primer_at_both_ends_of_two_templates_is_kept_whole() {
    let (reads, adapter, primer, templates) = one_primer_reads();
    let found = infer_owned(&reads);
    let shown: Vec<String> = found
        .iter()
        .map(|d| String::from_utf8_lossy(&d.adapter.seq).into_owned())
        .collect();
    assert!(
        found.iter().any(|d| holds_whole(&d.adapter.seq, &primer)),
        "the primer is not recovered whole: {shown:?}"
    );
    for start in templates
        .iter()
        .flat_map(|t| [t[..100].to_vec(), rc(t)[..100].to_vec()])
    {
        for word in start.windows(KMER_K) {
            assert!(
                !found
                    .iter()
                    .any(|d| contains(&d.adapter.seq, word) || contains(&rc(&d.adapter.seq), word)),
                "template sequence {:?} is learned: {shown:?}",
                String::from_utf8_lossy(word)
            );
        }
    }
    let cfg = trimming_with(found);
    for template in &templates {
        for body in [template.clone(), rc(template)] {
            let read = [&adapter[..], &primer, &body, &rc(&primer)].concat();
            let start = adapter.len() + primer.len();
            assert_eq!(
                crate::adapter::adapter_segments(&read, &cfg),
                vec![(start, start + body.len())],
                "{shown:?}"
            );
        }
    }
}

/// Behind one primer at both ends of two templates, the path divides four
/// ways, one base opening each strand of each template. The other strand of
/// the path's own template pairs with it at opposite read ends, as the
/// primer of the other strand would, but holds only that template's reads;
/// the start of the other template is found in reads that hold neither, and
/// the path divides into templates.
#[test]
fn the_strands_of_several_templates_divide_into_templates() {
    let shared = random_bases(86_301, 30);
    let x = [b"A".as_slice(), &random_bases(86_312, 180), b"G"].concat();
    let y = [b"G".as_slice(), &random_bases(86_323, 180), b"A"].concat();
    let reads: Vec<Vec<u8>> = (0..400)
        .map(|i| {
            let template = if i % 2 == 0 { &x } else { &y };
            let body = if (i / 2) % 2 == 0 {
                template.clone()
            } else {
                rc(template)
            };
            [&shared[..], &body, &rc(&shared)].concat()
        })
        .collect();
    let windows: Vec<&[u8]> = reads.iter().map(|r| &r[..100]).collect();
    let partners: Vec<&[u8]> = reads.iter().map(|r| &r[r.len() - 100..]).collect();
    let cons = [&shared[..], &x[..40]].concat();
    let counts = kmer_counts(&windows, KMER_K);
    let divisions = division_point(&cons, &counts, 0, cons.len(), End::Five);
    let kinds: Vec<Option<Division>> = divisions
        .iter()
        .map(|(edge, words)| {
            assert_eq!(*edge, shared.len());
            division_kind(
                &shared[shared.len() - KMER_K..],
                words,
                &windows,
                &partners,
                0.2,
            )
        })
        .collect();
    assert_eq!(
        kinds,
        vec![None, Some(Division::Templates), Some(Division::Templates)]
    );
}

/// Two native barcodes behind one adapter, each read at both ends of its own
/// molecules: the mirror of each barcode recurs at the other end of the
/// reads that open with it, and the path divides into barcodes at the end of
/// the adapter.
#[test]
fn barcodes_at_both_ends_divide_into_barcodes() {
    let adapter = random_bases(91_001, 32);
    let barcodes = [random_bases(91_012, 24), random_bases(91_023, 24)];
    let reads: Vec<Vec<u8>> = (0..400u64)
        .map(|i| {
            let barcode = &barcodes[usize::from(i % 5 < 3)];
            let insert = random_bases(92_000 + i, 300);
            [&adapter[..], barcode, &insert, &rc(barcode), &rc(&adapter)].concat()
        })
        .collect();
    let windows: Vec<&[u8]> = reads.iter().map(|r| &r[..100]).collect();
    let partners: Vec<&[u8]> = reads.iter().map(|r| &r[r.len() - 100..]).collect();
    let cons = [&adapter[..], &barcodes[1][..]].concat();
    let counts = kmer_counts(&windows, KMER_K);
    let divisions = division_point(&cons, &counts, 0, cons.len(), End::Five);
    let kinds: Vec<Option<Division>> = divisions
        .iter()
        .filter(|(edge, _)| *edge == adapter.len())
        .map(|(_, words)| {
            division_kind(
                &adapter[adapter.len() - KMER_K..],
                words,
                &windows,
                &partners,
                0.2,
            )
        })
        .collect();
    assert!(kinds.contains(&Some(Division::Barcodes)), "{kinds:?}");
}
