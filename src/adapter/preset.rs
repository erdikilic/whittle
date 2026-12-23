//! The built-in adapter presets: one per sequencing kit family, built from the
//! catalog.

use std::fmt;

use super::catalog::{CATALOG, Entry, MARKER_PRIMERS};
use super::{Adapter, Role};

/// A sequencing kit family the catalog knows. Each variant selects the catalog
/// entries a library made with that kit can contain.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Kit {
    /// Ligation sequencing kit V14 (SQK-LSK114), including its cDNA and 10X
    /// primer variants.
    Lsk114,
    /// Rapid sequencing kit V14 (SQK-RAD114) and the ultra-long kit (SQK-ULK114).
    Rad114,
    /// Rapid barcoding kit V14 (SQK-RBK114.24 or SQK-RBK114.96): BC01 to BC96
    /// with RBK26, RBK39, RBK40, RBK48, RBK54 and RBK60 for those numbers.
    Rbk114,
    /// Native barcoding kit V14 (SQK-NBD114, 24 or 96 barcodes).
    Nbd114,
    /// cDNA-PCR sequencing and barcoding kits V14 (SQK-PCS114, SQK-PCB114).
    Pcb114,
    /// Rapid PCR barcoding kit V14 (SQK-RPB114.24): BC01 to BC24 with RLB12A
    /// as barcode 12.
    Rpb114,
    /// Microbial amplicon barcoding kit V14 (SQK-MAB114): 16S and ITS primers
    /// and its own 24 barcodes.
    Mab114,
    /// Direct RNA sequencing kit (SQK-RNA004).
    Rna004,
    /// PacBio SMRTbell libraries.
    PacBio,
}

impl Kit {
    /// Every kit, in display order.
    pub const ALL: &[Kit] = &[
        Kit::Lsk114,
        Kit::Rad114,
        Kit::Rbk114,
        Kit::Nbd114,
        Kit::Pcb114,
        Kit::Rpb114,
        Kit::Mab114,
        Kit::Rna004,
        Kit::PacBio,
    ];
    /// The Oxford Nanopore kits: everything but PacBio.
    pub const ONT: &[Kit] = &[
        Kit::Lsk114,
        Kit::Rad114,
        Kit::Rbk114,
        Kit::Nbd114,
        Kit::Pcb114,
        Kit::Rpb114,
        Kit::Mab114,
        Kit::Rna004,
    ];

    /// Whether every library of this kit is a PCR amplicon, so that a primer
    /// inside a read marks a chimeric junction rather than part of the molecule.
    pub fn amplicon(self) -> bool {
        matches!(self, Kit::Mab114)
    }
}

/// The preset tokens `--adapter-preset` accepts, with their expansions.
pub const PRESET_TOKENS: &[(&str, &[Kit])] = &[
    ("lsk114", &[Kit::Lsk114]),
    ("rad114", &[Kit::Rad114]),
    ("ulk114", &[Kit::Rad114]),
    ("rbk114", &[Kit::Rbk114]),
    ("nbd114", &[Kit::Nbd114]),
    ("pcb114", &[Kit::Pcb114]),
    ("pcs114", &[Kit::Pcb114]),
    ("rpb114", &[Kit::Rpb114]),
    ("mab114", &[Kit::Mab114]),
    ("rna004", &[Kit::Rna004]),
    ("pacbio", &[Kit::PacBio]),
    ("ont", Kit::ONT),
    ("all", Kit::ALL),
];

/// A preset token that names no kit.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct UnknownPreset(pub String);

impl fmt::Display for UnknownPreset {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let known: Vec<&str> = PRESET_TOKENS.iter().map(|(token, _)| *token).collect();
        write!(
            f,
            "unknown adapter preset {:?}; expected one of {}",
            self.0,
            known.join(", ")
        )
    }
}

/// Parses a comma-separated preset list into the kits it names, deduplicated
/// and in catalog order. Tokens are case-insensitive; `none` and empty tokens
/// name nothing.
pub fn parse_presets(spec: &str) -> Result<Vec<Kit>, UnknownPreset> {
    let mut kits: Vec<Kit> = Vec::new();
    for token in spec.split(',') {
        let token = token.trim();
        if token.is_empty() || token.eq_ignore_ascii_case("none") {
            continue;
        }
        let expansion = PRESET_TOKENS
            .iter()
            .find(|(name, _)| name.eq_ignore_ascii_case(token))
            .map(|(_, kits)| *kits)
            .ok_or_else(|| UnknownPreset(token.to_string()))?;
        kits.extend_from_slice(expansion);
    }
    kits.sort();
    kits.dedup();
    Ok(kits)
}

/// Builds the searchable adapter set from catalog entries.
///
/// Identical sequences collapse to one entry, keeping the first name. When a
/// duplicate carries a different role the survivor keeps the more permissive
/// one, so a sequence that is an adapter in one kit and a flank in another
/// still splits.
fn build(entries: &[Entry]) -> Vec<Adapter> {
    let mut out: Vec<Adapter> = Vec::with_capacity(entries.len());
    let mut idx: std::collections::HashMap<&[u8], usize> = std::collections::HashMap::new();
    for &(name, role, _, seq) in entries {
        match idx.get(seq) {
            Some(&i) => {
                if role == Role::Adapter {
                    out[i].role = role;
                }
            },
            None => {
                idx.insert(seq, out.len());
                out.push(Adapter {
                    name: name.to_string(),
                    seq: seq.to_vec(),
                    role,
                });
            },
        }
    }
    out
}

/// Returns the catalog entries of `kits`, deduplicated and ready to search.
///
/// When every selected kit is an amplicon kit, its primers take the adapter
/// role and split reads at interior hits: an amplicon library has no molecule
/// with a primer inside it, so an interior primer is a chimeric junction. In a
/// selection that includes a genomic kit the primers keep their terminal-only
/// role, since the primer site of a marker gene is part of a genomic read.
pub fn preset(kits: &[Kit]) -> Vec<Adapter> {
    let amplicon_only = !kits.is_empty() && kits.iter().all(|kit| kit.amplicon());
    let entries: Vec<Entry> = CATALOG
        .iter()
        .filter(|(_, _, members, _)| members.iter().any(|kit| kits.contains(kit)))
        .map(|&(name, role, members, seq)| {
            let role = if amplicon_only && role == Role::Primer {
                Role::Adapter
            } else {
                role
            };
            (name, role, members, seq)
        })
        .collect();
    build(&entries)
}

/// Returns the adapter set that `spec`, a preset list as `parse_presets` reads
/// it, names; empty when it names nothing.
///
/// The 16S and ITS primers of the amplicon kit belong to the token `mab114`
/// alone: the unions `ont` and `all` hold every other sequence of that kit.
/// The primer sites lie inside an rRNA operon, so a set that is not chosen for
/// an amplicon library neither trims nor splits at them.
pub fn preset_list(spec: &str) -> Result<Vec<Adapter>, UnknownPreset> {
    let mut adapters = preset(&parse_presets(spec)?);
    let kit_named = spec
        .split(',')
        .any(|token| token.trim().eq_ignore_ascii_case("mab114"));
    if !kit_named {
        adapters.retain(|entry| !MARKER_PRIMERS.contains(&entry.seq.as_slice()));
    }
    Ok(adapters)
}

/// Returns the adapter set of the `ont` preset.
pub fn preset_ont() -> Vec<Adapter> {
    preset_list("ont").expect("ont is a preset token")
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Identical sequences collapse to the first name, and a splitting role wins
    /// over a terminal-only one.
    #[test]
    fn duplicate_sequences_collapse_and_keep_the_splitting_role() {
        let entries: &[Entry] = &[
            ("A", Role::Primer, &[Kit::Lsk114], b"ACGTACGTACGT"),
            ("B", Role::Barcode, &[Kit::Lsk114], b"TTTTGGGGCCCC"),
            ("Dup", Role::Adapter, &[Kit::Lsk114], b"ACGTACGTACGT"),
        ];
        let v = build(entries);
        assert_eq!(v.len(), 2, "Duplicate sequence collapsed");
        assert_eq!(v[0].name, "A", "First name kept");
        assert_eq!(v[0].role, Role::Adapter, "Splitting role wins");
        assert_eq!(v[1].role, Role::Barcode, "Unique entry keeps its role");
    }

    /// A zero-length pattern matches everywhere, and a byte outside the
    /// nucleotide alphabet would panic the searcher. The catalog is a
    /// compile-time literal with no parse-time validation, so this test
    /// enforces both invariants. Ambiguity codes are permitted.
    #[test]
    fn entries_are_valid_nucleotide_sequences() {
        for &(name, _, _, seq) in CATALOG {
            assert!(
                !seq.is_empty(),
                "Catalog entry {name} has an empty sequence"
            );
            for &b in seq {
                assert!(
                    crate::adapter::search::iupac_degeneracy(b).is_some(),
                    "Catalog entry {name} has a non-nucleotide byte {:?}: {}",
                    b as char,
                    String::from_utf8_lossy(seq)
                );
                assert_eq!(
                    b,
                    b.to_ascii_uppercase(),
                    "Catalog entry {name} must be uppercase"
                );
            }
        }
    }

    /// A pattern below `MIN_PATTERN_LEN` is skipped by every search loop, so a
    /// catalog entry that short would be counted as configured and never act.
    #[test]
    fn entries_meet_the_minimum_pattern_length() {
        for &(name, _, _, seq) in CATALOG {
            assert!(
                seq.len() >= crate::adapter::MIN_PATTERN_LEN,
                "{name} is {} bp, below the {} bp searchable minimum",
                seq.len(),
                crate::adapter::MIN_PATTERN_LEN
            );
        }
    }

    /// No two catalog entries share a display name, and every entry belongs to
    /// at least one kit.
    #[test]
    fn entry_names_are_unique_and_kits_are_nonempty() {
        let mut seen = std::collections::HashSet::new();
        for &(name, _, kits, _) in CATALOG {
            assert!(seen.insert(name), "Duplicate catalog name {name}");
            assert!(!kits.is_empty(), "{name} belongs to no kit");
        }
    }

    /// Every kit selects its ligation or rapid adapter, and the amplicon kit
    /// carries its degenerate primers and barcodes.
    #[test]
    fn presets_select_their_kit_sequences() {
        let lsk = preset(&[Kit::Lsk114]);
        assert!(lsk.iter().any(|a| a.name == "LSK114_front"));
        assert!(lsk.iter().all(|a| !a.name.starts_with("BC")));
        assert!(lsk.iter().all(|a| a.name != "RAD"));

        let mab = preset(&[Kit::Mab114]);
        assert!(
            mab.iter()
                .any(|a| a.name == "16S_mix_F" && a.role == Role::Adapter)
        );
        assert_eq!(mab.iter().filter(|a| a.name.starts_with("TP")).count(), 24);
        let mixed = preset(&[Kit::Mab114, Kit::Lsk114]);
        assert!(
            mixed
                .iter()
                .any(|a| a.name == "16S_mix_F" && a.role == Role::Primer)
        );

        let pb = preset(&[Kit::PacBio]);
        assert_eq!(pb.len(), 2);
        assert!(pb.iter().any(|a| a.name == "SMRTbell"));
    }

    /// The rapid PCR barcoding preset holds what SQK-RPB114.24 reads carry, as
    /// dorado's `SQK-RPB114-24` arrangement lists it: the ligation Y-adapter,
    /// whose top strand the rapid adapter shares, the `RLB_REAR` flank with
    /// the transposon end's last base, and the barcodes of `BC2_1_24`, RLB12A
    /// in place of BC12. The PCR primers and flank of the cDNA-PCR kits and
    /// the transposon end of the rapid kits stay with those kits.
    #[test]
    fn rpb114_preset_matches_the_kit() {
        let names: Vec<String> = preset(&[Kit::Rpb114]).into_iter().map(|a| a.name).collect();
        let mut expected: Vec<String> = [
            "LSK114_front",
            "LSK114_rear",
            "LSK109_front",
            "LSK109_rear",
            "RLB_rear",
        ]
        .map(String::from)
        .to_vec();
        expected.extend((1..=24).map(|n| match n {
            12 => "RLB12A".to_string(),
            _ => format!("BC{n:02}"),
        }));
        assert_eq!(names, expected);
        assert_eq!(
            super::super::catalog::sequence_of("RLB12A"),
            Some(&b"GTTGAGTTACAAAGCACCGATCAG"[..])
        );
        assert_eq!(
            super::super::catalog::sequence_of("RLB_rear"),
            Some(&b"CGTTTTTCGTGCGCCGCTTCA"[..])
        );

        let pcb = preset(&[Kit::Pcb114]);
        for name in [
            "PCR1_front",
            "PCR1_rear",
            "PCR2_front",
            "PCR2_rear",
            "PBC_rear",
            "BC12",
        ] {
            assert!(pcb.iter().any(|a| a.name == name), "{name}");
        }
        assert!(pcb.iter().all(|a| a.name != "RLB12A"));
        for kit in [Kit::Rad114, Kit::Rbk114] {
            assert!(preset(&[kit]).iter().any(|a| a.name == "RAD"), "{kit:?}");
        }
        assert!(
            preset(&[Kit::Rbk114, Kit::Nbd114])
                .iter()
                .all(|a| a.name != "RLB12A")
        );
    }

    /// The rapid barcoding preset holds the arrangement of dorado's
    /// `SQK-RBK114-96`, whose barcodes cover those of `SQK-RBK114-24`: the
    /// ligation Y-adapter, the transposon end `RAD`, the `RBK4_FRONT` flank and
    /// the barcodes of `RBK_1_96`, RBK26, RBK39, RBK40, RBK48, RBK54 and RBK60
    /// in place of the BC oligos of those numbers, which the native kit keeps.
    #[test]
    fn rbk114_preset_matches_the_kit() {
        const VARIANTS: [usize; 6] = [26, 39, 40, 48, 54, 60];
        let names: Vec<String> = preset(&[Kit::Rbk114]).into_iter().map(|a| a.name).collect();
        let mut expected: Vec<String> = [
            "LSK114_front",
            "LSK114_rear",
            "LSK109_front",
            "LSK109_rear",
            "RAD",
            "RBK4_front",
        ]
        .map(String::from)
        .to_vec();
        expected.extend((1..=96).map(|n| {
            if VARIANTS.contains(&n) {
                format!("RBK{n}")
            } else {
                format!("BC{n:02}")
            }
        }));
        assert_eq!(names, expected);
        let variants: [(&str, &[u8]); 6] = [
            ("RBK26", b"ACTATGCCTTTCCGTGAAACAGTT"),
            ("RBK39", b"TCTGCCACACACTCGTAAGTCCTT"),
            ("RBK40", b"GTCGATACTGGACCTATCCCTTGG"),
            ("RBK48", b"GAGTCCGTGACAACTTCTGAAAGC"),
            ("RBK54", b"GGGTGCCAACTACATACCAAACCT"),
            ("RBK60", b"GAACCCTACTTTGGACAGACACCT"),
        ];
        for (name, seq) in variants {
            assert_eq!(
                super::super::catalog::sequence_of(name),
                Some(seq),
                "{name}"
            );
        }

        let nbd = preset(&[Kit::Nbd114]);
        for n in VARIANTS {
            assert!(nbd.iter().any(|a| a.name == format!("BC{n}")), "BC{n}");
            assert!(nbd.iter().all(|a| a.name != format!("RBK{n}")), "RBK{n}");
        }
    }

    /// The amplicon barcoding preset holds the arrangement of dorado's
    /// `SQK-MAB114-24` and the kit's primers: the ligation Y-adapter, whose
    /// top strand the rapid adapter shares, the twelve primers, the
    /// `MAB_FRONT` and `MAB_REAR` flanks and the 24 TP barcodes. The kit
    /// attaches its rapid adapter without a transposase, so it carries no
    /// transposon end `RAD`.
    #[test]
    fn mab114_preset_matches_the_kit() {
        let names: Vec<String> = preset(&[Kit::Mab114]).into_iter().map(|a| a.name).collect();
        let mut expected: Vec<String> = [
            "LSK114_front",
            "LSK114_rear",
            "LSK109_front",
            "LSK109_rear",
            "16S_mix_F",
            "16S_mix_R",
            "16S_Bor_F",
            "16S_Bor_R",
            "16S_Chl_F",
            "16S_Chl_R",
            "16S_Ent_F",
            "ITS1",
            "ITS1_Fus",
            "ITS1_Mal",
            "ITS4",
            "ITS4_Pyt",
            "RBK4_front",
            "MAB_rear",
        ]
        .map(String::from)
        .to_vec();
        expected.extend((1..=24).map(|n| format!("TP{n:02}")));
        assert_eq!(names, expected);
    }

    /// The whole catalog holds every barcode, and the ONT union excludes PacBio.
    #[test]
    fn unions_have_the_expected_shape() {
        let all = preset(Kit::ALL);
        assert_eq!(all.iter().filter(|a| a.name.starts_with("BC")).count(), 96);
        assert_eq!(all.iter().filter(|a| a.name.starts_with("TP")).count(), 24);
        assert_eq!(CATALOG.len(), all.len(), "Catalog sequences are unique");
        let ont = preset(Kit::ONT);
        assert!(ont.iter().all(|a| a.name != "SMRTbell"));
        assert_eq!(ont.len(), all.len() - 2);
    }

    /// The unions hold every catalog entry of their kits except the twelve
    /// marker-gene primers of the amplicon kit. A list that names `mab114`
    /// holds them, in any case and position, and every other token, `pacbio`
    /// included, selects its kit unchanged and holds none.
    #[test]
    fn marker_primers_belong_to_the_mab114_token() {
        let marker = |entry: &Adapter| MARKER_PRIMERS.contains(&entry.seq.as_slice());
        for (token, kits) in [("ont", Kit::ONT), ("all", Kit::ALL)] {
            let (primers, others): (Vec<Adapter>, Vec<Adapter>) =
                preset(kits).into_iter().partition(marker);
            assert_eq!(primers.len(), 12, "{token}");
            assert_eq!(preset_list(token).unwrap(), others, "{token}");
        }
        for (list, kits) in [
            ("mab114", &[Kit::Mab114][..]),
            ("mab114,lsk114", &[Kit::Lsk114, Kit::Mab114]),
            ("ont, MAB114", Kit::ONT),
            ("mab114,all", Kit::ALL),
        ] {
            assert_eq!(preset_list(list).unwrap(), preset(kits), "{list}");
        }
        for (token, kits) in PRESET_TOKENS {
            if !["mab114", "ont", "all"].contains(token) {
                let adapters = preset_list(token).unwrap();
                assert_eq!(adapters, preset(kits), "{token}");
                assert!(!adapters.iter().any(marker), "{token}");
            }
        }
        assert!(preset_list("none").unwrap().is_empty());
        assert!(preset_list("lsk114,16s").is_err());
    }

    /// Preset lists parse case-insensitively, expand aliases and unions, and
    /// reject unknown tokens.
    #[test]
    fn preset_lists_parse_and_reject_unknown_tokens() {
        assert_eq!(
            parse_presets("LSK114,mab114").unwrap(),
            vec![Kit::Lsk114, Kit::Mab114]
        );
        assert_eq!(parse_presets("ulk114").unwrap(), vec![Kit::Rad114]);
        assert_eq!(parse_presets("ont").unwrap(), Kit::ONT.to_vec());
        assert_eq!(parse_presets("none").unwrap(), Vec::<Kit>::new());
        assert_eq!(
            parse_presets("lsk114,16s").unwrap_err(),
            UnknownPreset("16s".into())
        );
    }
}
