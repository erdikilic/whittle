//! Conversion of legacy tag forms on input: the lowercase `Mm`/`Ml`
//! modification tags, an integer mean quality `qs` and HiFi kinetics that
//! index the whole CCS read.

use super::*;

/// The lowercase spellings of the base-modification tags, each with the tag
/// it stands for. htslib reads `Mm` in place of an absent `MM` and `Ml` in
/// place of an absent `ML` (`sam_mods.c`).
const LEGACY_MOD_TAGS: [([u8; 2], [u8; 2]); 2] = [(*b"Mm", *b"MM"), (*b"Ml", *b"ML")];

/// The HiFi kinetics arrays: `fi`/`fp` in base order, `ri`/`rp` last base
/// first (`REVERSED_PERBASE_TAGS`).
const HIFI_KINETICS_TAGS: [[u8; 2]; 4] = [*b"fi", *b"fp", *b"ri", *b"rp"];

/// The tags `upgrade_legacy_tags` can change.
const UPGRADED_TAGS: [[u8; 2]; 9] = [
    *b"Mm", *b"Ml", *b"MM", *b"ML", *b"qs", *b"fi", *b"fp", *b"ri", *b"rp",
];

/// Returns whether an integer `qs` is a mean read quality rather than a
/// query coordinate: the record carries no `qe` and its name follows no
/// PacBio convention (`parse_pacbio_name`). PacBio query coordinates are a
/// `qs`/`qe` pair.
fn ont_integer_qs(name: Option<&[u8]>, has_qe: bool) -> bool {
    !has_qe && !name.is_some_and(|n| parse_pacbio_name(n).is_some())
}

/// Returns the query interval `[qs, qe)` of a read of `len` bases, when it
/// spans exactly `len` bases.
fn kept_span(qs: i64, qe: i64, len: usize) -> Option<(usize, usize)> {
    let (qs, qe) = (usize::try_from(qs).ok()?, usize::try_from(qe).ok()?);
    (qe.checked_sub(qs)? == len).then_some((qs, qe))
}

/// Returns the entries of a HiFi kinetics array of `whole` values that hold
/// the bases `[qs, qe)` of a read of `len` bases, for an array that indexes
/// the whole CCS read: `[qs, qe)` in base order, `[whole - qe, whole - qs)`
/// last base first. `None` for an array of the read length or one too short
/// to hold the interval.
fn unclipped_window(
    tag: [u8; 2],
    whole: usize,
    (qs, qe): (usize, usize),
    len: usize,
) -> Option<(usize, usize)> {
    if whole == len || whole < qe {
        return None;
    }
    Some(if REVERSED_PERBASE_TAGS.contains(&tag) {
        (whole - qe, whole - qs)
    } else {
        (qs, qe)
    })
}

/// Converts the legacy tag forms of `rec`. `Mm`/`Ml` values move to an absent
/// `MM`/`ML` and are dropped beside a present one, as htslib reads them. An
/// integer mean quality `qs` (`ont_integer_qs`) becomes a float. HiFi
/// kinetics that index the whole CCS read are cut to the bases of the read
/// (`unclipped_window`). Returns whether `rec` held a legacy form.
pub(super) fn upgrade_legacy_tags(rec: &mut RecordBuf) -> bool {
    let qs = Tag::new(b'q', b's');
    let ont_qs = ont_integer_qs(
        rec.name().map(AsRef::as_ref),
        rec.data().get(&Tag::new(b'q', b'e')).is_some(),
    );
    let len = rec.sequence().len();
    let kept = query_span(rec).and_then(|(qs, qe)| kept_span(qs, qe, len));
    let data = rec.data_mut();
    let mut found = false;
    for (legacy, current) in LEGACY_MOD_TAGS {
        if let Some((_, value)) = data.remove(&Tag::new(legacy[0], legacy[1])) {
            found = true;
            let current = Tag::new(current[0], current[1]);
            if data.get(&current).is_none() {
                data.insert(current, value);
            }
        }
    }
    if ont_qs && let Some(mean) = data.get(&qs).and_then(Value::as_int) {
        data.insert(qs, Value::Float(mean as f32));
        found = true;
    }
    if let Some(span) = kept {
        for t in HIFI_KINETICS_TAGS {
            let tag = Tag::new(t[0], t[1]);
            let cut = match data.get(&tag) {
                Some(Value::Array(array)) => unclipped_window(t, array_len(array), span, len)
                    .map(|(start, end)| slice_array(array, start, end)),
                _ => None,
            };
            if let Some(cut) = cut {
                data.insert(tag, Value::Array(cut));
                found = true;
            }
        }
    }
    found
}

/// Returns `record` with its legacy tag forms converted (`upgraded_tags`); a
/// record without one is returned as is.
pub(super) fn current_tags(
    record: bam::Record,
    counters: &Counters,
) -> anyhow::Result<bam::Record> {
    Ok(upgraded_tags(&record, counters)?.unwrap_or(record))
}

/// Decodes an integer aux field from its raw BAM value bytes (`ty` + value),
/// returning `None` for non-integer types.
fn raw_field_integer(ty: u8, value: &[u8]) -> Option<i64> {
    Some(match ty {
        b'c' => i64::from(value[0] as i8),
        b'C' => i64::from(value[0]),
        b's' => i64::from(i16::from_le_bytes([value[0], value[1]])),
        b'S' => i64::from(u16::from_le_bytes([value[0], value[1]])),
        b'i' => i64::from(i32::from_le_bytes([value[0], value[1], value[2], value[3]])),
        b'I' => i64::from(u32::from_le_bytes([value[0], value[1], value[2], value[3]])),
        _ => return None,
    })
}

/// Rebuilds a raw record that carries a legacy tag form with the tags of
/// `upgrade_legacy_tags` and counts it in `Counters::legacy_tags_reads`. The
/// workflows process the rebuilt record as any other. `None` for a record
/// without a legacy form.
pub(super) fn upgraded_tags(
    record: &bam::Record,
    counters: &Counters,
) -> anyhow::Result<Option<bam::Record>> {
    // Inspect all legacy-relevant tags in one scan of the raw aux block.
    let aux = record.data().as_bytes();
    let mut has_legacy_mod = false;
    let mut qs_val: Option<Option<i64>> = None;
    let mut qe_val: Option<Option<i64>> = None;
    let mut hifi_lens: [Option<Option<usize>>; 4] = [None; 4];
    let mut pos = 0;
    while pos < aux.len() {
        let Ok(field) = next_field(aux, pos) else {
            break;
        };
        pos = field.bytes.end;
        let value = &aux[field.bytes.start + 3..field.bytes.end];
        match field.tag {
            [b'M', b'm'] | [b'M', b'l'] => has_legacy_mod = true,
            [b'q', b's'] if qs_val.is_none() => {
                qs_val = Some(raw_field_integer(field.ty, value));
            },
            [b'q', b'e'] if qe_val.is_none() => {
                qe_val = Some(raw_field_integer(field.ty, value));
            },
            tag => {
                if let Some(slot) = HIFI_KINETICS_TAGS.iter().position(|t| *t == tag)
                    && hifi_lens[slot].is_none()
                {
                    hifi_lens[slot] = Some(field.array.map(|(_, count)| count));
                }
            },
        }
    }
    let qs_int = qs_val.flatten();
    let qe_int = qe_val.flatten();
    let integer_qs =
        qs_int.is_some() && ont_integer_qs(record.name().map(AsRef::as_ref), qe_val.is_some());
    let len = record.sequence().len();
    let unclipped = qs_int
        .zip(qe_int)
        .and_then(|(qs, qe)| kept_span(qs, qe, len))
        .is_some_and(|span| {
            HIFI_KINETICS_TAGS
                .into_iter()
                .zip(hifi_lens)
                .any(|(t, whole)| {
                    whole
                        .flatten()
                        .is_some_and(|w| unclipped_window(t, w, span, len).is_some())
                })
        });
    if !integer_qs && !unclipped && !has_legacy_mod {
        return Ok(None);
    }
    let mut decoded = decode_raw_record(record).with_context(read_context(record))?;
    upgrade_legacy_tags(&mut decoded);
    let updates = UPGRADED_TAGS
        .into_iter()
        .map(|t| {
            let tag = Tag::new(t[0], t[1]);
            (tag, decoded.data().get(&tag).cloned())
        })
        .collect();
    let keep = TagRemoval::default();
    let edit = RecordEdit {
        updates,
        ..RecordEdit::unchanged(record.sequence().len(), &keep)
    };
    let bytes = build_record(record, edit).with_context(read_context(record))?;
    counters.legacy_tags_reads.fetch_add(1, Ordering::Relaxed);
    let upgraded = raw_record_from_bytes(&bytes).with_context(read_context(record))?;
    Ok(Some(upgraded))
}
