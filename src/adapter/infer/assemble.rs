//! Assembly of the candidates of one read end and one layer: graph paths,
//! boundary validation and support measurement.

use super::*;

/// An assembled end candidate: sequence, support, whether an independent
/// insert boundary was found, the summed original k-mer support of the
/// retained span, whether the assembly window could not bound the
/// insert-facing side, and the opening k-mers of the layers it divides
/// into, empty unless it ends at a division into strand primers or barcodes
/// (`division_kind`).
pub(super) type Candidate = (Vec<u8>, f64, bool, u64, bool, Vec<Vec<u8>>);

/// Returns whether the k-mer after a candidate occurs in `RUN_JUMP` times as
/// large a share of the windows as the candidate does: `present` of the
/// `recounted` validation windows hold the candidate, and `continuation` of
/// the `windows` assembly windows hold the k-mer. Shares are compared, since
/// the validation windows sample at most `RECOUNT_WINDOWS` of the assembly
/// windows.
pub(super) fn jumps_past(
    present: usize,
    recounted: usize,
    continuation: u32,
    windows: usize,
) -> bool {
    (present as u64) * u64::from(RUN_JUMP) * windows as u64
        <= u64::from(continuation) * recounted as u64
}

/// Returns the index of the first of `candidates` whose outer k-mer is
/// `next`, with `seq` joined to that candidate over the `KMER_K - 1` bases
/// they share. `seq` and `candidates` are candidates of `end`, and `next` is
/// the k-mer that continues the inner end of `seq`, which holds all of
/// `next` but its inner base. `None` when no candidate has `next` as its
/// outer k-mer or the inner end of `seq` does not hold the rest of `next`.
pub(super) fn joined_into(
    seq: &[u8],
    next: &[u8],
    candidates: &[Candidate],
    end: End,
) -> Option<(usize, Vec<u8>)> {
    let shared = KMER_K - 1;
    if seq.len() < shared || next.len() != KMER_K {
        return None;
    }
    candidates
        .iter()
        .enumerate()
        .find_map(|(index, (other, ..))| match end {
            End::Five => (seq[seq.len() - shared..] == next[..shared] && other.starts_with(next))
                .then(|| (index, [seq, &other[shared..]].concat())),
            End::Three => (seq[..shared] == next[1..] && other.ends_with(next))
                .then(|| (index, [&other[..other.len() - shared], seq].concat())),
        })
}

/// A path through the k-mer graph of one read end, with the span of its
/// outermost support run (`supported_span`) and the outermost division that
/// the reads tell the kind of, which ends it.
pub(super) struct GraphPath {
    cons: Vec<u8>,
    /// Original window counts of the k-mers of `cons`.
    weights: Vec<u32>,
    lo: usize,
    hi: usize,
    rises: bool,
    /// The edge, the kind and the opening k-mers of the continuations of a
    /// division (`division_point`, `division_kind`).
    division: Option<(usize, Division, [Vec<u8>; 2])>,
}

/// The k-mer graph of one read end and one layer: its paths, and the
/// validation windows sampled across the sample with their partners.
pub(super) struct EndGraph<'a> {
    /// Windows of the layer at this end.
    windows: usize,
    /// Exact k-mer support of the retained graph nodes.
    original_weights: std::collections::HashMap<u64, u32>,
    recount: Vec<&'a [u8]>,
    paths: Vec<GraphPath>,
}

impl EndGraph<'_> {
    /// Returns the opening k-mers of the layers that the paths divide into,
    /// strand primers or barcodes, as this end reads them.
    pub(super) fn strand_words(&self) -> Vec<Vec<u8>> {
        self.paths
            .iter()
            .filter_map(|path| path.division.as_ref())
            .filter(|(_, kind, _)| matches!(kind, Division::Strands | Division::Barcodes))
            .flat_map(|(_, _, words)| words.iter().cloned())
            .collect()
    }
}

/// Builds the k-mer graph of one end's `windows` and divides its paths.
/// `partners` holds, for each of `windows`, the physical window of the
/// other end of the same read, empty when the read has none; the
/// continuations of a division recur there (`division_kind`). Returns
/// `None` without a supported k-mer.
pub(super) fn end_graph<'a>(
    windows: &[&'a [u8]],
    partners: &[&'a [u8]],
    base: &AdapterConfig,
    end: End,
) -> Option<EndGraph<'a>> {
    if windows.len() < 3 {
        return None;
    }
    let assembly_windows: Vec<&[u8]> = windows
        .iter()
        .map(|w| match end {
            End::Five => &w[..WINDOW_LEN.min(w.len())],
            End::Three => &w[w.len().saturating_sub(WINDOW_LEN)..],
        })
        .collect();
    let exact = top_kmers(&assembly_windows, KMER_K, TOP_KMERS);
    if exact
        .first()
        .is_none_or(|&(_, count)| count < MIN_SUPPORT_WINDOWS as u32)
    {
        return None;
    }
    // Validation uses windows distributed across the complete sample. The
    // partners are sampled with the same stride, so they stay paired.
    let recount = stride_sample(windows, RECOUNT_WINDOWS);
    let partners = stride_sample(partners, RECOUNT_WINDOWS);
    let original_weights: std::collections::HashMap<u64, u32> = exact.iter().copied().collect();
    let mut deep = None;
    let mut paths = Vec::new();
    for cons in peel_paths(exact, KMER_K, end) {
        tracing::debug!(sequence = %String::from_utf8_lossy(&cons), "Assembled end candidate");
        // Original weights show the support of every k-mer of the path,
        // including k-mers earlier peels removed from the graph.
        let weights: Vec<u32> = cons
            .windows(KMER_K)
            .map(|w| {
                encode_kmer(w)
                    .and_then(|code| original_weights.get(&code).copied())
                    .unwrap_or(0)
            })
            .collect();
        let (lo, hi, rises) = supported_span(&weights, end);
        // A shared layer ends where its path divides into the primers of the
        // two strands, a boundary like a rise in support, and the insert
        // begins where it divides into the starts of templates. The other
        // read end tells the two apart (`division_kind`); variants of a
        // conserved insert divide into neither.
        let deep = deep.get_or_insert_with(|| kmer_counts(&recount, KMER_K));
        let division = division_point(&cons, deep, lo, hi, end)
            .into_iter()
            .find_map(|(edge, continuations)| {
                let shared = match end {
                    End::Five => &cons[edge - KMER_K..edge],
                    End::Three => &cons[edge..edge + KMER_K],
                };
                let kind =
                    division_kind(shared, &continuations, &recount, &partners, base.error_rate)?;
                tracing::debug!(sequence = %String::from_utf8_lossy(&cons), edge, ?kind, "Path divides");
                Some((edge, kind, continuations))
            });
        paths.push(GraphPath {
            cons,
            weights,
            lo,
            hi,
            rises,
            division,
        });
    }
    Some(EndGraph {
        windows: windows.len(),
        original_weights,
        recount,
        paths,
    })
}

/// Validates support and insert boundaries of the candidates of one end's
/// `graph`. `contrast` enables primer reconstruction from recurrent unprimed
/// window starts, which describe an insert boundary only in the first
/// discovery layer. `strand` holds the opening k-mers of the strand-specific
/// layers of the divisions of this and earlier layers at either end, as
/// this end reads them.
pub(super) fn assemble(
    graph: Option<EndGraph<'_>>,
    base: &AdapterConfig,
    end: End,
    contrast: bool,
    strand: &[Vec<u8>],
) -> Vec<Candidate> {
    let Some(EndGraph {
        windows,
        original_weights,
        recount,
        paths,
    }) = graph
    else {
        return Vec::new();
    };
    let n_recount = recount.len();
    let composition = base_composition(&recount);
    let following = FollowingBases::new(&recount, end);
    let mut out = Vec::new();
    let mut insert_starts = Vec::new();
    let mut primer_edges = vec![None; recount.len()];
    let mut primer_searcher = crate::adapter::search::new_searcher_fwd();
    let mut known_primers = std::collections::HashSet::new();
    // Contrast reads the validation windows outward from the end boundary.
    let reversed: Vec<Vec<u8>> = if contrast && end == End::Three {
        recount
            .iter()
            .map(|w| w.iter().rev().copied().collect())
            .collect()
    } else {
        Vec::new()
    };
    let oriented: Vec<&[u8]> = if reversed.is_empty() {
        recount.clone()
    } else {
        reversed.iter().map(Vec::as_slice).collect()
    };
    // Candidates whose insert boundary only unprimed read starts support.
    let mut contrast_only: std::collections::HashSet<Vec<u8>> = std::collections::HashSet::new();
    // Whether a candidate at the boundary follows the template, so that the
    // insert begins there for the reads holding it.
    let mut at_template = false;
    for GraphPath {
        cons,
        weights,
        mut lo,
        mut hi,
        mut rises,
        division,
    } in paths
    {
        let mut divided = Vec::new();
        let mut into_templates = false;
        if let Some((edge, kind, continuations)) = division {
            match end {
                End::Five => hi = edge,
                End::Three => lo = edge,
            }
            match kind {
                Division::Strands | Division::Barcodes => {
                    rises = true;
                    divided = continuations.to_vec();
                },
                Division::Templates => into_templates = true,
            }
        }
        // A homopolymer run at the inner end, such as the poly(A) tail of a
        // transcript behind a cDNA primer, varies in length between reads
        // and belongs to the insert; the layer ends where the run starts.
        let run = inner_run(&cons[lo..hi], end);
        if run >= PLATEAU && hi - lo >= run + KMER_K.max(MIN_PATTERN_LEN) {
            match end {
                End::Five => hi -= run,
                End::Three => lo += run,
            }
            rises = true;
        }
        let span = &weights[lo..=hi - KMER_K];
        let peak = span.iter().copied().max().unwrap_or(0);
        // The path weight measures completeness: a fragment running into
        // the insert or a sequencing variant carries weak k-mers.
        let weight: u64 = span.iter().map(|&w| u64::from(w)).sum();
        if peak < MIN_SUPPORT_WINDOWS as u32 {
            continue;
        }
        let trimmed = cons[lo..hi].to_vec();
        if is_repetitive(&trimmed) {
            continue;
        }
        // A variant or fragment of a stronger validated candidate merges
        // into it and needs no validation of its own.
        if out.iter().any(|(seq, _, _, other, _, _): &Candidate| {
            *other >= weight && same_adapter(&trimmed, seq, base.error_rate)
        }) {
            continue;
        }
        if !known_primers.is_empty()
            && predominantly_insert(
                &trimmed,
                &recount,
                end,
                edit_budget(base.error_rate, trimmed.len()),
                &primer_edges,
                &mut primer_searcher,
            )
        {
            continue;
        }
        let trimmed = if peak as usize * 4 < windows {
            polish_consensus(&trimmed, &recount)
        } else {
            trimmed
        };
        let mut trimmed = trim_unconserved_inner_end(&trimmed, &following, end, composition);
        // The insert of an amplicon begins at the inner end of a marker-gene
        // primer, or at the first column whose bases follow the template. A
        // candidate that is insert from its outer bases is dropped; when too
        // few bases lie before it at the boundary to hold a technical layer,
        // the insert begins at the boundary itself. A division into strand
        // primers already accounts for the alternative bases behind a
        // candidate, and a division into templates places the insert boundary.
        let start = if !divided.is_empty() {
            (None, 0)
        } else if into_templates {
            (Some(TemplateStart::Behind), usize::MAX)
        } else if let Some(keep) = marker_primer_end(&trimmed, end, base.error_rate) {
            let start = if keep < trimmed.len() {
                TemplateStart::Inside(keep)
            } else {
                TemplateStart::Behind
            };
            (Some(start), usize::MAX)
        } else {
            template_start(&trimmed, &recount, end, base.error_rate)
        };
        let mut template = false;
        match start {
            (Some(TemplateStart::Before(distance)), depth) => {
                tracing::debug!(sequence = %String::from_utf8_lossy(&trimmed), distance, depth, "Candidate lies in the template");
                at_template |= depth < MIN_PATTERN_LEN + distance;
                continue;
            },
            (Some(TemplateStart::Inside(column)), depth) if column < MIN_PATTERN_LEN => {
                tracing::debug!(sequence = %String::from_utf8_lossy(&trimmed), column, depth, "Candidate follows the template");
                at_template |= depth + column < MIN_PATTERN_LEN;
                continue;
            },
            (Some(TemplateStart::Inside(column)), _) => {
                trimmed = outer_part(&trimmed, column, end);
                template = true;
            },
            (Some(TemplateStart::Behind), _) => template = true,
            (None, _) => {},
        }
        if template {
            tracing::debug!(sequence = %String::from_utf8_lossy(&trimmed), "Template begins behind candidate");
        }
        // Reads that lack the shared layer of a division into strand
        // primers, in whole or in part, start in front of a primer rather
        // than at the insert: unprimed read starts with a strand-specific
        // layer at or behind them mark no insert boundary.
        let contrast = (contrast && !template)
            .then(|| contrast_boundary(&cons, &oriented, end, base.error_rate))
            .flatten()
            .filter(|boundary| {
                let start = &boundary.insert_start;
                let inner: &[u8] = match cons.windows(start.len()).position(|w| w == start) {
                    Some(at) => match end {
                        End::Five => &cons[at..],
                        End::Three => &cons[..at + start.len()],
                    },
                    None => &cons,
                };
                !strand.iter().any(|word| {
                    let mut held = |pattern: &[u8], text: &[u8]| {
                        let edits = edit_budget(base.error_rate, pattern.len());
                        !hits(&mut primer_searcher, pattern, text, edits).is_empty()
                    };
                    held(start, word) || held(word, inner)
                })
            });
        let has_insert_boundary = contrast.is_some() || template;
        let from_contrast = contrast.is_some() && !template;
        let mut unbounded = false;
        let mut measured = None;
        let sequences = if let Some(boundary) = contrast {
            insert_starts.push(boundary.insert_start);
            boundary.primers
        } else if template {
            vec![trimmed]
        } else {
            let word = match end {
                End::Five => &cons[hi - KMER_K..hi],
                End::Three => &cons[lo..lo + KMER_K],
            };
            let code = encode_kmer(word).unwrap();
            let boundary_weight = original_weights[&code];
            let mask = (1u64 << (2 * KMER_K)) - 1;
            let (continuation, next) = (0..4)
                .map(|base| {
                    let next = match end {
                        End::Five => ((code << 2) | base) & mask,
                        End::Three => (code >> 2) | (base << (2 * (KMER_K - 1))),
                    };
                    (original_weights.get(&next).copied().unwrap_or(0), next)
                })
                .max()
                .unwrap_or((0, 0));
            let observed_boundary = match end {
                End::Five => hi < cons.len(),
                End::Three => lo > 0,
            };
            // Support drops at an insert boundary. It rises where a layer
            // such as a barcode joins a shared downstream layer: between the
            // support plateaus of the path, or where the downstream k-mer
            // occurs in a `RUN_JUMP` times larger share of the windows than
            // the candidate does at all (`jumps_past`). Assembly windows shorter than the layer
            // stack depress the downstream k-mer count; a twofold excess in
            // those counts is confirmed on the validation windows, where a
            // variant path joining its own family never reaches twofold. A
            // boundary inside one technical sequence changes support little.
            let drop = continuation * 2 <= boundary_weight;
            let (present, anchored) = terminal_support(
                &trimmed,
                &recount,
                end,
                edit_budget(base.error_rate, trimmed.len()),
            );
            measured = Some((present, anchored));
            let rise = rises
                || jumps_past(present, n_recount, continuation, windows)
                || (continuation >= 2 * boundary_weight && {
                    let downstream = windows_containing(
                        &mut primer_searcher,
                        &decode_kmer(next, KMER_K),
                        &recount,
                        edit_budget(base.error_rate, KMER_K),
                    );
                    downstream as usize >= 2 * present
                });
            // The read base after the candidate marks an insert boundary
            // directly when it is not conserved (see `FollowingBases`);
            // erosion at the physical end depresses the boundary k-mer and can
            // hide the drop in k-mer support.
            let follows_insert = following
                .after(&trimmed, trimmed.len(), end)
                .is_some_and(|counts| !conserved(counts, composition));
            let terminated = (drop && supported_termination(word, &recount, end)) || follows_insert;
            let bounded = (observed_boundary || cons.len() < LMAX) && (rise || terminated);
            if !bounded {
                tracing::debug!(sequence = %String::from_utf8_lossy(&trimmed), observed_boundary,
                    boundary_weight, continuation, present, drop, terminated,
                    "Recurrent sequence has no supported insert boundary");
            }
            unbounded = !bounded;
            // A candidate that opens a strand-specific layer is kept without
            // an insert boundary (`discover`). When its support carries on
            // at its own level into the outer k-mer of a candidate of an
            // earlier path, it ends only because the peel of that path took
            // the k-mer, as where the k-mers that reach into a
            // homopolymer run, which keep their support through its length
            // errors, set the support floor of a span (`supported_span`)
            // above the rest of a primer. The two are one primer, which
            // replaces the inner candidate and ends where it does.
            let joinable = unbounded
                && !drop
                && continuation < 2 * boundary_weight
                && strand.iter().any(|word| {
                    let edits = edit_budget(base.error_rate, word.len());
                    !hits(&mut primer_searcher, word, &trimmed, edits).is_empty()
                });
            if let Some((index, joined)) = joinable
                .then(|| joined_into(&trimmed, &decode_kmer(next, KMER_K), &out, end))
                .flatten()
            {
                let edits = edit_budget(base.error_rate, joined.len());
                let (present, anchored) = terminal_support(&joined, &recount, end, edits);
                let support = present as f64 / n_recount as f64;
                if present >= MIN_SUPPORT_WINDOWS
                    && support >= KEEP_SUPPORT
                    && anchored * 100 >= present * ANCHORED_PERCENT
                {
                    tracing::debug!(sequence = %String::from_utf8_lossy(&joined), present, anchored, "Candidate runs into a candidate of its end");
                    let inner = &mut out[index];
                    if contrast_only.remove(&inner.0) {
                        contrast_only.insert(joined.clone());
                    }
                    inner.0 = joined;
                    inner.1 = support;
                    inner.3 += weight;
                    continue;
                }
            }
            vec![trimmed]
        };
        for trimmed in sequences {
            if trimmed.len() < MIN_PATTERN_LEN || is_repetitive(&trimmed) {
                continue;
            }
            // Presence counts each supporting window once, including reads
            // whose sequencing errors disrupted individual exact k-mers.
            let k_cons = edit_budget(base.error_rate, trimmed.len());
            let (present, anchored) = measured
                .take()
                .unwrap_or_else(|| terminal_support(&trimmed, &recount, end, k_cons));
            let support = present as f64 / n_recount as f64;
            tracing::debug!(sequence = %String::from_utf8_lossy(&trimmed), present, anchored, peak, has_insert_boundary, "Validated end candidate");
            if present >= MIN_SUPPORT_WINDOWS
                && support >= KEEP_SUPPORT
                && anchored * 100 >= present * ANCHORED_PERCENT
            {
                if has_insert_boundary && known_primers.insert(trimmed.clone()) {
                    for hit in primer_searcher.search_texts(&trimmed, &recount, k_cons) {
                        let edge = match end {
                            End::Five => hit.text_end,
                            End::Three => hit.text_start,
                        };
                        primer_edges[hit.text_idx] = Some((edge, trimmed.len() / 2));
                    }
                }
                if from_contrast {
                    contrast_only.insert(trimmed.clone());
                }
                out.push((
                    trimmed,
                    support,
                    has_insert_boundary,
                    weight,
                    unbounded,
                    divided.clone(),
                ));
            }
        }
    }
    // The layers that a division divides into are assembled whole behind
    // the shared layer, in the next layer; a candidate that reaches past
    // the inner end of a dividing candidate in most of at least
    // `MIN_SUPPORT_WINDOWS` reads holding both is left to it.
    let dividing: Vec<Vec<Option<(usize, usize)>>> = out
        .iter()
        .filter(|(.., divided)| !divided.is_empty())
        .map(|(seq, ..)| hit_spans(seq, &recount, end, edit_budget(base.error_rate, seq.len())))
        .collect();
    if !dividing.is_empty() {
        out.retain(|(seq, .., divided)| {
            if !divided.is_empty() {
                return true;
            }
            let spans = hit_spans(seq, &recount, end, edit_budget(base.error_rate, seq.len()));
            !dividing.iter().any(|shared| {
                let (mut held, mut behind) = (0, 0);
                for (own, shared) in spans.iter().zip(shared) {
                    if let (Some((_, reach)), Some((_, inner))) = (own, shared) {
                        held += 1;
                        behind += usize::from(*reach > inner + FORM_TRIM_SLACK);
                    }
                }
                held >= MIN_SUPPORT_WINDOWS && 2 * behind > held
            })
        });
    }
    // Behind a boundary where the insert begins, only candidates that end at
    // an insert boundary themselves, divide into strand primers or open a
    // strand-specific layer are technical.
    out.retain(|(seq, _, boundary, _, _, divided)| {
        *boundary
            || !divided.is_empty()
            || strand.iter().any(|word| {
                !hits(
                    &mut primer_searcher,
                    word,
                    seq,
                    edit_budget(base.error_rate, word.len()),
                )
                .is_empty()
            })
            || (!at_template
                && !insert_starts
                    .iter()
                    .any(|start| seq.windows(start.len()).any(|word| word == start)))
    });
    let mut searcher = crate::adapter::search::new_searcher_fwd();
    if primer_edges.iter().any(Option::is_some) {
        out.retain(|(seq, _, boundary, _, _, _)| {
            if *boundary {
                return true;
            }
            !predominantly_insert(
                seq,
                &recount,
                end,
                edit_budget(base.error_rate, seq.len()),
                &primer_edges,
                &mut searcher,
            )
        });
    }
    // A candidate that reads past the inner end of a primer in the reads
    // holding both continues into the insert that begins there; it ends
    // where the primer does. A candidate that ends inside such a primer, as
    // an outer layer assembled together with the primer's first bases does,
    // is continued to the primer's inner end. Both need a candidate at the
    // insert boundary, which a library without amplicons lacks.
    let mut flagged: Vec<bool> = out
        .iter()
        .map(|(_, _, boundary, _, _, _)| *boundary)
        .collect();
    if !flagged.contains(&true) {
        out.retain(|(seq, _, _, _, _, _)| seq.len() >= MIN_PATTERN_LEN);
        return out;
    }
    let spans: Vec<Vec<Option<(usize, usize)>>> = out
        .iter()
        .map(|(seq, _, _, _, _, _)| {
            hit_spans(seq, &recount, end, edit_budget(base.error_rate, seq.len()))
        })
        .collect();
    // Reads that lack an outer adapter start at the primer behind it as they
    // would at the insert, so a boundary that only unprimed read starts
    // support gives way to a template that begins further inward in the
    // reads holding both.
    let template: Vec<bool> = out
        .iter()
        .zip(&flagged)
        .map(|((seq, ..), &flag)| flag && !contrast_only.contains(seq))
        .collect();
    for j in 0..out.len() {
        if flagged[j]
            && contrast_only.contains(&out[j].0)
            && (0..out.len())
                .any(|i| i != j && template[i] && read_through(&spans[i], &spans[j]) > 0)
        {
            tracing::debug!(sequence = %String::from_utf8_lossy(&out[j].0), "Template behind an unprimed-read boundary");
            flagged[j] = false;
            out[j].2 = false;
        }
    }
    // A candidate reads past a primer it holds; a sibling primer behind the
    // same adapter aligns into its reads over the shared adapter only.
    let seqs: Vec<Vec<u8>> = out.iter().map(|(seq, ..)| seq.clone()).collect();
    let mut cut = vec![false; out.len()];
    for (i, (seq, _, boundary, _, unbounded, _)) in out.iter_mut().enumerate() {
        let excess = (0..spans.len())
            .filter(|&j| j != i && flagged[j] && same_adapter(&seqs[j], &seqs[i], base.error_rate))
            .map(|j| read_through(&spans[i], &spans[j]))
            .max()
            .unwrap_or(0);
        if excess > 0 {
            tracing::debug!(sequence = %String::from_utf8_lossy(seq), excess, "Candidate reads past a primer");
            *seq = outer_part(seq, seq.len().saturating_sub(excess), end);
            *boundary = true;
            *unbounded = false;
            cut[i] = true;
        }
    }
    let primers: Vec<(usize, Vec<u8>)> = out
        .iter()
        .enumerate()
        .filter(|&(j, _)| flagged[j] && !cut[j])
        .map(|(j, (seq, _, _, _, _, _))| (j, seq.clone()))
        .collect();
    for (i, (seq, _, boundary, _, unbounded, _)) in out.iter_mut().enumerate() {
        if flagged[i] || cut[i] {
            continue;
        }
        if let Some(joined) = primers
            .iter()
            .find_map(|(j, primer)| continued_into(seq, primer, &spans[i], &spans[*j], end))
        {
            tracing::debug!(sequence = %String::from_utf8_lossy(&joined), "Candidate continues into a primer");
            *seq = joined;
            *boundary = true;
            *unbounded = false;
        }
    }
    out.retain(|(seq, _, _, _, _, _)| seq.len() >= MIN_PATTERN_LEN);
    out
}
