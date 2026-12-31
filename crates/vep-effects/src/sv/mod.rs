// Copyright (c) 2026-present Natera, Inc.
// Licensed under the Apache License, Version 2.0 (see LICENSE).

//! Structural variant consequence calculation.
//!
//! This module handles consequence assignment for structural variants (symbolic
//! alleles like `<DEL>`, `<DUP>`, `<INV>`, BND notation, etc.). The approach mirrors
//! Ensembl VEP's `StructuralVariationOverlapAllele` logic.
//!
//! Ensembl VEP source citations name modules of ensembl-variation release/116
//! (`Bio/EnsEMBL/Variation/...`) and, where a citation says so, of ensembl-vep release/116.3
//! (`Bio/EnsEMBL/VEP/...`); `Stats` is in ensembl-vep, and `Slice`, `Transcript` and the
//! `Mapper` modules are in ensembl core release/116.

pub mod breakend;
mod cnv;
mod deletion;
mod duplication;
mod insertion;
mod inversion;

use std::sync::Arc;

use smallvec::SmallVec;
use vep_core::consequence::{Consequence, ConsequenceList, Impact, TranscriptConsequence};
use vep_core::coordinate::Strand;
use vep_core::transcript::Transcript;
use vep_core::variant::{InputVariant, VariantClass};

/// Check whether an SV overlaps the mature miRNA subfeature of a miRNA transcript.
///
/// Ensembl VEP emits `mature_miRNA_variant` when the SV overlaps the genomic region
/// corresponding to the cDNA range in the transcript's `miRNA` attribute. This
/// mirrors `within_mature_miRNA` (`Utils/VariationEffect.pm:532-558`).
pub(crate) fn is_mature_mirna_sv(transcript: &Transcript, sv_start: u64, sv_end: u64) -> bool {
    mature_mirna_genomic_ranges(transcript)
        .iter()
        .any(|&(lo, hi)| overlap_bp(sv_start, sv_end, lo, hi) > 0)
}

/// The genomic ranges of a miRNA transcript's mature products, from the cDNA ranges of
/// its `miRNA` attributes through the mapper pairs; empty for any other transcript.
pub(crate) fn mature_mirna_genomic_ranges(transcript: &Transcript) -> Vec<(u64, u64)> {
    let mut ranges = Vec::new();
    if !transcript.facts().is_mirna {
        return ranges;
    }
    let Some(mapper) = transcript.vefc.as_ref().and_then(|v| v.mapper.as_ref()) else {
        return ranges;
    };
    for attr in &transcript.attributes {
        if &*attr.code != "miRNA" {
            continue;
        }
        if let Some((cdna_start, cdna_end)) = parse_mirna_cdna_range(&attr.value) {
            for pair in &mapper.exon_coord_mapper.pairs {
                if cdna_start > pair.from_end || cdna_end < pair.from_start {
                    continue;
                }
                let clamped_cdna_lo = cdna_start.max(pair.from_start);
                let clamped_cdna_hi = cdna_end.min(pair.from_end);

                // Map cDNA to genomic. For forward strand (ori >= 0), from_start
                // maps to to_start. For reverse strand (ori < 0), from_start maps
                // to to_end.
                let (genomic_lo, genomic_hi) = if pair.ori >= 0 {
                    let lo = pair.to_start + (clamped_cdna_lo - pair.from_start);
                    let hi = pair.to_start + (clamped_cdna_hi - pair.from_start);
                    (lo, hi)
                } else {
                    let lo = pair.to_end - (clamped_cdna_hi - pair.from_start);
                    let hi = pair.to_end - (clamped_cdna_lo - pair.from_start);
                    (lo, hi)
                };
                ranges.push((genomic_lo, genomic_hi));
            }
        }
    }
    ranges
}

/// Ensembl VEP's context terms for a structural allele that engulfs a transcript, without
/// the row default; empty for a translated transcript of any biotype other than
/// `protein_coding` and `nonsense_mediated_decay` (`IG_V_gene`, `TR_C_gene`,
/// `polymorphic_pseudogene`).
///
/// For a complete overlap `_bvfo_preds`
/// (BaseVariationFeatureOverlapAllele.pm:465-477) returns only `complete_overlap`,
/// `within_feature` and the transcript biotype as a key, so `_skip_oc` (:317-333)
/// leaves these predicates to run, each gated by its `include` hash in
/// `Utils/Constants.pm`:
///
/// - `mature_miRNA_variant` (:1079-1098, `protein_coding => 0`,
///   `nonsense_mediated_decay => 0`) is tier 2: once it fires
///   `get_all_OverlapConsequences` (BaseVariationFeatureOverlapAllele.pm:267) stops
///   before every tier-3 term, so it is the whole list, `feature_truncation` included.
/// - `NMD_transcript_variant` (:1178-1196, `nonsense_mediated_decay => 1`):
///   `within_nmd_transcript` (VariationEffect.pm:477-482) holds on the biotype alone.
/// - `non_coding_transcript_variant` (:1197-1215, `protein_coding => 0`): runs for
///   every biotype but `protein_coding`; `within_non_coding_gene` (:495-500) needs
///   `not $feat->translation`.
/// - `coding_transcript_variant` (:1216-1234, `protein_coding => 1`): runs only for
///   biotype `protein_coding`; `within_coding_gene` (:484-489) needs a translation.
pub(crate) fn engulfed_transcript_context_terms(
    transcript: &Transcript,
    sv_start: u64,
    sv_end: u64,
) -> ConsequenceList {
    let mut terms: ConsequenceList = SmallVec::new();
    if is_mature_mirna_sv(transcript, sv_start, sv_end) {
        terms.push(Consequence::MatureMirnaVariant);
        return terms;
    }
    let facts = transcript.facts();
    if facts.is_nmd {
        terms.push(Consequence::NmdTranscriptVariant);
    }
    if facts.is_protein_coding {
        if transcript.has_cds() {
            terms.push(Consequence::CodingTranscriptVariant);
        }
    } else if !transcript.has_cds() {
        terms.push(Consequence::NonCodingTranscriptVariant);
    }
    terms
}

/// The whole row for a structural allele that engulfs a transcript and takes no
/// tier-1 term (`transcript_ablation` needs the `deletion` class,
/// `transcript_amplification` a copy-number gain): the context terms of
/// `engulfed_transcript_context_terms`, or `intergenic_variant` when there are none,
/// which is `$cons = [$DEFAULT_OVERLAP_CONSEQUENCE] unless @$cons`
/// (BaseVariationFeatureOverlapAllele.pm:285) written on the transcript row.
pub(crate) fn engulfed_transcript_row_terms(
    transcript: &Transcript,
    sv_start: u64,
    sv_end: u64,
) -> ConsequenceList {
    let mut terms = engulfed_transcript_context_terms(transcript, sv_start, sv_end);
    if terms.is_empty() {
        terms.push(Consequence::IntergenicVariant);
    }
    terms
}

/// Parse a "N-M" pattern from a miRNA attribute value, returning (start, end) as cDNA positions.
fn parse_mirna_cdna_range(value: &str) -> Option<(u64, u64)> {
    let bytes = value.as_bytes();
    let mut i = 0usize;
    while i < bytes.len() {
        while i < bytes.len() && !bytes[i].is_ascii_digit() {
            i += 1;
        }
        if i >= bytes.len() {
            break;
        }
        let start_i = i;
        while i < bytes.len() && bytes[i].is_ascii_digit() {
            i += 1;
        }
        let left: u64 = std::str::from_utf8(&bytes[start_i..i]).ok()?.parse().ok()?;

        if i >= bytes.len() || bytes[i] != b'-' {
            continue;
        }
        i += 1;
        if i >= bytes.len() || !bytes[i].is_ascii_digit() {
            continue;
        }
        let end_i = i;
        while i < bytes.len() && bytes[i].is_ascii_digit() {
            i += 1;
        }
        let right: u64 = std::str::from_utf8(&bytes[end_i..i]).ok()?.parse().ok()?;
        return Some((left.min(right), left.max(right)));
    }
    None
}

/// Compute the number of overlapping base pairs between two intervals.
pub(crate) fn overlap_bp(a_start: u64, a_end: u64, b_start: u64, b_end: u64) -> u64 {
    let lo = a_start.max(b_start);
    let hi = a_end.min(b_end);
    if lo <= hi {
        hi - lo + 1
    } else {
        0
    }
}

pub(crate) fn overlaps_any_exon(transcript: &Transcript, sv_start: u64, sv_end: u64) -> bool {
    transcript
        .exons
        .iter()
        .any(|exon| overlap_bp(sv_start, sv_end, exon.start, exon.end) > 0)
}

pub(crate) fn transcript_introns(transcript: &Transcript) -> &[vep_core::transcript::Intron] {
    if let Some(ref vefc) = transcript.vefc {
        if !vefc.introns.is_empty() {
            return &vefc.introns;
        }
    }
    &transcript.introns
}

/// Check whether an SV overlaps any intron using Ensembl VEP's *trimmed* boundaries.
///
/// Ensembl VEP's `_intron_effects` (BaseTranscriptVariationAllele.pm:143-150) sets the
/// `intronic` flag with `overlap($r_start, $r_end, $intron_start + 2, $intron_end - 2)`
/// since the 2 bases at each intron end are the invariant splice donor (GT) and
/// acceptor (AG) dinucleotides, which Ensembl VEP attributes to the splice-site terms
/// rather than to `intron_variant`. `within_intron` (VariationEffect.pm:629)
/// returns exactly that flag, so an SV that touches an intron only within those
/// 4 boundary bases gets no `intron_variant` from Ensembl VEP.
///
/// An intron of <= 4 bp has no interior at all under this rule and can never be
/// `intronic`, and neither can a frameshift intron: `_intron_effects` flags the
/// span that overlaps one and moves to the next intron before this test
/// (`BaseTranscriptVariationAllele.pm:138-141`).
pub(crate) fn overlaps_any_intron_trimmed(
    transcript: &Transcript,
    sv_start: u64,
    sv_end: u64,
) -> bool {
    transcript_introns(transcript).iter().any(|intron| {
        if is_frameshift_intron(intron) {
            return false;
        }
        let trimmed_start = intron.start.saturating_add(2);
        let trimmed_end = intron.end.saturating_sub(2);
        if trimmed_start > trimmed_end {
            return false;
        }
        overlap_bp(sv_start, sv_end, trimmed_start, trimmed_end) > 0
    })
}

/// Ensembl VEP's `_frameshift` flag on an intron, one of at most 13 bases
/// (`abs($intron_end - $intron_start) <= 12`, `BaseTranscriptVariation.pm:1032-1034`);
/// an intron whose start lies past its end is never flagged (`:1014`).
fn is_frameshift_intron(intron: &vep_core::transcript::Intron) -> bool {
    intron.is_frameshift()
}

/// Which of Ensembl VEP's positional predicates hold for a structural span wholly inside a
/// frameshift intron.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct FrameshiftIntronSpan {
    /// `within_cds`: the span overlaps the coding region.
    pub(crate) coding: bool,
    /// `within_5_prime_utr`.
    pub(crate) five_prime_utr: bool,
    /// `within_3_prime_utr`.
    pub(crate) three_prime_utr: bool,
}

/// Ensembl VEP's reading of `sv_start..=sv_end` when it overlaps no exon and lies in a
/// frameshift intron (`is_frameshift_intron`); `None` for every other span.
///
/// `_intron_effects` sets `within_frameshift_intron` for such an intron and moves to the
/// next before its `intronic` test (`BaseTranscriptVariationAllele.pm:138-141`), so the
/// span is not `intron_variant`. `within_cdna` returns `within_transcript` for it
/// (`Utils/VariationEffect.pm:687-691`): `feature_truncation` and `feature_elongation`
/// hold for the allele classes that carry them, and a span before or after the coding
/// region takes its UTR term (`:696-756`). `within_cds` returns the span's overlap with
/// the coding region (`:654-665`), which `coding_unknown` makes `coding_sequence_variant`
/// for every structural allele.
pub(crate) fn frameshift_intron_span(
    transcript: &Transcript,
    sv_start: u64,
    sv_end: u64,
) -> Option<FrameshiftIntronSpan> {
    let in_frameshift_intron = transcript_introns(transcript).iter().any(|intron| {
        is_frameshift_intron(intron) && sv_end >= intron.start && sv_start <= intron.end
    });
    if !in_frameshift_intron || overlaps_any_exon(transcript, sv_start, sv_end) {
        return None;
    }
    let Some((cds_start, cds_end)) = crate::consequences::genomic_coding_bounds(transcript) else {
        return Some(FrameshiftIntronSpan {
            coding: false,
            five_prime_utr: false,
            three_prime_utr: false,
        });
    };
    let before_coding = sv_start < cds_start;
    let after_coding = sv_end > cds_end;
    let (five_prime_utr, three_prime_utr) = match transcript.strand {
        Strand::Forward => (before_coding, after_coding),
        Strand::Reverse => (after_coding, before_coding),
    };
    Some(FrameshiftIntronSpan {
        coding: sv_end >= cds_start && sv_start <= cds_end,
        five_prime_utr,
        three_prime_utr,
    })
}

/// Whether Ensembl emits `splice_polypyrimidine_tract_variant` for a structural
/// allele spanning `sv_start..=sv_end` on `transcript`.
///
/// The term's `variant_feature_class` is `BaseVariationFeature`
/// (`Utils/Constants.pm:969-987`), so it applies to a `StructuralVariationFeature`;
/// the other splice terms are `VariationFeature`-only and never reach a structural
/// allele. Its predicate (`Utils/VariationEffect.pm:607-614`) reads
/// `polypyrimidine_splice_site` on a forward-strand transcript and
/// `polypyrimidine_splice_site_reverse` on a reverse-strand one. `_intron_effects`
/// (`BaseTranscriptVariationAllele.pm:155-161`) sets them for every overlapped
/// intron with `overlap($start, $end, $intron_end - 16, $intron_end - 2)` and
/// `overlap($start, $end, $intron_start + 2, $intron_start + 16)`, where the
/// region is the whole span for a structural allele
/// (`StructuralVariationOverlapAllele.pm:210-214`).
///
/// The predicate only runs when `_skip_oc` (`BaseVariationFeatureOverlapAllele.pm:317-333`)
/// passes the term's `include => {exon => 0, intron => 1}`. The `exon`
/// pre-predicate (`:511-516`) is `_overlapped_exons` over the span, stretched by
/// 12 bases on each side when the transcript has a frameshift intron
/// (`BaseTranscriptVariation.pm:848-869`), so a span that touches any exon of the
/// transcript never carries the term. A span that engulfs the transcript gets
/// neither key (`:465-477`) and is skipped as well; every caller returns before
/// reaching this test in that case. The `intron` requirement adds nothing here:
/// a tract window lies inside its intron's overlap region for any intron of 14 bp
/// or more, and a shorter intron puts the window inside an exon, where the `exon`
/// test already stops the term.
pub(crate) fn overlaps_polypyrimidine_tract(
    transcript: &Transcript,
    sv_start: u64,
    sv_end: u64,
) -> bool {
    let lo = sv_start.min(sv_end);
    let hi = sv_start.max(sv_end);

    let stretch = if transcript.facts().vefc_has_frameshift_intron {
        12
    } else {
        0
    };
    if overlaps_any_exon(
        transcript,
        lo.saturating_sub(stretch),
        hi.saturating_add(stretch),
    ) {
        return false;
    }

    transcript_introns(transcript).iter().any(|intron| {
        // An intron whose start lies past its end is in neither intron tree
        // (`BaseTranscriptVariation.pm:1014`), so `_intron_effects` never reads it.
        if intron.start > intron.end {
            return false;
        }
        let (ppt_start, ppt_end) = match transcript.strand {
            Strand::Forward => (intron.end.saturating_sub(16), intron.end.saturating_sub(2)),
            Strand::Reverse => (
                intron.start.saturating_add(2),
                intron.start.saturating_add(16),
            ),
        };
        overlap_bp(lo, hi, ppt_start, ppt_end) > 0
    })
}

/// Whether one of a BND's breakends lies close enough to a transcript for Ensembl VEP to
/// annotate that transcript at all.
///
/// This is feature selection, and it is a separate question from which coordinates the
/// consequence terms are then computed over. Ensembl keeps the two apart:
/// `StructuralVariationOverlap::_close_to_feature` tests each entry of
/// `($vf, @{$vf->get_breakends})` against the transcript slice expanded by
/// `MAX_DISTANCE_FROM_TRANSCRIPT` (5000, `Utils/VariationEffect.pm:60`, the same value as
/// the default up/downstream distance), while every positional predicate afterwards reads
/// the local variation feature's span.
fn bnd_breakend_close_to_transcript(
    variant: &InputVariant,
    transcript: &Transcript,
    max_distance: u64,
) -> bool {
    let lo = transcript.start.saturating_sub(max_distance);
    let hi = transcript.end.saturating_add(max_distance);
    let near = |p: u64| p >= lo && p <= hi;

    // A bracket allele's breakend is one point, and it is the coordinate inside the
    // brackets. `StructuralVariationFeature::_parse_breakends` (`:1300-1316`) builds each
    // breakend from the parsed `$alt_chr`/`$alt_pos` alone:
    //
    //   my $slice = Bio::EnsEMBL::Slice->new_fast({
    //     seq_region_name => $alt_chr, start => $alt_pos, end => $alt_pos });
    //   push @$breakends, { string => $alt_string, ..., slice => $slice,
    //     chr => $slice->{seq_region_name}, start => $slice->{start}, end => $slice->{end} };
    //
    // so neither the local POS nor an `INFO/END` span end is ever the breakend of a paired bracket allele.
    if let Some(point) = paired_bnd_breakend_point(variant) {
        return near(point);
    }

    // Without a same-chromosome bracket coordinate there is no per-allele breakend to test.
    // A cross-chromosome mate is deliberately left on the span/POS tests below rather than
    // deselected: `_close_to_feature` rejects its bracket allele on
    // `_compare_seq_region_names`, and both engines annotate the cross-chromosome
    // class through the span/POS tests.
    //
    // A derived single breakend reaches here by construction, because `get_breakends`
    // returns `[]` for the `N.` form (`_parse_breakends` matches it on the
    // `^[\.]?([ACGTN]+)[\.]?$` arm and `next`s without pushing). Its single allele carries
    // no breakend at all, so `within_feature` falls back to `$bvfoa->base_variation_feature`
    // and the test is the whole span. Both spellings of its far end are checked.
    near(variant.start) || near(variant.sv_end.unwrap_or(variant.end))
}

/// The single coordinate Ensembl attaches to a paired BND's bracket allele, when that
/// coordinate is on the same chromosome as the transcript under test.
///
/// `within_feature` is called with `$match_seq_region_names = 1`, and
/// `_close_to_feature` opens with the same comparison, so a bracket allele whose
/// chromosome differs from the feature's is rejected outright rather than tested
/// positionally. Returning `None` in that case keeps both callers on their whole-span
/// test instead of silently deselecting cross-chromosome mates.
fn paired_bnd_breakend_point(variant: &InputVariant) -> Option<u64> {
    if variant.is_single_breakend {
        return None;
    }
    let same_chr = variant
        .mate_chr
        .as_deref()
        .is_some_and(|mc| mc == &*variant.chr);
    variant.mate_pos.filter(|_| same_chr)
}

/// Whether one of a BND's breakends lies within the transcript, which is the whole of
/// Ensembl's `feature_truncation` predicate for a breakend.
///
/// `Utils/VariationEffect.pm` has two arms and only the first can fire for a BND:
///
/// ```text
/// if(chromosome_breakpoint(@_)) {
///     return 1 if within_feature($bvfoa, $feat, $bvfo, $bvfoa->breakend, 1);
/// }
/// return 0 if $feat->isa('Bio::EnsEMBL::Transcript') and not within_cdna(@_);
/// return ( (partial_overlap_feature or complete_within_feature)
///          and (copy_number_loss(@_) or deletion(@_)) );
/// ```
///
/// `copy_number_loss` and `deletion` are both false for a `chromosome_breakpoint`, so the
/// second arm can never grant it to a BND. That leaves `within_feature` against the
/// allele's own breakend, with `$match_seq_region_names = 1` requiring the same
/// chromosome, and `within_feature` expands no slice.
///
/// The distinction from `bnd_breakend_close_to_transcript` is only the 5 kb expansion, so
/// this delegates rather than restating which coordinate is the breakend. Selection uses
/// the expanded form; `feature_truncation` uses this one.
/// VEP emits no `feature_truncation` for a mate one base before a transcript start, so the breakend is not the local POS.
pub(crate) fn bnd_breakend_within_transcript(
    variant: &InputVariant,
    transcript: &Transcript,
) -> bool {
    bnd_breakend_close_to_transcript(variant, transcript, 0)
}

pub(crate) fn overlaps_cds_exon(transcript: &Transcript, sv_start: u64, sv_end: u64) -> bool {
    let Some((cds_start, cds_end)) = crate::consequences::genomic_coding_bounds(transcript) else {
        return false;
    };

    transcript.exons.iter().any(|exon| {
        let coding_lo = exon.start.max(cds_start);
        let coding_hi = exon.end.min(cds_end);
        coding_lo <= coding_hi && overlap_bp(sv_start, sv_end, coding_lo, coding_hi) > 0
    })
}

/// Ensembl VEP's `partial_codon` for a structural span (`crate::mapper::partial_codon`, release/116
/// `Utils/VariationEffect.pm:1588-1613`). `translation_start` is the first `genomic2pep`
/// element in transcript order (`BaseTranscriptVariation.pm:365-380`; `Mapper.pm` reverses
/// the list on the reverse strand), so the base read is the span's transcript-5' end, its
/// start on the forward strand and its end on the reverse; when that base lies in a UTR, an
/// intron or outside the transcript the element is a Gap, `translation_start` is undefined
/// and the predicate is false. `stop_lost` opens with `return 0 if partial_codon(@_)`
/// (`:1240`) and its structural arm admits every `deletion`, `copy_number_loss` included,
/// so the guard covers `<DEL>` and `<CN0>` alike; the transcript's `cds_start_NF` and
/// `cds_end_NF` flags play no part in it.
pub(crate) fn perl_partial_codon(transcript: &Transcript, sv_start: u64, sv_end: u64) -> bool {
    let five_prime_base = match transcript.strand {
        Strand::Forward => sv_start,
        Strand::Reverse => sv_end,
    };
    let translation_start =
        match crate::mapper::map_genomic_to_transcript(five_prime_base, transcript, 0, 0) {
            Some(crate::mapper::TranscriptPosition::Coding { protein_pos, .. }) => {
                Some(protein_pos)
            }
            _ => None,
        };
    crate::mapper::partial_codon(transcript, translation_start)
}

/// Ensembl VEP's `coding` pre-predicate for a structural span (`_bvfo_preds`,
/// `BaseVariationFeatureOverlapAllele.pm`): the span overlaps the coding region and
/// `_overlapped_exons` is non-empty, the exon bounds stretched by 12 bases on a
/// transcript with a frameshift intron (`BaseTranscriptVariation.pm`). `stop_lost`,
/// `start_lost` and the other coding terms carry `include {coding => 1}`
/// (`Utils/Constants.pm`), so none of them is a candidate without it: a span inside
/// an intron is `non_coding` even where a codon window drawn on genomic
/// coordinates reaches it.
pub(crate) fn perl_coding_pre_predicate(
    transcript: &Transcript,
    sv_start: u64,
    sv_end: u64,
) -> bool {
    let Some((cds_start, cds_end)) = crate::consequences::genomic_coding_bounds(transcript) else {
        return false;
    };
    let lo = sv_start.min(sv_end);
    let hi = sv_start.max(sv_end);
    if overlap_bp(lo, hi, cds_start, cds_end) == 0 {
        return false;
    }
    let stretch = if transcript.facts().vefc_has_frameshift_intron {
        12
    } else {
        0
    };
    overlaps_any_exon(
        transcript,
        lo.saturating_sub(stretch),
        hi.saturating_add(stretch),
    )
}

/// The structural arm of `stop_lost` for a deletion-class span: whether the
/// span takes a genomic base of the stop codon that stands at the coding end
/// of `transcript` (`crate::coding::stop_codon_at_the_coding_end`). A whole
/// stop codon is read at the last three genomic coding positions, and one
/// that the last one or two coding bases begin at those bases alone. Where
/// no stop codon stands, by `cds_end_NF` or by the coding sequence, no span
/// loses one and the row keeps its other terms. Ensembl VEP holds the span
/// against the last three genomic coding positions of every transcript and
/// reads neither a flag nor a base (`Utils/VariationEffect.pm:1268-1280`).
///
/// The term carries `include {coding => 1}` ([`perl_coding_pre_predicate`]),
/// and `stop_lost` opens with `return 0 if partial_codon(@_)` (`:1240`,
/// [`perl_partial_codon`]). On a record that shows polyadenylation completes
/// the stop codon, the bases after the last whole codon are that codon's and
/// no incomplete terminal codon, so the guard is asked of every other
/// transcript alone.
pub(crate) fn structural_stop_lost(transcript: &Transcript, sv_start: u64, sv_end: u64) -> bool {
    use crate::coding::{stop_codon_at_the_coding_end, StopCodonAtTheCodingEnd};
    let (Some(cds_start), Some(cds_end)) =
        (transcript.coding_region_start, transcript.coding_region_end)
    else {
        return false;
    };
    let takes_one_of_the_last = |bases: u64| {
        let (lo, hi) = match transcript.strand {
            Strand::Forward => (cds_end.saturating_sub(bases - 1), cds_end),
            Strand::Reverse => (cds_start, cds_start + bases - 1),
        };
        sv_start <= hi && sv_end >= lo
    };
    // A stop codon has at most three bases at the coding end: the rule is
    // asked only of a span that reaches them.
    if !takes_one_of_the_last(3) {
        return false;
    }
    let (bases, completed) = match stop_codon_at_the_coding_end(transcript) {
        StopCodonAtTheCodingEnd::None => return false,
        StopCodonAtTheCodingEnd::Whole => (3, false),
        StopCodonAtTheCodingEnd::BegunByTheTail { bases } => (u64::from(bases), true),
    };
    takes_one_of_the_last(bases)
        && perl_coding_pre_predicate(transcript, sv_start, sv_end)
        && (completed || !perl_partial_codon(transcript, sv_start, sv_end))
}

/// The positional half of Ensembl VEP's `within_5_prime_utr` and `within_3_prime_utr`
/// (`Utils/VariationEffect.pm`) for a structural span, as (5' holds, 3' holds).
/// `_before_coding` is `overlap(start, end, transcript start, coding_region_start - 1)`
/// and `_after_coding` is `overlap(start, end, coding_region_end + 1, transcript end)`,
/// both in genomic coordinates; the strand names the UTR. On a transcript whose
/// coding region begins at its first base the `_before_coding` window is inverted
/// and holds only for a span that starts before the transcript, so a span starting
/// on that base carries no UTR term; `_after_coding` behaves the same at the last base.
fn perl_utr_sides(transcript: &Transcript, sv_start: u64, sv_end: u64) -> (bool, bool) {
    let Some((cds_start, cds_end)) = crate::consequences::genomic_coding_bounds(transcript) else {
        return (false, false);
    };
    if !overlaps_any_exon(transcript, sv_start, sv_end) {
        return (false, false);
    }
    let before_coding = sv_end >= transcript.start && sv_start < cds_start;
    let after_coding = sv_end > cds_end && sv_start <= transcript.end;
    match transcript.strand {
        Strand::Forward => (before_coding, after_coding),
        Strand::Reverse => (after_coding, before_coding),
    }
}

pub(crate) fn overlaps_five_prime_utr(transcript: &Transcript, sv_start: u64, sv_end: u64) -> bool {
    perl_utr_sides(transcript, sv_start, sv_end).0
}

pub(crate) fn overlaps_three_prime_utr(
    transcript: &Transcript,
    sv_start: u64,
    sv_end: u64,
) -> bool {
    perl_utr_sides(transcript, sv_start, sv_end).1
}

/// A BND with a same-chromosome span (a derived single breakend or a paired bracket
/// BND, of any span): full positional annotation via the deletion module, matching
/// Ensembl VEP's full StructuralVariationOverlap, which produces the region terms
/// over the whole span (coding_sequence_variant, intron_variant, the UTR terms).
fn calculate_small_bnd_single_breakend(
    variant: &InputVariant,
    transcript: &Arc<Transcript>,
    upstream_distance: u64,
    downstream_distance: u64,
) -> Option<TranscriptConsequence> {
    let mut tc = deletion::calculate(variant, transcript, upstream_distance, downstream_distance);

    if let Some(ref mut tc) = tc {
        // The deletion module adds `feature_truncation` for a record that names no
        // mate. Its `start_lost` stands: Ensembl VEP's structural arm of that term
        // tests no variant class (`Utils/VariationEffect.pm:886-896`).
        tc.consequences
            .retain(|c| variant.mate_id.is_some() || *c != Consequence::FeatureTruncation);

        // Ensembl builds one allele per entry of `($vf, @{$vf->get_breakends})`,
        // each with `-breakend => $_`, and `feature_truncation`'s only live arm for
        // a `chromosome_breakpoint` is `within_feature($bvfoa->breakend)`. For the
        // `$vf` entry (`N.`) the breakend is the whole feature, so an engulfing
        // span passes; for a bracket entry it is one coordinate, so an engulfing
        // span with both endpoints outside the transcript fails and Ensembl emits
        // the context term alone. An allele of a record that names no mate is built
        // without a breakend (`StructuralVariationOverlap.pm:64-85`), and ensembl-vep's
        // `OutputFactory.pm:2038` at release/116.3 reads `$vfoa->{breakend}->{string}` before
        // the terms are computed at `:2043`, autovivifying an empty breakend whose chromosome
        // matches no feature's, so the arm fails and Ensembl VEP 116.3 under
        // `--no_stats` writes the region terms alone (with statistics on,
        // `Stats.pm:241` computes the terms before that read, `within_feature` falls
        // back to the whole feature, and the row carries `feature_truncation`).
        let truncation_arm_passes = variant.mate_id.is_some()
            && (variant.is_single_breakend || bnd_breakend_within_transcript(variant, transcript));

        // Post-process: Ensembl VEP uses feature_truncation (not transcript_ablation) for
        // BND-format SVs.
        if tc.consequences.contains(&Consequence::TranscriptAblation) {
            tc.consequences
                .retain(|c| *c != Consequence::TranscriptAblation);
            if truncation_arm_passes {
                tc.consequences.push(Consequence::FeatureTruncation);
            }
            let has_context = tc.consequences.iter().any(|c| {
                matches!(
                    c,
                    Consequence::CodingTranscriptVariant
                        | Consequence::NonCodingTranscriptVariant
                        | Consequence::NmdTranscriptVariant
                        | Consequence::MatureMirnaVariant
                )
            });
            if !has_context {
                // Reached only when the variant engulfed the transcript (this block is
                // gated on transcript_ablation), so the complete-overlap rule applies.
                tc.consequences.extend(engulfed_transcript_context_terms(
                    transcript,
                    variant.start,
                    variant.end,
                ));
            }
            if tc.consequences.is_empty() {
                // `$cons = [$DEFAULT_OVERLAP_CONSEQUENCE] unless @$cons`
                // (`BaseVariationFeatureOverlapAllele.pm:285`): a bracket allele whose
                // breakend is outside an engulfed transcript that earns no context term.
                tc.consequences.push(Consequence::IntergenicVariant);
            }
            tc.consequences.sort_by_key(|c| c.rank());
        }
        // Ensembl VEP does not emit feature_truncation alongside mature_miRNA_variant.
        if tc.consequences.contains(&Consequence::MatureMirnaVariant)
            && tc.consequences.contains(&Consequence::FeatureTruncation)
        {
            tc.consequences
                .retain(|c| *c != Consequence::FeatureTruncation);
            tc.consequences.sort_by_key(|c| c.rank());
        }

        // Ensembl VEP emits feature_truncation for a BND-format SV that overlaps the
        // transcript body even on an intron-only overlap completely within it,
        // which the deletion module's exon-overlap requirement misses.
        let is_upstream_downstream_only = tc.consequences.iter().all(|c| {
            matches!(
                c,
                Consequence::UpstreamGeneVariant | Consequence::DownstreamGeneVariant
            )
        });
        // The same breakend condition as the ablation conversion above: without it
        // this push would undo the suppression there.
        if !tc.consequences.contains(&Consequence::FeatureTruncation)
            && !tc.consequences.contains(&Consequence::TranscriptAblation)
            && !is_upstream_downstream_only
            && !tc.consequences.contains(&Consequence::MatureMirnaVariant)
            && truncation_arm_passes
        {
            // The default term stands only on a row with no other.
            tc.consequences
                .retain(|c| *c != Consequence::IntergenicVariant);
            tc.consequences.push(Consequence::FeatureTruncation);
            tc.consequences.sort_by_key(|c| c.rank());
        }
        // A row the edits above leave without a term carries Ensembl VEP's default,
        // `$cons = [$DEFAULT_OVERLAP_CONSEQUENCE] unless @$cons`
        // (`BaseVariationFeatureOverlapAllele.pm:285`).
        if tc.consequences.is_empty() {
            tc.consequences.push(Consequence::IntergenicVariant);
        }
        // Every edit above changes the term list; VEP's IMPACT is the most severe
        // impact of the terms a row finally carries, so it is derived once here.
        tc.impact = most_severe_impact(&tc.consequences);
    }
    tc
}

/// The most severe impact among a row's consequence terms.
pub(crate) fn most_severe_impact(consequences: &[Consequence]) -> Impact {
    consequences
        .iter()
        .map(|c| c.impact())
        .min_by_key(|i| match i {
            Impact::HIGH => 0,
            Impact::MODERATE => 1,
            Impact::LOW => 2,
            Impact::MODIFIER => 3,
        })
        .unwrap_or(Impact::MODIFIER)
}

/// Ensembl VEP's `deletion` predicate (`Utils/VariationEffect.pm:192-216`): a
/// sequence variant whose alternate allele is empty or shorter than a non-empty
/// reference allele, or a structural variant of a deletion class: a `deletion`,
/// a mobile-element deletion, or a copy-number record carrying no record term
/// whose allele is `<CN0>` (ensembl-vep's `Parser.pm:705` reads a lone `<CN0>` as
/// a deletion). A copy-number record with a record term is
/// `copy_number_variation` whatever its alleles (`<CN0>` beside `<CN2>`), neither
/// a deletion nor a gain, since `class_SO_term` names the record and the cache
/// run has no supporting variants to read (`Utils/VariationEffect.pm:180-190`).
pub(crate) fn perl_deletion_class(variant: &InputVariant) -> bool {
    if variant.is_structural {
        return match variant.variant_class {
            VariantClass::StructuralDeletion | VariantClass::MobileElementDeletion => true,
            VariantClass::CopyNumberVariation => cnv::is_copy_number_loss(variant),
            _ => false,
        };
    }
    let reference = perl_allele(&variant.ref_allele);
    let alternate = perl_allele(variant.alt_allele());
    !reference.is_empty() && alternate.len() < reference.len()
}

/// Ensembl VEP's `copy_number_gain` predicate (`Utils/VariationEffect.pm:246-309`):
/// a `duplication`, a `tandem_duplication` or a `tandem_repeat` record, a
/// copy-number record carrying no record term whose allele is `<CN2>`
/// (ensembl-vep's `Parser.pm:706`), or a sequence variant whose alternate allele
/// is its reference allele repeated two or more times (`tandem_repeat`,
/// `Utils/VariationEffect.pm:282-298`). An insertion is not a gain
/// (`Utils/VariationEffect.pm:218-244` is a predicate of its own).
#[doc(hidden)]
pub fn perl_gain_class(variant: &InputVariant) -> bool {
    if variant.is_structural {
        return match variant.variant_class {
            VariantClass::Duplication
            | VariantClass::TandemDuplication
            | VariantClass::TandemRepeat => true,
            VariantClass::CopyNumberVariation => cnv::is_copy_number_gain(variant),
            _ => false,
        };
    }
    let reference = perl_allele(&variant.ref_allele);
    let alternate = perl_allele(variant.alt_allele());
    !reference.is_empty()
        && alternate.len() > reference.len()
        && alternate.len().is_multiple_of(reference.len())
        && alternate
            .chunks(reference.len())
            .all(|copy| copy == reference)
}

/// An allele as `_get_alleles` hands it to the predicates
/// (`Utils/VariationEffect.pm:845-846`): `-` is the empty allele.
fn perl_allele(allele: &[u8]) -> &[u8] {
    if allele == b"-" {
        b""
    } else {
        allele
    }
}

/// The row of a symbolic `<CNV:TR>` allele that states a loss
/// (`InputVariant::states_a_loss`): `feature_truncation`, SO:0001906, the reduction
/// of a feature, stands where the gain reading wrote `feature_elongation`,
/// SO:0001907, its extension. Both terms carry the impact HIGH and neighbouring
/// ranks (Utils/Constants.pm:803-834), so the impact and the order of the row's
/// terms stand, and every other term is the one the run's span gives.
fn name_the_stated_loss(row: &mut TranscriptConsequence) {
    for term in &mut row.consequences {
        if *term == Consequence::FeatureElongation {
            *term = Consequence::FeatureTruncation;
        }
    }
}

/// The row of a symbolic `<CNV:TR>` allele marked exactly as long as its run
/// (`InputVariant::states_the_run_length`): `feature_elongation`, SO:0001907, the
/// extension of a feature (Utils/Constants.pm:803-816), leaves the row, whose
/// impact is that of its first term by rank (OutputFactory.pm:2043-2050). Every
/// other term is the one the run's span gives, and one is always left: a span that
/// takes `feature_elongation` lies in the cDNA, where `insertion::calculate` names
/// a coding, UTR, exon or context term as well.
fn name_no_length_term(row: &mut TranscriptConsequence) {
    row.consequences
        .retain(|term| *term != Consequence::FeatureElongation);
    row.impact = row
        .consequences
        .first()
        .map(|term| term.impact())
        .unwrap_or(Impact::MODIFIER);
}

/// Calculate consequences for a structural variant against a transcript.
///
/// Returns `None` when the variant does not overlap the transcript region, for a
/// reference-confidence block (annotated against no feature) and for a
/// non-structural variant class.
pub fn calculate_sv_consequences(
    variant: &InputVariant,
    transcript: &Arc<Transcript>,
    upstream_distance: u64,
    downstream_distance: u64,
) -> Option<TranscriptConsequence> {
    // The pair `start = POS + 1, end = POS` of a record whose SVLEN is 0 or not a
    // number, or whose END is its POS: Ensembl VEP's positional predicates read it as the
    // flanks of a sequence insertion for every class, and `feature_elongation` holds only
    // for a duplication or an insertion (`Utils/VariationEffect.pm:337-347`,
    // `copy_number_gain(@_) or insertion(@_)`), so Ensembl VEP 116.3 writes
    // `feature_elongation,coding_sequence_variant` for `<DUP>` and `<INS:ME:ALU>` with
    // `SVLEN=0` inside a coding exon and `coding_sequence_variant` alone for `<INV>`,
    // `<CNV>` and a mate-less `<BND>`. The insertion classes read the pair in
    // `insertion::calculate` and a tandem repeat in its arm below; a paired breakend
    // keeps the breakend module, whose `feature_truncation` reads the allele's breakend
    // (`Utils/VariationEffect.pm:357-358`), and a reference block is annotated against
    // no feature.
    let sv_end = variant.sv_end.unwrap_or(variant.end);
    let pair_class = variant.start == sv_end.saturating_add(1)
        && !matches!(
            variant.variant_class,
            VariantClass::StructuralInsertion
                | VariantClass::MobileElementInsertion
                | VariantClass::TandemRepeat
                | VariantClass::ReferenceBlock
        )
        && (variant.variant_class != VariantClass::Translocation || variant.mate_id.is_none());
    if pair_class {
        let mut tc = insertion::calculate_insertion_pair(
            variant.start,
            sv_end,
            transcript,
            upstream_distance,
            downstream_distance,
        )?;
        let elongates = matches!(
            variant.variant_class,
            VariantClass::Duplication | VariantClass::TandemDuplication
        ) || (variant.variant_class == VariantClass::CopyNumberVariation
            && cnv::is_copy_number_gain(variant));
        if !elongates && tc.consequences.contains(&Consequence::FeatureElongation) {
            tc.consequences
                .retain(|c| *c != Consequence::FeatureElongation);
            if tc.consequences.is_empty() {
                tc.consequences.push(Consequence::IntergenicVariant);
            }
            tc.impact = most_severe_impact(&tc.consequences);
        }
        return Some(tc);
    }
    match variant.variant_class {
        VariantClass::StructuralDeletion => {
            deletion::calculate(variant, transcript, upstream_distance, downstream_distance)
        }
        VariantClass::StructuralInsertion => {
            insertion::calculate(variant, transcript, upstream_distance, downstream_distance)
        }
        VariantClass::Duplication | VariantClass::TandemDuplication => {
            duplication::calculate(variant, transcript, upstream_distance, downstream_distance)
        }
        VariantClass::Inversion => {
            inversion::calculate(variant, transcript, upstream_distance, downstream_distance)
        }
        VariantClass::Translocation => {
            // Any BND carrying a span needs span-based annotation, because that is what
            // Ensembl VEP evaluates. `StructuralVariationOverlap::new` builds one allele
            // per entry of `($vf, @{$vf->get_breakends})`, but every positional predicate
            // then takes `$bvf = $bvfoa->base_variation_feature`, the local variation
            // feature, so `non_coding_exon_variant` tests
            // `overlap($bvf->{start}, $bvf->{end}, exon)` over the whole span for every
            // allele. Only `feature_truncation` consults the per-allele breakend. A
            // bracket-notation paired BND has `is_single_breakend = false`
            // (`vcf_parser.rs`) and must still enter here, or its mid-span
            // transcripts would be annotated by nothing and its mate-side ones only
            // at the mate point by `runner.rs::append_bnd_mate_consequences`.
            //
            // An inter-chromosomal mate leaves `end == start`, so it does not enter here
            // and keeps point evaluation, which is also what Ensembl does: both
            // `_close_to_feature` and `within_feature` require matching chromosome names.
            // Feature selection differs between the two BND shapes. A derived single
            // breakend (symbolic `<BND>` with `SVLEN`) has one breakend and a genuine
            // interval, so every transcript the interval covers is selected. A paired
            // bracket BND has two breakends and no deleted interval between them, so
            // Ensembl selects only transcripts a breakend is close to; the span still
            // governs the terms.
            //
            // Ensembl's `--max_sv_size` decides whether an SV is annotated at all, never
            // which terms it gets: `coding_transcript_variant` requires
            // `complete_overlap_feature` (`Utils/VariationEffect.pm:491-493`) at any span,
            // and a partially covered transcript takes the region predicates over the
            // span, so one path serves every span.
            if variant.end > variant.start
                && (variant.mate_id.is_none()
                    || variant.is_single_breakend
                    || bnd_breakend_close_to_transcript(
                        variant,
                        transcript,
                        upstream_distance.max(downstream_distance),
                    ))
            {
                calculate_small_bnd_single_breakend(
                    variant,
                    transcript,
                    upstream_distance,
                    downstream_distance,
                )
            } else {
                breakend::calculate(variant, transcript, upstream_distance, downstream_distance)
            }
        }
        VariantClass::CopyNumberVariation => {
            cnv::calculate(variant, transcript, upstream_distance, downstream_distance)
        }
        VariantClass::MobileElementInsertion => {
            insertion::calculate(variant, transcript, upstream_distance, downstream_distance)
        }
        VariantClass::MobileElementDeletion => {
            deletion::calculate(variant, transcript, upstream_distance, downstream_distance)
        }
        // Ensembl VEP has no `%SO_TERMS` entry for the types of this class (`<CPX>` among them): it
        // marks a VCF record of such a type `vep_skip` (ensembl-vep's Parser/VCF.pm:477-481, 575)
        // and drops the marked record unless `--dont_skip`
        // (ensembl-vep's Parser.pm:189-191, 821-825), under which it loads no cache region for that
        // record (ensembl-vep's AnnotationSource.pm:238), while an Ensembl-format record of such a
        // type is not marked for its type and is annotated under its word
        // (ensembl-vep's Parser/VEP_input.pm:137). vep-rs annotates both with the copy-number
        // path's terms, overlap-only for the marked record (`docs/divergences/defect-c.md`).
        VariantClass::ComplexStructural => {
            cnv::calculate(variant, transcript, upstream_distance, downstream_distance)
        }
        // A `<CNV:TR>` record read without a reference sequence stays Ensembl VEP's
        // symbolic tandem repeat, which Ensembl VEP reads as a copy-number gain whatever
        // its repeat counts (`copy_number_gain` includes `tandem_repeat`,
        // Utils/VariationEffect.pm:246-256): `feature_elongation` over the run and
        // `transcript_amplification` when the run contains the transcript, every
        // positional term read on the run's own span (`:126-178`). With a reference
        // sequence the reader expands the record to explicit alleles
        // (`vcf_parser::tandem_repeat_record`), so only a record that expansion leaves
        // symbolic reaches here. An allele whose record states fewer bases than the
        // run names `feature_truncation` in the place of `feature_elongation`, and one
        // marked exactly as long as the run (`InputVariant::states_the_run_length`)
        // names neither, the documented difference `cnv_tr_symbolic_loss_named_a_gain`.
        VariantClass::TandemRepeat => {
            let mut row =
                insertion::calculate(variant, transcript, upstream_distance, downstream_distance)?;
            if variant.states_a_loss {
                name_the_stated_loss(&mut row);
            } else if variant.states_the_run_length {
                name_no_length_term(&mut row);
            }
            Some(row)
        }
        // A reference-confidence block is annotated against no feature; the record's
        // one row is the intergenic fallback.
        VariantClass::ReferenceBlock => None,
        // Non-structural variants should never reach here.
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeSet;
    use vep_core::transcript::{
        Attribute, ExonCoordMapper, MapperPair, TranscriptMapper, TranscriptVEFC,
    };
    use vep_core::variant::InputVariant;

    /// [`super::calculate_sv_consequences`] on a transcript the test owns: the row shares a copy of
    /// it, as the index shares its handle.
    fn calculate_sv_consequences(
        variant: &InputVariant,
        transcript: &Transcript,
        upstream_distance: u64,
        downstream_distance: u64,
    ) -> Option<TranscriptConsequence> {
        super::calculate_sv_consequences(
            variant,
            &Arc::new(transcript.clone()),
            upstream_distance,
            downstream_distance,
        )
    }

    /// Helper: build a minimal structural variant for testing dispatch.
    fn make_sv(variant_class: VariantClass, sv_end: Option<u64>) -> InputVariant {
        let mut v = InputVariant::new(
            "21".into(),
            25_000_000,
            25_006_000,
            b"N".to_vec(),
            b"-".to_vec(),
        );
        v.variant_class = variant_class;
        v.is_structural = true;
        v.sv_end = sv_end;
        v
    }

    #[test]
    fn test_dispatch_structural_deletion() {
        let v = make_sv(VariantClass::StructuralDeletion, Some(25_100_000));
        let tx = crate::test_helpers::make_test_transcript();
        let result = calculate_sv_consequences(&v, &tx, 5000, 5000);
        assert!(
            result.is_some(),
            "Deletion overlapping transcript should produce consequences"
        );
    }

    #[test]
    fn test_dispatch_structural_insertion() {
        let v = make_sv(VariantClass::StructuralInsertion, Some(25_000_500));
        let tx = crate::test_helpers::make_test_transcript();
        let result = calculate_sv_consequences(&v, &tx, 5000, 5000);
        assert!(
            result.is_some(),
            "Insertion within transcript should produce consequences"
        );
    }

    #[test]
    fn test_dispatch_duplication() {
        let v = make_sv(VariantClass::Duplication, Some(25_200_000));
        let tx = crate::test_helpers::make_test_transcript();
        let result = calculate_sv_consequences(&v, &tx, 5000, 5000);
        assert!(
            result.is_some(),
            "Duplication overlapping transcript should produce consequences"
        );
    }

    #[test]
    fn test_dispatch_tandem_duplication() {
        let v = make_sv(VariantClass::TandemDuplication, Some(25_200_000));
        let tx = crate::test_helpers::make_test_transcript();
        let result = calculate_sv_consequences(&v, &tx, 5000, 5000);
        assert!(
            result.is_some(),
            "Tandem dup overlapping transcript should produce consequences"
        );
    }

    #[test]
    fn test_dispatch_inversion() {
        let v = make_sv(VariantClass::Inversion, Some(25_200_000));
        let tx = crate::test_helpers::make_test_transcript();
        let result = calculate_sv_consequences(&v, &tx, 5000, 5000);
        assert!(
            result.is_some(),
            "Inversion overlapping transcript should produce consequences"
        );
    }

    #[test]
    fn test_dispatch_translocation() {
        let v = make_sv(VariantClass::Translocation, None);
        let tx = crate::test_helpers::make_test_transcript();
        let result = calculate_sv_consequences(&v, &tx, 5000, 5000);
        assert!(
            result.is_some(),
            "BND at transcript start should produce consequences"
        );
    }

    /// `--distance 18446744073709551615` reaches every class: the window past the
    /// transcript's end saturates instead of overflowing, so a record far past the
    /// transcript is within the window.
    #[test]
    fn a_distance_of_u64_max_saturates_the_window_in_every_class() {
        let tx = crate::test_helpers::make_test_transcript();
        let far = 4_000_000_000;
        for class in [
            VariantClass::StructuralDeletion,
            VariantClass::StructuralInsertion,
            VariantClass::Duplication,
            VariantClass::Inversion,
            VariantClass::CopyNumberVariation,
        ] {
            let mut v = make_sv(class, Some(far + 10));
            v.start = far;
            v.end = far + 10;
            let result = calculate_sv_consequences(&v, &tx, u64::MAX, u64::MAX);
            assert!(result.is_some(), "{class:?} far past the transcript");
        }
        let mut point = make_sv(VariantClass::Translocation, None);
        point.start = far;
        point.end = far;
        point.is_single_breakend = true;
        assert!(calculate_sv_consequences(&point, &tx, u64::MAX, u64::MAX).is_some());
        let paired = make_paired_bnd(far, far, far + 1_000);
        assert!(calculate_sv_consequences(&paired, &tx, u64::MAX, u64::MAX).is_some());
    }

    #[test]
    fn test_dispatch_cnv() {
        let v = make_sv(VariantClass::CopyNumberVariation, Some(25_200_000));
        let tx = crate::test_helpers::make_test_transcript();
        let result = calculate_sv_consequences(&v, &tx, 5000, 5000);
        assert!(
            result.is_some(),
            "CNV overlapping transcript should produce consequences"
        );
    }

    #[test]
    fn test_dispatch_mobile_element_insertion() {
        let v = make_sv(VariantClass::MobileElementInsertion, Some(25_000_500));
        let tx = crate::test_helpers::make_test_transcript();
        let result = calculate_sv_consequences(&v, &tx, 5000, 5000);
        assert!(
            result.is_some(),
            "ME insertion within transcript should produce consequences"
        );
    }

    #[test]
    fn test_dispatch_mobile_element_deletion() {
        let v = make_sv(VariantClass::MobileElementDeletion, Some(25_200_000));
        let tx = crate::test_helpers::make_test_transcript();
        let result = calculate_sv_consequences(&v, &tx, 5000, 5000);
        assert!(
            result.is_some(),
            "ME deletion overlapping transcript should produce consequences"
        );
    }

    #[test]
    fn test_dispatch_complex_structural() {
        // Ensembl VEP marks a `<CPX>` VCF record `vep_skip` and drops it unless `--dont_skip`
        // (ensembl-vep's Parser/VCF.pm:477-481, 575 and Parser.pm:189-191). vep-rs annotates the
        // record through the copy-number path, with overlap-only terms.
        let v = make_sv(VariantClass::ComplexStructural, Some(25_002_100));
        let tx = crate::test_helpers::make_test_transcript();
        let result = calculate_sv_consequences(&v, &tx, 5000, 5000);
        assert!(
            result.is_some(),
            "Complex SV (<CPX>) should produce consequences (vep-rs annotates the record)"
        );
    }

    #[test]
    fn test_dispatch_tandem_repeat() {
        let v = make_sv(VariantClass::TandemRepeat, Some(25_000_500));
        let tx = crate::test_helpers::make_test_transcript();
        let result = calculate_sv_consequences(&v, &tx, 5000, 5000);
        assert!(
            result.is_some(),
            "Tandem repeat within transcript should produce consequences"
        );
    }

    /// A `<CNV:TR>` whose reference run spans `start..=end`, read without a reference
    /// sequence.
    fn make_tandem_repeat_run(start: u64, end: u64) -> InputVariant {
        let mut v = InputVariant::new("21".into(), start, end, b"N".to_vec(), b"<CNV:TR>".to_vec());
        v.variant_class = VariantClass::TandemRepeat;
        v.is_structural = true;
        v.sv_end = Some(end);
        v
    }

    /// The row's terms as a set, so an expectation lists them in any order.
    fn terms(tc: &TranscriptConsequence) -> BTreeSet<Consequence> {
        tc.consequences.iter().copied().collect()
    }

    /// A `<CNV:TR>` read without a reference sequence is Ensembl VEP's symbolic tandem
    /// repeat whatever its repeat counts, a copy-number gain read over the run
    /// (`copy_number_gain` includes `tandem_repeat`, Utils/VariationEffect.pm:246-256,
    /// its positional terms on the record's own span, `:126-178`): Ensembl VEP 116.3
    /// without a FASTA writes `feature_elongation,coding_sequence_variant` for
    /// `21 13620283 x G <CNV:TR>` whether INFO says `RUC=4`, `RUC=2` or `RUC=3`, and
    /// `coding_sequence_variant,5_prime_UTR_variant` for a 300-base gain crossing a
    /// transcript's edge, never an upstream term. So, for an allele marked neither as
    /// stating a loss nor as long as its run, a run inside the second exon's coding
    /// sequence reads `coding_sequence_variant` with `feature_elongation`, and the
    /// 300-base run 25_000_101-25_000_400, opening in the first exon and ending 100
    /// bases into the first intron, reads the exon, the intron and the elongation
    /// together.
    #[test]
    fn tandem_repeat_without_a_reference_sequence_is_the_symbolic_gain_over_the_run() {
        let tx = crate::test_helpers::make_test_transcript();
        let in_cds = calculate_sv_consequences(
            &make_tandem_repeat_run(25_002_100, 25_002_109),
            &tx,
            5000,
            5000,
        )
        .expect("the run lies in the second exon");
        assert_eq!(
            terms(&in_cds),
            BTreeSet::from([
                Consequence::CodingSequenceVariant,
                Consequence::FeatureElongation
            ])
        );
        let crossing = calculate_sv_consequences(
            &make_tandem_repeat_run(25_000_101, 25_000_400),
            &tx,
            5000,
            5000,
        )
        .expect("the run lies in the transcript");
        assert_eq!(
            terms(&crossing),
            BTreeSet::from([
                Consequence::CodingSequenceVariant,
                Consequence::FeatureElongation,
                Consequence::IntronVariant
            ])
        );
    }

    /// An allele marked as stating a loss names `feature_truncation` at the place
    /// where the gain reading names `feature_elongation`, with every other term of
    /// the run and the impact as the gain reading has them; a run inside an intron
    /// names no direction term under either reading.
    #[test]
    fn a_tandem_repeat_allele_that_states_a_loss_names_a_truncation_over_the_run() {
        let tx = crate::test_helpers::make_test_transcript();
        for (start, end) in [
            (25_002_100, 25_002_109),
            (25_000_101, 25_000_400),
            (25_000_600, 25_000_609),
        ] {
            let gain = make_tandem_repeat_run(start, end);
            let mut loss = gain.clone();
            loss.states_a_loss = true;
            let gain = calculate_sv_consequences(&gain, &tx, 5000, 5000).expect("the gain's row");
            let loss = calculate_sv_consequences(&loss, &tx, 5000, 5000).expect("the loss's row");
            let renamed: Vec<Consequence> = gain
                .consequences
                .iter()
                .map(|term| match term {
                    Consequence::FeatureElongation => Consequence::FeatureTruncation,
                    other => *other,
                })
                .collect();
            assert_eq!(loss.consequences.to_vec(), renamed, "{start}-{end}");
            assert_eq!(loss.impact, gain.impact, "{start}-{end}");
        }
        let mut in_cds = make_tandem_repeat_run(25_002_100, 25_002_109);
        in_cds.states_a_loss = true;
        let in_cds = calculate_sv_consequences(&in_cds, &tx, 5000, 5000).expect("the row");
        assert_eq!(
            terms(&in_cds),
            BTreeSet::from([
                Consequence::CodingSequenceVariant,
                Consequence::FeatureTruncation
            ])
        );
        assert_eq!(in_cds.impact, Impact::HIGH);
    }

    /// An allele marked as long as its run names no `feature_elongation`: a run inside
    /// the second exon's coding sequence reads `coding_sequence_variant` alone with the
    /// impact MODIFIER, and a row with further terms keeps them in rank order with the
    /// impact of the first, HIGH where `start_lost` stands. A row the gain reading gives
    /// no `feature_elongation` (a run inside an intron, past the transcript's end or
    /// around the whole transcript) is the same under the mark, and an allele without
    /// the mark keeps the gain term.
    #[test]
    fn a_tandem_repeat_allele_as_long_as_its_run_names_no_length_term() {
        let row = |tx: &Transcript, start: u64, end: u64, marked: bool| {
            let mut run = make_tandem_repeat_run(start, end);
            run.states_the_run_length = marked;
            calculate_sv_consequences(&run, tx, 5000, 5000).expect("the run's row")
        };
        let tx = crate::test_helpers::make_test_transcript();
        let in_cds = row(&tx, 25_002_100, 25_002_109, true);
        assert_eq!(
            in_cds.consequences.to_vec(),
            [Consequence::CodingSequenceVariant]
        );
        assert_eq!(in_cds.impact, Impact::MODIFIER);
        let unmarked = row(&tx, 25_002_100, 25_002_109, false);
        assert_eq!(
            unmarked.consequences.to_vec(),
            [
                Consequence::FeatureElongation,
                Consequence::CodingSequenceVariant
            ]
        );
        assert_eq!(unmarked.impact, Impact::HIGH);
        // The first exon into the first intron.
        let crossing = row(&tx, 25_000_101, 25_000_400, true);
        assert_eq!(
            crossing.consequences.to_vec(),
            [
                Consequence::CodingSequenceVariant,
                Consequence::IntronVariant
            ]
        );
        assert_eq!(crossing.impact, Impact::MODIFIER);
        // The 5' UTR into the coding sequence, over the start codon.
        let over_the_start = row(&tx, 25_000_040, 25_000_060, true);
        assert_eq!(
            over_the_start.consequences.to_vec(),
            [
                Consequence::StartLost,
                Consequence::CodingSequenceVariant,
                Consequence::FivePrimeUtrVariant
            ]
        );
        assert_eq!(over_the_start.impact, Impact::HIGH);
        // An exon of a transcript without a translation.
        let mut non_coding = crate::test_helpers::make_test_transcript();
        non_coding.biotype = "lncRNA".into();
        non_coding.coding_region_start = None;
        non_coding.coding_region_end = None;
        non_coding.translation = None;
        non_coding.cdna_coding_start = None;
        non_coding.cdna_coding_end = None;
        let in_exon = row(&non_coding, 25_002_100, 25_002_109, true);
        assert_eq!(
            in_exon.consequences.to_vec(),
            [Consequence::NonCodingTranscriptExonVariant]
        );
        assert_eq!(in_exon.impact, Impact::MODIFIER);
        // Each run with whether the gain reading names `feature_elongation` on it: the
        // coding exon, the exon into the intron, the start codon, the 3' UTR, an
        // intron, the downstream flank and the whole transcript.
        for (start, end, elongates) in [
            (25_002_100, 25_002_109, true),
            (25_000_101, 25_000_400, true),
            (25_000_040, 25_000_060, true),
            (25_005_000, 25_005_009, true),
            (25_000_600, 25_000_609, false),
            (25_007_000, 25_007_009, false),
            (24_999_000, 25_007_000, false),
        ] {
            for tx in [&tx, &non_coding] {
                let gain = row(tx, start, end, false);
                let same = row(tx, start, end, true);
                assert_eq!(
                    gain.consequences.contains(&Consequence::FeatureElongation),
                    elongates,
                    "{start}-{end}"
                );
                let left: Vec<Consequence> = gain
                    .consequences
                    .iter()
                    .copied()
                    .filter(|term| *term != Consequence::FeatureElongation)
                    .collect();
                assert_eq!(same.consequences.to_vec(), left, "{start}-{end}");
                assert_eq!(
                    Some(same.impact),
                    left.first().map(|term| term.impact()),
                    "{start}-{end}"
                );
                assert_eq!(same.distance, gain.distance, "{start}-{end}");
            }
        }
    }

    /// A symbolic tandem repeat's DISTANCE is the run's: Ensembl VEP 116.3 writes
    /// `21 30430409 x N <CNV:TR>` with `END=30430417;SVLEN=8;RUS=CT;RUC=3` as
    /// `21:30430410-30430417 tandem_repeat ENST00000390690 upstream_gene_variant
    /// DISTANCE=4484`, 30430410 - 30425926, the smallest of the four gaps between the run
    /// and the transcript (BaseTranscriptVariation.pm:582-605). Here a ten-base run
    /// 1,000 bases past the transcript's end is `downstream_gene_variant` at 1,000, and a
    /// run opening exactly 5,000 bases past it is still inside the flank.
    #[test]
    fn tandem_repeat_measures_distance_from_the_run() {
        let tx = crate::test_helpers::make_test_transcript();
        let near = calculate_sv_consequences(
            &make_tandem_repeat_run(25_007_000, 25_007_009),
            &tx,
            5000,
            5000,
        )
        .expect("the run lies within the downstream flank");
        assert_eq!(
            terms(&near),
            BTreeSet::from([Consequence::DownstreamGeneVariant])
        );
        assert_eq!(near.distance, Some(1000));
        let at_the_flank = calculate_sv_consequences(
            &make_tandem_repeat_run(25_011_000, 25_011_009),
            &tx,
            5000,
            5000,
        )
        .expect("the run opens 5,000 bases past the transcript");
        assert_eq!(at_the_flank.distance, Some(5000));
    }

    #[test]
    fn test_noncoding_del_keeps_specific_terms() {
        // Non-coding structural deletion that extends beyond the transcript should
        // get feature_truncation + specific sub-terms. The non-coding normalization
        // only applies to BND-derived paths, not direct deletions.
        // Note: A deletion that fully spans the transcript produces transcript_ablation,
        // not feature_truncation. Use a partial-spanning DEL (extends_beyond case).
        let mut tx = crate::test_helpers::make_test_transcript();
        tx.biotype = "lncRNA".into();
        tx.coding_region_start = None;
        tx.coding_region_end = None;
        tx.translation = None;
        tx.cdna_coding_start = None;
        tx.cdna_coding_end = None;

        // DEL from before transcript start to mid-intron1 (extends beyond, not ablation)
        let mut v = InputVariant::new(
            "21".into(),
            24_999_000,
            25_001_500,
            b"N".to_vec(),
            b"-".to_vec(),
        );
        v.variant_class = VariantClass::StructuralDeletion;
        v.is_structural = true;
        v.sv_end = Some(25_001_500);

        let result = calculate_sv_consequences(&v, &tx, 5000, 5000);
        assert!(result.is_some());
        let tc = result.unwrap();
        // Direct deletion: Ensembl VEP uses specific sub-terms.
        assert!(
            tc.consequences.contains(&Consequence::FeatureTruncation),
            "Should have feature_truncation, got: {:?}",
            tc.consequences
        );
    }

    #[test]
    fn test_non_structural_returns_none() {
        let mut v = InputVariant::new(
            "21".into(),
            25_000_100,
            25_000_100,
            b"A".to_vec(),
            b"G".to_vec(),
        );
        // Force it through the SV path even though it is an SNV: it hits the _ => None arm
        v.variant_class = VariantClass::Snv;
        let tx = crate::test_helpers::make_test_transcript();
        let result = calculate_sv_consequences(&v, &tx, 5000, 5000);
        assert!(
            result.is_none(),
            "Non-structural variant should return None from SV dispatch"
        );
    }

    /// Build a non-coding miRNA transcript for testing is_mature_mirna_sv.
    ///
    /// Single exon: genomic 1000-1100, cDNA 1-101.
    /// miRNA attribute "50-70" = cDNA positions 50-70 → genomic 1049-1069 (forward strand).
    fn make_mirna_transcript() -> Transcript {
        use std::sync::Arc;
        use vep_core::transcript::Exon;

        let exons = vec![Exon {
            start: 1000,
            end: 1100,
            rank: 1,
            phase: -1,
            end_phase: -1,
        }];

        let mapper_pairs = vec![MapperPair {
            from_start: 1,
            from_end: 101,
            to_start: 1000,
            to_end: 1100,
            ori: 1,
        }];

        let mut vefc = TranscriptVEFC::default();
        vefc.spliced_seq = None;
        vefc.codon_table = 1;
        vefc.five_prime_utr = None;
        vefc.three_prime_utr = None;
        vefc.translateable_seq = None;
        vefc.peptide = None;
        vefc.introns = vec![];
        vefc.sorted_exons = exons.clone();
        vefc.mapper = Some(TranscriptMapper {
            start_phase: 0,
            cdna_coding_start: 0,
            cdna_coding_end: 0,
            exon_coord_mapper: ExonCoordMapper::new(mapper_pairs),
        });
        vefc.protein_features = vec![];
        vefc.protein_function_predictions = None;
        vefc.seq_edits = vec![];

        let mut transcript = Transcript::default();
        transcript.stable_id = "ENST_MIRNA_001".into();
        transcript.version = Some(1);
        transcript.db_id = None;
        transcript.gene_stable_id = "ENSG_MIRNA_001".into();
        transcript.gene_version = None;
        transcript.chr = "21".into();
        transcript.start = 1000;
        transcript.end = 1100;
        transcript.strand = Strand::Forward;
        transcript.biotype = "miRNA".into();
        transcript.source = "Ensembl".into();
        transcript.gene_symbol = Some("MIR21".into());
        transcript.gene_symbol_source = Some("HGNC".into());
        transcript.gene_symbol_id = None;
        transcript.hgnc_id = None;
        transcript.gene_phenotype = None;
        transcript.canonical = false;
        transcript.mane_select = None;
        transcript.mane_plus_clinical = None;
        transcript.tsl = None;
        transcript.appris = None;
        transcript.ccds = None;
        transcript.protein_id = None;
        transcript.refseq = None;
        transcript.swissprot = None;
        transcript.trembl = None;
        transcript.uniparc = None;
        transcript.uniprot_isoform = None;
        transcript.exons = exons;
        transcript.exon_ids = None;
        transcript.introns = vec![];
        transcript.cdna_coding_start = None;
        transcript.cdna_coding_end = None;
        transcript.coding_region_start = None;
        transcript.coding_region_end = None;
        transcript.translation_start = None;
        transcript.translation_end = None;
        transcript.translation = None;
        transcript.cdna_sequence = None;
        transcript.protein_sequence = None;
        transcript.flags = Arc::from([]);
        transcript.gencode_basic = false;
        transcript.gencode_primary = false;
        transcript.attributes = vec![Attribute {
            code: "miRNA".into(),
            value: "50-70".into(),
        }];
        transcript.vefc = Some(vefc);
        transcript.source_cache = None;
        transcript.bam_edit_status = None;
        transcript.circular_length = None;
        transcript.region_files = None;
        transcript.derived = Default::default();
        transcript.id_rank = 0;
        transcript
    }

    #[test]
    fn test_is_mature_mirna_sv_with_overlap() {
        let tx = make_mirna_transcript();
        // miRNA attribute "50-70" → cDNA 50-70 → genomic 1049-1069 (forward strand).
        // SV 1050-1060 overlaps the mature region.
        assert!(
            is_mature_mirna_sv(&tx, 1050, 1060),
            "SV overlapping mature miRNA region should return true"
        );
    }

    #[test]
    fn test_is_mature_mirna_sv_no_overlap() {
        let tx = make_mirna_transcript();
        // miRNA attribute "50-70" → genomic 1049-1069.
        // SV 1000-1040 is entirely before the mature region.
        assert!(
            !is_mature_mirna_sv(&tx, 1000, 1040),
            "SV not overlapping mature miRNA region should return false"
        );
    }

    #[test]
    fn test_is_mature_mirna_sv_wrong_biotype() {
        let mut tx = make_mirna_transcript();
        tx.biotype = "lncRNA".into();
        // Even with miRNA attribute, non-miRNA biotype should return false.
        assert!(
            !is_mature_mirna_sv(&tx, 1050, 1060),
            "Non-miRNA biotype should return false"
        );
    }

    #[test]
    fn test_parse_mirna_cdna_range() {
        assert_eq!(parse_mirna_cdna_range("50-70"), Some((50, 70)));
        assert_eq!(parse_mirna_cdna_range("  50-70 "), Some((50, 70)));
        assert_eq!(parse_mirna_cdna_range("abc"), None);
        assert_eq!(parse_mirna_cdna_range(""), None);
    }

    /// Helper: build a derived single-breakend variant for testing.
    /// Giant BND: span above VEP's default `--max_sv_size`, which decides nothing
    /// about the terms here.
    fn make_giant_derived_sb(start: u64, sv_end: u64) -> InputVariant {
        let mut v = InputVariant::new("21".into(), start, sv_end, b"N".to_vec(), b"-".to_vec());
        v.variant_class = VariantClass::Translocation;
        v.is_structural = true;
        v.is_single_breakend = true;
        v.sv_end = Some(sv_end);
        v.mate_id = Some("mate_001".into());
        v
    }

    /// A `<BND>` with a SVLEN span and no mate is one single breakend evaluated over
    /// its span with no `feature_truncation`: its allele is built without a breakend,
    /// and the empty one ensembl-vep's `OutputFactory.pm:2038` at release/116.3 autovivifies
    /// before the terms are computed matches no feature's chromosome, so the predicate's live arm
    /// (`Utils/VariationEffect.pm:357-358`) fails.
    /// Ensembl VEP 116.3 writes `start_lost,coding_sequence_variant,5_prime_UTR_variant`,
    /// with `start_retained_variant` beside them (`docs/divergences/defect-b.md`), for a
    /// `<BND>` span opening in a 5' UTR and running into the CDS; the same span under
    /// a record that names a mate adds `feature_truncation` on its own breakend.
    #[test]
    fn a_mate_less_bnd_span_takes_its_region_terms_without_truncation() {
        let tx = crate::test_helpers::make_test_transcript();
        let mut v = InputVariant::new(
            "21".into(),
            25_000_020,
            25_000_200,
            b"N".to_vec(),
            b"<BND>".to_vec(),
        );
        v.variant_class = VariantClass::Translocation;
        v.is_structural = true;
        v.is_single_breakend = true;
        v.sv_end = Some(25_000_200);
        let tc = calculate_sv_consequences(&v, &tx, 5000, 5000).expect("the span overlaps exon 1");
        assert_eq!(
            terms(&tc),
            BTreeSet::from([
                Consequence::StartLost,
                Consequence::CodingSequenceVariant,
                Consequence::FivePrimeUtrVariant
            ])
        );
        let mut own = v.clone();
        own.alt_alleles = vec![b"N.".to_vec()];
        own.mate_id = Some("mate".into());
        let tc =
            calculate_sv_consequences(&own, &tx, 5000, 5000).expect("the span overlaps exon 1");
        assert!(tc.consequences.contains(&Consequence::FeatureTruncation));
    }

    #[test]
    fn test_giant_derived_sb_spanning_transcript_coding() {
        // Giant BND spanning entire coding transcript → feature_truncation + coding_transcript_variant
        let v = make_giant_derived_sb(24_000_000, 45_000_000); // 21M span, above 10M
        let tx = crate::test_helpers::make_test_transcript();
        let result = calculate_sv_consequences(&v, &tx, 5000, 5000);
        assert!(
            result.is_some(),
            "Giant BND spanning transcript should annotate"
        );
        let tc = result.unwrap();
        assert!(
            tc.consequences.contains(&Consequence::FeatureTruncation),
            "Should have feature_truncation"
        );
        assert!(
            tc.consequences
                .contains(&Consequence::CodingTranscriptVariant),
            "Should have coding_transcript_variant"
        );
        // Must not have deletion-like sub-terms
        assert!(
            !tc.consequences
                .contains(&Consequence::CodingSequenceVariant),
            "Giant BND should not have coding_sequence_variant"
        );
        assert!(
            !tc.consequences.contains(&Consequence::StopLost),
            "Giant BND should not have stop_lost"
        );
        assert!(
            !tc.consequences.contains(&Consequence::IntronVariant),
            "Giant BND should not have intron_variant"
        );
        assert!(
            !tc.consequences.contains(&Consequence::TranscriptAblation),
            "Giant BND should not have transcript_ablation"
        );
    }

    #[test]
    fn test_giant_derived_sb_upstream() {
        // Giant BND span ending 7,000 bases before the transcript, outside the
        // 5,000-base upstream flank: no row
        let tx = crate::test_helpers::make_test_transcript();
        let v = make_giant_derived_sb(10_000_000, 24_993_000); // ends before tx_start - 5000
        let result = calculate_sv_consequences(&v, &tx, 5000, 5000);
        // Span ends at 24_993_000, tx starts at ~25_000_000, distance = 7000 > upstream_distance
        assert!(
            result.is_none(),
            "Giant BND ending >5000bp before transcript should return None"
        );
    }

    #[test]
    fn test_giant_derived_sb_mirna_no_feature_truncation() {
        // Giant BND overlapping miRNA transcript → mature_miRNA_variant only
        let tx = make_mirna_transcript(); // start=1000, end=1100
        let v = make_giant_derived_sb(500, 10_001_500); // 10M+ span, overlaps miRNA
        let result = calculate_sv_consequences(&v, &tx, 5000, 5000);
        assert!(
            result.is_some(),
            "Giant BND overlapping miRNA should annotate"
        );
        let tc = result.unwrap();
        assert!(
            tc.consequences.contains(&Consequence::MatureMirnaVariant),
            "Should have mature_miRNA_variant"
        );
        assert!(
            !tc.consequences.contains(&Consequence::FeatureTruncation),
            "miRNA should not have feature_truncation alongside"
        );
    }

    #[test]
    fn test_small_derived_sb_uses_deletion_path() {
        // Small BND (< 10M): should still produce deletion-like consequences
        let mut v = InputVariant::new(
            "21".into(),
            25_000_000,
            25_005_000,
            b"N".to_vec(),
            b"-".to_vec(),
        );
        v.variant_class = VariantClass::Translocation;
        v.is_structural = true;
        v.is_single_breakend = true;
        v.sv_end = Some(25_005_000); // 5K span, below 10M
        v.mate_id = Some("mate_002".into());
        let tx = crate::test_helpers::make_test_transcript();
        let result = calculate_sv_consequences(&v, &tx, 5000, 5000);
        assert!(result.is_some(), "Small BND should annotate");
        let tc = result.unwrap();
        // Small BNDs go through deletion path, so they can have sub-terms
        assert!(
            !tc.consequences.contains(&Consequence::TranscriptAblation),
            "Small BND should not have transcript_ablation (mapped to feature_truncation)"
        );
    }

    #[test]
    fn test_paired_bnd_without_a_span_uses_the_breakend_path() {
        // A paired BND carrying NO span still takes the point-based path. What routes it
        // there is `end == start` and an unset `mate_id`, not `is_single_breakend`: an
        // inter-chromosomal mate leaves the Location a bare position, which is also what
        // Ensembl VEP reports for one.
        let mut v = InputVariant::new(
            "21".into(),
            25_000_000,
            25_000_000,
            b"N".to_vec(),
            b"N[21:30000000[".as_slice().to_vec(),
        );
        v.variant_class = VariantClass::Translocation;
        v.is_structural = true;
        v.is_single_breakend = false; // paired, not single
        let tx = crate::test_helpers::make_test_transcript();
        let result = calculate_sv_consequences(&v, &tx, 5000, 5000);
        // Paired BND at transcript start should produce breakend consequences
        assert!(
            result.is_some(),
            "Paired BND at transcript position should produce consequences"
        );
    }

    #[test]
    fn test_paired_bnd_engulfing_a_transcript_with_both_ends_outside_gets_no_truncation() {
        // Ensembl's `feature_truncation` has one live arm for a `chromosome_breakpoint`,
        // `within_feature($bvfoa->breakend)`, because its second arm also needs
        // `copy_number_loss or deletion` and neither holds for a BND. For a bracket allele
        // the breakend is one coordinate, so an engulfing span whose endpoints both fall
        // outside the transcript earns the context term and no truncation.
        //
        // The fixture has to pass selection and fail truncation, which are different
        // predicates: selection expands the transcript by 5 kb, truncation does not. POS at
        // 24,996,000 is inside the expanded region and outside the transcript
        // (25,000,000-25,006,000), and neither the mate at 24,995,999 nor the span end at
        // 25,100,000 is inside it either.
        //
        let tx = make_non_coding_transcript();
        let mut v = InputVariant::new(
            "21".into(),
            24_996_000,
            25_100_000,
            b"N".to_vec(),
            b"N[21:24995999[".as_slice().to_vec(),
        );
        v.variant_class = VariantClass::Translocation;
        v.is_structural = true;
        v.is_single_breakend = false;
        v.mate_id = Some("mate_engulf_001".into());
        v.mate_chr = Some("21".into());
        v.mate_pos = Some(24_995_999);

        let tc = calculate_sv_consequences(&v, &tx, 5000, 5000)
            .expect("an engulfing BND still annotates the transcript it engulfs");
        assert!(
            !tc.consequences.contains(&Consequence::FeatureTruncation),
            "no breakend lies inside the transcript, so feature_truncation is not owed: {:?}",
            tc.consequences
        );
        assert!(
            tc.consequences
                .contains(&Consequence::NonCodingTranscriptVariant),
            "the context term is still owed via within_non_coding_gene: {:?}",
            tc.consequences
        );
    }

    #[test]
    fn test_intron_touched_only_in_its_boundary_bases_gets_no_intron_variant() {
        // Ensembl sets its `intronic` flag with
        // `overlap($r_start, $r_end, $intron_start + 2, $intron_end - 2)`, attributing the
        // four invariant donor and acceptor bases to the splice terms instead, and
        // `within_intron` returns exactly that flag.
        //
        // The span covers exon 1 (25,000,000-25,000,299) and only the first two bases of
        // intron 1 (25,000,300-25,001,999), so the exon term is owed and `intron_variant` is
        // not; under the untrimmed test this fixture emits `intron_variant`.
        let tx = make_non_coding_transcript();
        let mut v = InputVariant::new(
            "21".into(),
            25_000_290,
            25_000_301,
            b"N".to_vec(),
            b"-".to_vec(),
        );
        v.variant_class = VariantClass::StructuralDeletion;
        v.is_structural = true;
        v.sv_end = Some(25_000_301);

        let tc = calculate_sv_consequences(&v, &tx, 5000, 5000)
            .expect("a deletion overlapping exon 1 must annotate the transcript");
        assert!(
            !tc.consequences.contains(&Consequence::IntronVariant),
            "only the two boundary bases of intron 1 are touched, so intron_variant is not \
             owed: {:?}",
            tc.consequences
        );
        assert!(
            tc.consequences
                .contains(&Consequence::NonCodingTranscriptExonVariant),
            "exon 1 is overlapped, so the exon term is owed: {:?}",
            tc.consequences
        );
    }

    #[test]
    fn test_paired_bnd_with_a_same_chromosome_span_evaluates_the_span_not_the_mate_point() {
        // The fixture is built so span and point evaluations disagree. Span
        // 24,990,000-25,001,000 covers exon 1 (25,000,000-25,000,299) and reaches into
        // intron 1 (25,000,300-25,001,999), so a span evaluation owes the exon term; the
        // mate point 25,001,000 lies inside intron 1 and inside NO exon, so a point
        // evaluation yields the generic parent instead.
        //
        // `is_single_breakend` is false here, as `vcf_parser.rs` sets it for
        // bracket-notation paired BNDs, so the routing gate must not require it.
        let tx = make_non_coding_transcript();
        let mut v = InputVariant::new(
            "21".into(),
            24_990_000,
            25_001_000,
            b"N".to_vec(),
            b"N[21:25001000[".as_slice().to_vec(),
        );
        v.variant_class = VariantClass::Translocation;
        v.is_structural = true;
        v.is_single_breakend = false;
        v.mate_id = Some("mate_paired_span_001".into());
        v.mate_chr = Some("21".into());
        v.mate_pos = Some(25_001_000);

        let tc = calculate_sv_consequences(&v, &tx, 5000, 5000)
            .expect("a paired BND whose span overlaps a transcript must annotate it");
        assert!(
            tc.consequences
                .contains(&Consequence::NonCodingTranscriptExonVariant),
            "the span covers exon 1, so the exon term is owed; a mate-point evaluation \
             would emit the generic parent instead: {:?}",
            tc.consequences
        );
        assert!(
            !tc.consequences
                .contains(&Consequence::NonCodingTranscriptVariant),
            "the generic parent is the complement of the exon term, never its companion: {:?}",
            tc.consequences
        );
        assert!(
            tc.consequences.contains(&Consequence::IntronVariant),
            "the span also reaches intron 1: {:?}",
            tc.consequences
        );
    }

    /// Builds a paired BND whose bracket mate is on chr21 at `mate_pos`, spanning
    /// `start..=end`. The mate coordinate is the only breakend Ensembl attaches to the
    /// bracket allele (`StructuralVariationFeature::_parse_breakends:1300-1316` sets the
    /// breakend's `chr`/`start`/`end` from the parsed bracket alone), so a fixture that
    /// varies it independently of the span is what separates the two predicates.
    fn make_paired_bnd(start: u64, end: u64, mate_pos: u64) -> InputVariant {
        let mut v = InputVariant::new(
            "21".into(),
            start,
            end,
            b"N".to_vec(),
            format!("N[21:{mate_pos}[").into_bytes(),
        );
        v.variant_class = VariantClass::Translocation;
        v.is_structural = true;
        v.is_single_breakend = false;
        v.mate_id = Some("mate_fixture".into());
        v.mate_chr = Some("21".into());
        v.mate_pos = Some(mate_pos);
        v
    }

    /// `feature_truncation` for a paired BND tests the bracket coordinate, never the span
    /// end: a union of the local POS, the span end and the bracket coordinate over-calls
    /// wherever the span end is inside the transcript while the bracket is outside.
    #[test]
    fn test_paired_bnd_span_end_inside_transcript_earns_no_truncation() {
        let tx = make_non_coding_transcript();
        // Transcript 25,000,000-25,006,000. Bracket at 24,996,000 is outside it but within
        // the 5 kb selection window; the span end 25,000,500 is inside it.
        let v = make_paired_bnd(24_996_001, 25_000_500, 24_996_000);
        let tc = calculate_sv_consequences(&v, &tx, 5000, 5000)
            .expect("the bracket coordinate is within 5 kb, so the transcript is selected");
        assert!(
            !tc.consequences.contains(&Consequence::FeatureTruncation),
            "the span end being inside the transcript is not a breakend being inside it: {:?}",
            tc.consequences
        );
    }

    /// IMPACT follows the terms the row finally carries. A paired BND whose span
    /// crosses a coding transcript's stop codon collects `stop_lost` from the deletion
    /// module, which the BND rules then drop, and whose bracket lies outside the
    /// transcript earns no `feature_truncation`; what remains is MODIFIER, as VEP prints.
    #[test]
    fn test_paired_bnd_impact_follows_the_terms_it_keeps() {
        let tx = crate::test_helpers::make_test_transcript();
        assert_eq!(tx.translation_end, Some(25_004_299), "fixture assumption");
        // Span 25,001,000-25,005,000 crosses the CDS end inside the transcript
        // (25,000,000-25,006,000); the bracket at 24,996,000 is outside it.
        let v = make_paired_bnd(25_001_000, 25_005_000, 24_996_000);
        let tc = calculate_sv_consequences(&v, &tx, 5000, 5000)
            .expect("the span overlaps the transcript, so it is annotated");
        assert!(
            !tc.consequences.contains(&Consequence::FeatureTruncation)
                && !tc.consequences.contains(&Consequence::StopLost),
            "{:?}",
            tc.consequences
        );
        assert!(
            tc.consequences
                .contains(&Consequence::CodingSequenceVariant),
            "{:?}",
            tc.consequences
        );
        assert_eq!(
            tc.impact,
            crate::sv::most_severe_impact(&tc.consequences),
            "IMPACT must be derived from the terms kept: {:?}",
            tc.consequences
        );
        assert_eq!(tc.impact, Impact::MODIFIER);
    }

    /// With the bracket mate at POS-1 and `transcript.start == POS`, the local POS is
    /// inside the transcript and the breakend is one base before it.
    ///
    /// A union of the local POS, the span end and the bracket coordinate would emit
    /// `feature_truncation` here; Ensembl VEP does not, because the breakend is the
    /// bracket coordinate, not the local POS. gnomAD SV writes the bracket mate at
    /// POS-1.
    #[test]
    fn test_paired_bnd_mate_one_base_before_the_transcript_earns_no_truncation() {
        let tx = make_non_coding_transcript();
        assert_eq!(tx.start, 25_000_000, "fixture assumption");
        let v = make_paired_bnd(25_000_000, 25_010_000, 24_999_999);
        let tc = calculate_sv_consequences(&v, &tx, 5000, 5000)
            .expect("the bracket coordinate is one base away, so the transcript is selected");
        assert!(
            !tc.consequences.contains(&Consequence::FeatureTruncation),
            "the breakend is one base BEFORE the transcript, so truncation is not owed even \
             though POS is inside it: {:?}",
            tc.consequences
        );
    }

    /// A paired BND earns `feature_truncation` when the bracket coordinate is inside
    /// the transcript.
    #[test]
    fn test_paired_bnd_mate_inside_the_transcript_still_earns_truncation() {
        let tx = make_non_coding_transcript();
        let v = make_paired_bnd(24_996_001, 25_010_000, 25_003_000);
        let tc = calculate_sv_consequences(&v, &tx, 5000, 5000)
            .expect("the bracket coordinate is inside the transcript");
        assert!(
            tc.consequences.contains(&Consequence::FeatureTruncation),
            "a breakend inside the transcript is the whole of Ensembl's live arm: {:?}",
            tc.consequences
        );
    }

    /// selection for a paired BND is by the bracket coordinate plus
    /// `MAX_DISTANCE_FROM_TRANSCRIPT`, not by span overlap.
    ///
    /// `_close_to_feature` is called per allele on each entry of `($vf, @{$vf->get_breakends})`,
    /// and the bracket allele's entry is one point, so selecting on the span or the
    /// local POS as well over-selects transcripts whose bracket coordinate is farther
    /// than 5 kb away.
    #[test]
    fn test_paired_bnd_whose_mate_is_beyond_5kb_is_not_annotated_at_all() {
        let tx = make_non_coding_transcript();
        // The span reaches deep into the transcript, but the bracket coordinate is 20 kb
        // upstream of it, well outside the 5 kb window.
        let v = make_paired_bnd(24_980_001, 25_000_500, 24_980_000);
        assert!(
            calculate_sv_consequences(&v, &tx, 5000, 5000).is_none(),
            "no breakend of this allele is close to the transcript, so Ensembl VEP emits no \
             row for it at all"
        );
        // With the bracket coordinate moved inside the 5 kb window and nothing else changed,
        // the transcript IS selected, so the assertion above is about the mate and not about
        // some other property of the fixture.
        let near = make_paired_bnd(24_980_001, 25_000_500, 24_996_000);
        assert!(
            calculate_sv_consequences(&near, &tx, 5000, 5000).is_some(),
            "a bracket coordinate 4 kb upstream is within MAX_DISTANCE_FROM_TRANSCRIPT"
        );
    }

    /// Ensembl's tier-2 short-circuit: a mature-miRNA hit is emitted alone.
    ///
    /// `@SORTED_OVERLAP_CONSEQUENCES` is sorted by tier alone
    /// (`BaseVariationFeatureOverlapAllele.pm:69`), and `get_all_OverlapConsequences`
    /// (`:267,277-279`) stops at the first consequence of a higher tier once a tier-2 match is
    /// recorded. `mature_miRNA_variant` is tier 2, `feature_truncation` is tier 3, so rank
    /// does not save the latter despite being lower.
    ///
    /// Without the `is_mature_mirna_sv` early return in `deletion::calculate` this
    /// fails with `[FeatureTruncation, MatureMirnaVariant]`.
    #[test]
    fn test_deletion_partially_overlapping_a_mature_mirna_gives_that_term_alone() {
        let tx = make_mature_mirna_transcript();
        // Transcript 25,000,000-25,000,100 with the mature window at 25,000,049-25,000,069.
        // The deletion starts before the transcript and ends inside the mature window, so it
        // partially overlaps: `transcript_ablation` (tier 1) does not apply and every tier-3
        // term would otherwise be evaluated.
        let mut v = InputVariant::new(
            "21".into(),
            24_999_500,
            25_000_060,
            b"N".to_vec(),
            b"<DEL>".to_vec(),
        );
        v.variant_class = VariantClass::StructuralDeletion;
        v.is_structural = true;
        v.sv_end = Some(25_000_060);

        let tc = calculate_sv_consequences(&v, &tx, 5000, 5000)
            .expect("a deletion reaching the mature window must annotate the transcript");
        assert_eq!(
            tc.consequences.to_vec(),
            vec![Consequence::MatureMirnaVariant],
            "a mature-miRNA hit stops Ensembl's loop before every tier-3 term: {:?}",
            tc.consequences
        );
    }

    // overlaps_polypyrimidine_tract tests
    //
    // Forward-strand transcript layout:
    //   Intron 1: 25_000_300 - 25_001_999
    //     PPT (fwd) = [intron_end - 16, intron_end - 2] = [25_001_983, 25_001_997]
    //   Intron 2: 25_002_300 - 25_003_999
    //     PPT (fwd) = [25_003_983, 25_003_997]

    #[test]
    fn test_ppt_helper_overlapping_window() {
        let tx = crate::test_helpers::make_test_transcript();
        assert!(overlaps_polypyrimidine_tract(&tx, 25_001_990, 25_001_995));
    }

    #[test]
    fn test_ppt_helper_no_overlap_intron_body() {
        let tx = crate::test_helpers::make_test_transcript();
        assert!(!overlaps_polypyrimidine_tract(&tx, 25_000_500, 25_000_700));
    }

    #[test]
    fn test_ppt_helper_boundary_just_before() {
        let tx = crate::test_helpers::make_test_transcript();
        // One base before PPT start of intron 1
        assert!(!overlaps_polypyrimidine_tract(&tx, 25_001_970, 25_001_982));
    }

    #[test]
    fn test_ppt_helper_boundary_at_start() {
        let tx = crate::test_helpers::make_test_transcript();
        // Exactly at PPT start of intron 1
        assert!(overlaps_polypyrimidine_tract(&tx, 25_001_983, 25_001_983));
    }

    #[test]
    fn test_ppt_helper_reverse_strand() {
        // For reverse strand, acceptor is at intron_start.
        // PPT = [intron_start + 2, intron_start + 16]
        // Intron 1 start = 25_000_300, so reverse PPT = [25_000_302, 25_000_316]
        let mut tx = crate::test_helpers::make_test_transcript();
        tx.strand = Strand::Reverse;
        assert!(overlaps_polypyrimidine_tract(&tx, 25_000_310, 25_000_315));
        // Must not overlap: the forward PPT window of intron 1 is near the intron end
        // but the reverse PPT is near the intron start
        assert!(!overlaps_polypyrimidine_tract(&tx, 25_001_990, 25_001_995));
    }

    #[test]
    fn test_ppt_helper_intron2_overlap() {
        let tx = crate::test_helpers::make_test_transcript();
        // PPT of intron 2 = [25_003_983, 25_003_997]
        assert!(overlaps_polypyrimidine_tract(&tx, 25_003_990, 25_003_995));
    }

    #[test]
    fn test_ppt_helper_span_touching_an_exon_is_skipped() {
        let tx = crate::test_helpers::make_test_transcript();
        // Covers intron 1's window and the first bases of exon 2 (25_002_000):
        // Ensembl VEP's `exon` pre-predicate is 1 and `_skip_oc` drops the term.
        assert!(!overlaps_polypyrimidine_tract(&tx, 25_001_990, 25_002_010));
        // Exon 1's last bases and the whole of intron 1.
        assert!(!overlaps_polypyrimidine_tract(&tx, 25_000_290, 25_001_999));
    }

    /// The symbolic classes Ensembl VEP annotates, each with the term its direction
    /// earns where `within_cdna` holds: a truncation for a deletion, an elongation for
    /// a gain or an insertion, none for the others.
    fn symbolic_classes() -> [(VariantClass, &'static [u8], Option<&'static str>); 12] {
        [
            (
                VariantClass::StructuralDeletion,
                b"<DEL>",
                Some("feature_truncation"),
            ),
            (
                VariantClass::MobileElementDeletion,
                b"<DEL:ME>",
                Some("feature_truncation"),
            ),
            (
                VariantClass::StructuralDeletion,
                b"<CN0>",
                Some("feature_truncation"),
            ),
            (
                VariantClass::Duplication,
                b"<DUP>",
                Some("feature_elongation"),
            ),
            (
                VariantClass::TandemDuplication,
                b"<DUP:TANDEM>",
                Some("feature_elongation"),
            ),
            (
                VariantClass::Duplication,
                b"<CN2>",
                Some("feature_elongation"),
            ),
            (
                VariantClass::StructuralInsertion,
                b"<INS>",
                Some("feature_elongation"),
            ),
            (
                VariantClass::MobileElementInsertion,
                b"<INS:ME>",
                Some("feature_elongation"),
            ),
            (
                VariantClass::TandemRepeat,
                b"<CNV:TR>",
                Some("feature_elongation"),
            ),
            (VariantClass::CopyNumberVariation, b"<CNV>", None),
            (VariantClass::Inversion, b"<INV>", None),
            (VariantClass::Translocation, b"<BND>", None),
        ]
    }

    /// The sorted term names of the symbolic record `alt` over `start..=end` on `tx`;
    /// a `<BND>` is the mate-less single breakend the reader builds from one.
    fn symbolic_span_terms(
        tx: &Transcript,
        class: VariantClass,
        alt: &[u8],
        start: u64,
        end: u64,
    ) -> Vec<String> {
        let mut v = InputVariant::new("21".into(), start, end, b"N".to_vec(), alt.to_vec());
        v.variant_class = class;
        v.is_structural = true;
        v.sv_end = Some(end);
        v.is_single_breakend = class == VariantClass::Translocation;
        let tc = calculate_sv_consequences(&v, tx, 5000, 5000).expect("inside the transcript");
        let mut names: Vec<String> = tc.consequences.iter().map(|c| c.to_string()).collect();
        names.sort();
        names
    }

    /// `region` beside the class's direction term, sorted.
    fn with_direction(direction: Option<&str>, region: &str) -> Vec<String> {
        let mut names: Vec<String> = direction
            .into_iter()
            .chain([region])
            .map(str::to_string)
            .collect();
        names.sort();
        names
    }

    /// A structural span wholly inside a frameshift intron, in every class. Ensembl VEP
    /// 116.3 on a forward-strand coding transcript with introns of 7, 9 and 13 bases in
    /// its 5' UTR, coding region and 3' UTR writes the region's term
    /// (`5_prime_UTR_variant`, `coding_sequence_variant`, `3_prime_UTR_variant`) for
    /// `<CNV>`, `<INV>` and `<BND>`, that term with `feature_truncation` for `<DEL>`,
    /// `<DEL:ME>` and `<CN0>`, and with `feature_elongation` for `<DUP>`, `<DUP:TANDEM>`,
    /// `<CN2>`, `<INS>`, `<INS:ME>` and `<CNV:TR>`, never `intron_variant`. On the
    /// lncRNA ENST00000624847 (GRCh38 `21:6358575-6358576`) the region's term is
    /// `non_coding_transcript_variant`.
    #[test]
    fn a_span_inside_a_frameshift_intron_takes_its_region_term_in_every_class() {
        let tx = crate::sv::deletion::frameshift_intron_test_transcript();
        let mut lncrna = tx.clone();
        lncrna.biotype = "lncRNA".into();
        lncrna.coding_region_start = None;
        lncrna.coding_region_end = None;
        lncrna.translation = None;
        if let Some(mapper) = lncrna.vefc.as_mut().and_then(|v| v.mapper.as_mut()) {
            mapper.cdna_coding_start = 0;
            mapper.cdna_coding_end = 0;
        }
        for (class, alt, direction) in symbolic_classes() {
            let name = String::from_utf8_lossy(alt);
            for (start, end, region) in [
                (25_000_021, 25_000_025, "5_prime_UTR_variant"),
                (25_002_101, 25_002_109, "coding_sequence_variant"),
                (25_002_103, 25_002_107, "coding_sequence_variant"),
                (25_005_001, 25_005_013, "3_prime_UTR_variant"),
            ] {
                assert_eq!(
                    symbolic_span_terms(&tx, class, alt, start, end),
                    with_direction(direction, region),
                    "{name} {start}-{end}"
                );
            }
            assert_eq!(
                symbolic_span_terms(&lncrna, class, alt, 25_002_101, 25_002_109),
                with_direction(direction, "non_coding_transcript_variant"),
                "{name} on the lncRNA"
            );
        }
    }

    /// A span over a frameshift intron and bases of an exon beside it, reaching no
    /// ordinary intron, is not intronic: `_intron_effects` leaves the frameshift
    /// intron before its `intronic` test (`BaseTranscriptVariationAllele.pm:138-141`).
    /// Ensembl VEP 116.3 writes the exons' term with the class's direction term, and
    /// no `intron_variant`, for a span from ten bases before a 9-base coding intron to
    /// ten bases after it, from inside that intron into either exon, and across a
    /// 7-base 5' UTR intron and a 13-base 3' UTR intron, in every class.
    #[test]
    fn a_span_across_a_frameshift_intron_and_its_exons_is_not_intronic() {
        let tx = crate::sv::deletion::frameshift_intron_test_transcript();
        for (class, alt, direction) in symbolic_classes() {
            let name = String::from_utf8_lossy(alt);
            for (start, end, region) in [
                (25_000_011, 25_000_035, "5_prime_UTR_variant"),
                (25_002_091, 25_002_119, "coding_sequence_variant"),
                (25_002_105, 25_002_119, "coding_sequence_variant"),
                (25_002_091, 25_002_105, "coding_sequence_variant"),
                (25_004_991, 25_005_023, "3_prime_UTR_variant"),
            ] {
                assert_eq!(
                    symbolic_span_terms(&tx, class, alt, start, end),
                    with_direction(direction, region),
                    "{name} {start}-{end}"
                );
            }
            // The third base of the ordinary intron behind the exon is intronic.
            assert!(
                symbolic_span_terms(&tx, class, alt, 25_002_091, 25_002_302)
                    .contains(&"intron_variant".to_string()),
                "{name}"
            );
        }
    }

    /// The flank pair of a record without a span (`END` at `POS`, no `SVLEN`) inside a
    /// frameshift intron of the coding region. Ensembl VEP 116.3 writes
    /// `feature_elongation,coding_sequence_variant` for `<INS>`, `<INS:ME>` and `<DUP>`
    /// and `coding_sequence_variant` for `<CNV>` and `<INV>` on the pair between the
    /// third and fourth bases of a 9-base coding intron (`within_cds`,
    /// `Utils/VariationEffect.pm:654-665`).
    #[test]
    fn a_flank_pair_inside_a_coding_frameshift_intron_is_coding() {
        let tx = crate::sv::deletion::frameshift_intron_test_transcript();
        let elongating = ["coding_sequence_variant", "feature_elongation"];
        let cases: [(VariantClass, &[u8], &[&str]); 5] = [
            (VariantClass::StructuralInsertion, b"<INS>", &elongating),
            (
                VariantClass::MobileElementInsertion,
                b"<INS:ME>",
                &elongating,
            ),
            (VariantClass::Duplication, b"<DUP>", &elongating),
            (
                VariantClass::CopyNumberVariation,
                b"<CNV>",
                &["coding_sequence_variant"],
            ),
            (
                VariantClass::Inversion,
                b"<INV>",
                &["coding_sequence_variant"],
            ),
        ];
        for (class, alt, expected) in cases {
            let pos = 25_002_103;
            let mut v = InputVariant::new("21".into(), pos + 1, pos, b"N".to_vec(), alt.to_vec());
            v.variant_class = class;
            v.is_structural = true;
            v.sv_end = Some(pos);
            let tc = calculate_sv_consequences(&v, &tx, 5000, 5000).expect("inside the transcript");
            let mut names: Vec<String> = tc.consequences.iter().map(|c| c.to_string()).collect();
            names.sort();
            assert_eq!(names, expected, "{}", String::from_utf8_lossy(alt));
        }
    }

    /// `make_test_transcript()` with exon 3 split by a 9 bp intron
    /// (25_004_101-25_004_109), which Ensembl VEP's `_has_frameshift_intron` reads as a
    /// frameshift intron and which stretches every exon by 12 in the exon test.
    fn make_frameshift_intron_transcript() -> Transcript {
        let mut tx = crate::test_helpers::make_test_transcript();
        let last = tx.exons.pop().expect("three exons");
        tx.exons.push(vep_core::transcript::Exon {
            start: 25_004_000,
            end: 25_004_100,
            rank: 3,
            phase: 0,
            end_phase: 0,
        });
        tx.exons.push(vep_core::transcript::Exon {
            start: 25_004_110,
            end: last.end,
            rank: 4,
            phase: 0,
            end_phase: -1,
        });
        tx.introns.push(vep_core::transcript::Intron {
            start: 25_004_101,
            end: 25_004_109,
            rank: 3,
        });
        let vefc = tx.vefc.as_mut().expect("test transcript has a vefc");
        vefc.introns = tx.introns.clone();
        vefc.sorted_exons = tx.exons.clone();
        tx
    }

    /// An intron whose start lies past its end sets no `_has_frameshift_intron`
    /// (`BaseTranscriptVariation.pm:1014`, ahead of `:1032-1035`), so no exon is
    /// stretched: a span in the tract that ends ten bases before exon 2 keeps the
    /// tract term in every class, and a span on the exon ends is no
    /// frameshift-intron span. Ensembl VEP 116.3 writes
    /// `splice_polypyrimidine_tract_variant,intron_variant,non_coding_transcript_variant`
    /// for a `<DEL>` over the six bases that end ten before the second exon of a
    /// GFF3 model whose second and third exons abut, and drops the tract term
    /// where a 5-base intron lies between them.
    #[test]
    fn an_intron_whose_start_lies_past_its_end_stretches_no_exon_for_a_span() {
        for second_start in crate::test_helpers::EXON_3_SECOND_HALF_STARTS {
            let tx = crate::test_helpers::make_test_transcript_with_exon_3_in_two(second_start);
            assert!(!tx.facts().vefc_has_frameshift_intron);
            assert!(overlaps_polypyrimidine_tract(&tx, 25_001_983, 25_001_990));
            assert!(!overlaps_any_intron_trimmed(&tx, 25_004_090, 25_004_106));
            assert_eq!(frameshift_intron_span(&tx, 25_004_096, 25_004_100), None);
            for (class, alt, _direction) in symbolic_classes() {
                assert_eq!(
                    symbolic_span_terms(&tx, class, alt, 25_001_985, 25_001_990),
                    ["intron_variant", "splice_polypyrimidine_tract_variant"],
                    "{} with the second half at {second_start}",
                    String::from_utf8_lossy(alt)
                );
            }
        }
    }

    /// An intron whose start lies past its end is in neither intron tree
    /// (`BaseTranscriptVariation.pm:1014`), so `_intron_effects` reads no tract
    /// window from it (`BaseTranscriptVariationAllele.pm:131`). With exon 3 cut to
    /// 11 bases and a fourth exon that shares its last five bases or abuts it, that
    /// window would reach the last two bases of intron 2, which intron 2's own
    /// window leaves out: a span or a flank pair on them takes the default term in
    /// every class.
    #[test]
    fn an_intron_whose_start_lies_past_its_end_has_no_tract_window() {
        for fourth_start in [25_004_006, 25_004_011] {
            let mut tx = crate::test_helpers::make_test_transcript();
            let mut fourth = tx.exons[2].clone();
            fourth.start = fourth_start;
            fourth.rank = 4;
            tx.exons[2].end = 25_004_010;
            tx.exons.push(fourth);
            tx.introns.push(vep_core::transcript::Intron {
                start: 25_004_011,
                end: fourth_start - 1,
                rank: 3,
            });
            let vefc = tx.vefc.as_mut().expect("test transcript has a vefc");
            vefc.introns = tx.introns.clone();
            vefc.sorted_exons = tx.exons.clone();

            // Intron 2 is 25_002_300-25_003_999; its own window ends at 25_003_997.
            assert!(overlaps_polypyrimidine_tract(&tx, 25_003_990, 25_003_995));
            assert!(!overlaps_polypyrimidine_tract(&tx, 25_003_998, 25_003_999));
            for (class, alt, _direction) in symbolic_classes() {
                for (start, end) in [(25_003_998, 25_003_999), (25_003_999, 25_003_998)] {
                    assert_eq!(
                        symbolic_span_terms(&tx, class, alt, start, end),
                        ["intergenic_variant"],
                        "{} {start}-{end} with the fourth exon at {fourth_start}",
                        String::from_utf8_lossy(alt)
                    );
                }
            }
        }
    }

    #[test]
    fn test_ppt_helper_frameshift_intron_stretches_exon_gate() {
        let tx = make_frameshift_intron_transcript();
        assert!(tx.facts().vefc_has_frameshift_intron);
        // Stretched by 12, exon 2 begins at 25_001_988: a span ending at
        // 25_001_990 touches it and loses the term ...
        assert!(!overlaps_polypyrimidine_tract(&tx, 25_001_983, 25_001_990));
        // ... while the same span on the unstretched transcript keeps it,
        assert!(overlaps_polypyrimidine_tract(
            &crate::test_helpers::make_test_transcript(),
            25_001_983,
            25_001_990
        ));
        // and a span ending at 25_001_986 stays clear of the stretched exon.
        assert!(overlaps_polypyrimidine_tract(&tx, 25_001_983, 25_001_986));
    }

    /// `3:180968051-180970157 deletion` on ENST00000482125 (FXR1, GRCh38, 1000 Genomes
    /// high-coverage phased panel; `cds_start_NF`, coding region from the transcript's
    /// first base): no `5_prime_UTR_variant` in Ensembl VEP. `_before_coding` is
    /// `overlap(start, end, transcript start, coding_region_start - 1)`, an
    /// inverted window when the two bounds coincide, which holds only for a span
    /// starting before the transcript; a span starting on its first base fails it.
    #[test]
    fn test_five_prime_utr_absent_when_cds_opens_the_transcript() {
        let mut tx = crate::test_helpers::make_test_transcript_with_flags(&["cds_start_NF"]);
        tx.cdna_coding_start = Some(1);
        tx.coding_region_start = Some(tx.start);
        if let Some(mapper) = tx.vefc.as_mut().and_then(|v| v.mapper.as_mut()) {
            mapper.cdna_coding_start = 1;
        }
        assert!(!overlaps_five_prime_utr(&tx, tx.start, 25_001_500));
        assert!(overlaps_five_prime_utr(&tx, tx.start - 1, 25_001_500));
        // The same at the transcript's last base on a `cds_end_NF` transcript.
        let mut tx = crate::test_helpers::make_test_transcript_with_flags(&["cds_end_NF"]);
        tx.cdna_coding_end = Some(2601);
        tx.coding_region_end = Some(tx.end);
        if let Some(mapper) = tx.vefc.as_mut().and_then(|v| v.mapper.as_mut()) {
            mapper.cdna_coding_end = 2601;
        }
        assert!(!overlaps_three_prime_utr(&tx, 25_004_500, tx.end));
        assert!(overlaps_three_prime_utr(&tx, 25_004_500, tx.end + 1));
    }

    /// Ensembl VEP's `coding` pre-predicate on a span: coding-region overlap and exon
    /// overlap, the exon bounds stretched by 12 on a frameshift-intron transcript.
    #[test]
    fn test_perl_coding_pre_predicate() {
        let tx = crate::test_helpers::make_test_transcript();
        // Inside intron 2, within the coding region's genomic span: no exon.
        assert!(!perl_coding_pre_predicate(&tx, 25_003_900, 25_003_999));
        // Reaching exon 3's first base.
        assert!(perl_coding_pre_predicate(&tx, 25_003_900, 25_004_000));
        // Inside the 5' UTR exon: an exon but no coding region.
        assert!(!perl_coding_pre_predicate(&tx, 25_000_010, 25_000_040));
        // A frameshift-intron transcript stretches exon 2 down to 25_001_988.
        let tx = make_frameshift_intron_transcript();
        assert!(perl_coding_pre_predicate(&tx, 25_001_983, 25_001_990));
        assert!(!perl_coding_pre_predicate(&tx, 25_001_983, 25_001_986));
    }

    /// Ensembl VEP's `partial_codon` on a span, read through the structural caller
    /// (`perl_partial_codon`) and the projection
    /// (`map_genomic_span_to_cds_projection`'s `has_partial_terminal_codon`).
    fn partial_codon_both_ways(tx: &Transcript, start: u64, end: u64) -> (bool, bool) {
        let projection = crate::mapper::map_genomic_span_to_cds_projection(start, end, tx)
            .expect("a coding transcript with a mapper projects every span")
            .has_partial_terminal_codon;
        (perl_partial_codon(tx, start, end), projection)
    }

    /// `partial_codon` on a transcript whose cache record lacks `translateable_seq`:
    /// Perl's `length` of Ensembl VEP's undefined `_translateable_seq` reads as 0, so for the
    /// span opening on CDS 850 of the test transcript (`translation_start` 284,
    /// codon start 850) `last_codon_length` is `0 - 849`, not above 0, and the
    /// predicate is 0 on the structural and the projection path alike. With the
    /// 850-base sequence present the same span reads `850 - 849 = 1`, partial.
    #[test]
    fn partial_codon_agrees_on_a_transcript_without_translateable_seq() {
        let with_seq = crate::test_helpers::make_test_transcript();
        assert_eq!(
            partial_codon_both_ways(&with_seq, 25_004_299, 25_004_500),
            (true, true)
        );

        let mut without_seq = crate::test_helpers::make_test_transcript();
        without_seq.vefc.as_mut().unwrap().translateable_seq = None;
        assert_eq!(
            partial_codon_both_ways(&without_seq, 25_004_299, 25_004_500),
            (false, false)
        );
        assert!(!crate::mapper::partial_codon(&without_seq, Some(284)));
    }

    /// A single-exon segment whose coding sequence opens at the transcript's first
    /// base: `make_open_ended_segment` with its 5' UTR removed, the transcript
    /// starting on CDS 1.
    fn first_base_cds_segment(strand: Strand, cds: &str) -> Transcript {
        let mut tx = crate::test_helpers::make_open_ended_segment(strand, cds);
        let cds_len = cds.len() as u64;
        let (start, end) = (
            tx.coding_region_start.unwrap(),
            tx.coding_region_end.unwrap(),
        );
        tx.start = start;
        tx.end = end;
        tx.exons[0].start = start;
        tx.exons[0].end = end;
        tx.cdna_coding_start = Some(1);
        tx.cdna_coding_end = Some(cds_len);
        let translation = tx.translation.as_mut().unwrap();
        translation.start = 1;
        translation.end = cds_len;
        let vefc = tx.vefc.as_mut().unwrap();
        vefc.sorted_exons[0].start = start;
        vefc.sorted_exons[0].end = end;
        let mapper = vefc.mapper.as_mut().unwrap();
        mapper.cdna_coding_start = 1;
        mapper.cdna_coding_end = cds_len;
        let mut pairs = mapper.exon_coord_mapper.pairs.clone();
        pairs[0].from_end = cds_len;
        pairs[0].to_start = start;
        pairs[0].to_end = end;
        mapper.exon_coord_mapper = ExonCoordMapper::new(pairs);
        tx
    }

    /// A span opening before a transcript whose coding sequence opens at its first
    /// base. Ensembl VEP's `genomic2pep` list opens with the gap `Mapper::map_coordinates`
    /// emits for the bases before the first exon (reversed into first place on the
    /// reverse strand), so `translation_start` is undefined and `partial_codon`
    /// returns 0 before its arithmetic, on both paths; the same deletion opening on
    /// the segment's last base reads the arithmetic: 13 coding bases, CDS 13 is
    /// `translation_start` 5, codon start 13, `last_codon_length = 13 - 12 = 1`,
    /// partial; opening one base earlier, CDS 12, `translation_start` 4, codon start
    /// 10, `last_codon_length = 13 - 9 = 4`, not partial. The reverse-strand segment
    /// has 11 coding bases: CDS 10 is `translation_start` 4, `11 - 9 = 2`, partial.
    #[test]
    fn partial_codon_agrees_when_the_span_opens_before_a_first_base_cds() {
        let fwd = first_base_cds_segment(Strand::Forward, "ACTGGGGGATACG");
        assert_eq!((fwd.start, fwd.end), (40_000_031, 40_000_043));
        assert_eq!(
            partial_codon_both_ways(&fwd, 40_000_020, 40_001_000),
            (false, false)
        );
        assert_eq!(
            partial_codon_both_ways(&fwd, 40_000_043, 40_001_000),
            (true, true)
        );
        assert_eq!(
            partial_codon_both_ways(&fwd, 40_000_042, 40_001_000),
            (false, false)
        );

        let rev = first_base_cds_segment(Strand::Reverse, "CTAACTGGGGA");
        assert_eq!((rev.start, rev.end), (40_000_001, 40_000_011));
        assert_eq!(
            partial_codon_both_ways(&rev, 39_999_000, 40_000_020),
            (false, false)
        );
        assert_eq!(
            partial_codon_both_ways(&rev, 39_999_000, 40_000_002),
            (true, true)
        );
        assert_eq!(
            partial_codon_both_ways(&rev, 39_999_000, 40_000_003),
            (false, false)
        );

        assert!(!crate::mapper::partial_codon(&fwd, None));
        assert!(crate::mapper::partial_codon(&fwd, Some(5)));
        assert!(!crate::mapper::partial_codon(&fwd, Some(4)));
    }

    // Non-coding exon variant tests for giant/small BND paths
    //
    // Test transcript (non-coding, same exon/intron layout as standard):
    //   Exon 1: 25_000_000 - 25_000_299
    //   Intron 1: 25_000_300 - 25_001_999
    //   Exon 2: 25_002_000 - 25_002_299
    //   Intron 2: 25_002_300 - 25_003_999
    //   Exon 3: 25_004_000 - 25_006_000

    /// Build a non-coding transcript with the standard 3-exon layout.
    /// Same genomic coordinates as `make_test_transcript()` but biotype=lncRNA,
    /// no CDS, no translation.
    pub(crate) fn make_non_coding_transcript() -> Transcript {
        use std::sync::Arc;
        use vep_core::transcript::{Exon, Intron};

        let exons = vec![
            Exon {
                start: 25_000_000,
                end: 25_000_299,
                rank: 1,
                phase: -1,
                end_phase: -1,
            },
            Exon {
                start: 25_002_000,
                end: 25_002_299,
                rank: 2,
                phase: -1,
                end_phase: -1,
            },
            Exon {
                start: 25_004_000,
                end: 25_006_000,
                rank: 3,
                phase: -1,
                end_phase: -1,
            },
        ];

        let introns = vec![
            Intron {
                start: 25_000_300,
                end: 25_001_999,
                rank: 1,
            },
            Intron {
                start: 25_002_300,
                end: 25_003_999,
                rank: 2,
            },
        ];

        let mapper_pairs = vec![
            MapperPair {
                from_start: 1,
                from_end: 300,
                to_start: 25_000_000,
                to_end: 25_000_299,
                ori: 1,
            },
            MapperPair {
                from_start: 301,
                from_end: 600,
                to_start: 25_002_000,
                to_end: 25_002_299,
                ori: 1,
            },
            MapperPair {
                from_start: 601,
                from_end: 2601,
                to_start: 25_004_000,
                to_end: 25_006_000,
                ori: 1,
            },
        ];

        let mut vefc = TranscriptVEFC::default();
        vefc.spliced_seq = None;
        vefc.codon_table = 1;
        vefc.five_prime_utr = None;
        vefc.three_prime_utr = None;
        vefc.translateable_seq = None;
        vefc.peptide = None;
        vefc.introns = introns.clone();
        vefc.sorted_exons = exons.clone();
        vefc.mapper = Some(TranscriptMapper {
            start_phase: 0,
            cdna_coding_start: 0,
            cdna_coding_end: 0,
            exon_coord_mapper: ExonCoordMapper::new(mapper_pairs),
        });
        vefc.protein_features = vec![];
        vefc.protein_function_predictions = None;
        vefc.seq_edits = vec![];

        let mut transcript = Transcript::default();
        transcript.stable_id = "ENST_NC_001".into();
        transcript.version = Some(1);
        transcript.db_id = None;
        transcript.gene_stable_id = "ENSG_NC_001".into();
        transcript.gene_version = None;
        transcript.chr = "21".into();
        transcript.start = 25_000_000;
        transcript.end = 25_006_000;
        transcript.strand = Strand::Forward;
        transcript.biotype = "lncRNA".into();
        transcript.source = "Ensembl".into();
        transcript.gene_symbol = Some("TESTNC1".into());
        transcript.gene_symbol_source = Some("HGNC".into());
        transcript.gene_symbol_id = None;
        transcript.hgnc_id = None;
        transcript.gene_phenotype = None;
        transcript.canonical = false;
        transcript.mane_select = None;
        transcript.mane_plus_clinical = None;
        transcript.tsl = None;
        transcript.appris = None;
        transcript.ccds = None;
        transcript.protein_id = None;
        transcript.refseq = None;
        transcript.swissprot = None;
        transcript.trembl = None;
        transcript.uniparc = None;
        transcript.uniprot_isoform = None;
        transcript.exons = exons.clone();
        transcript.exon_ids = None;
        transcript.introns = introns;
        transcript.cdna_coding_start = None;
        transcript.cdna_coding_end = None;
        transcript.coding_region_start = None;
        transcript.coding_region_end = None;
        transcript.translation_start = None;
        transcript.translation_end = None;
        transcript.translation = None;
        transcript.cdna_sequence = None;
        transcript.protein_sequence = None;
        transcript.flags = Arc::from([]);
        transcript.gencode_basic = false;
        transcript.gencode_primary = false;
        transcript.attributes = vec![];
        transcript.vefc = Some(vefc);
        transcript.source_cache = None;
        transcript.bam_edit_status = None;
        transcript.circular_length = None;
        transcript.region_files = None;
        transcript.derived = Default::default();
        transcript.id_rank = 0;
        transcript
    }

    #[test]
    fn test_giant_bnd_non_coding_exon_overlap() {
        // An engulfing giant BND gets feature_truncation + the generic
        // non_coding_transcript_variant: Ensembl VEP emits no exon/intron sub-terms for an
        // engulfing span.
        let tx = make_non_coding_transcript();
        let v = make_giant_derived_sb(24_000_000, 45_000_000); // 21M span
        let result = calculate_sv_consequences(&v, &tx, 5000, 5000);
        assert!(result.is_some(), "Giant BND should annotate non-coding tx");
        let tc = result.unwrap();
        assert!(
            tc.consequences.contains(&Consequence::FeatureTruncation),
            "Should have feature_truncation: {:?}",
            tc.consequences
        );
        assert!(
            tc.consequences
                .contains(&Consequence::NonCodingTranscriptVariant),
            "Should have non_coding_transcript_variant (Ensembl VEP parity): {:?}",
            tc.consequences
        );
        assert!(
            !tc.consequences
                .contains(&Consequence::NonCodingTranscriptExonVariant),
            "Should not have non_coding_transcript_exon_variant \
             (Ensembl VEP uses generic term): {:?}",
            tc.consequences
        );
        assert!(
            !tc.consequences.contains(&Consequence::IntronVariant),
            "Should not have intron_variant (Ensembl VEP uses generic term): {:?}",
            tc.consequences
        );
    }

    #[test]
    fn test_giant_bnd_non_coding_intron_only() {
        // Giant BND that only overlaps an intron of a non-coding transcript.
        // Exon 1 at 100-200, intron at 201-20M+300, exon 2 at 20M+301-20M+400.
        // BND from 1000 to 10_002_000 overlaps intron but not either exon.
        use std::sync::Arc;
        use vep_core::transcript::{Exon, Intron};

        let exons = vec![
            Exon {
                start: 100,
                end: 200,
                rank: 1,
                phase: -1,
                end_phase: -1,
            },
            Exon {
                start: 20_000_301,
                end: 20_000_400,
                rank: 2,
                phase: -1,
                end_phase: -1,
            },
        ];
        let introns = vec![Intron {
            start: 201,
            end: 20_000_300,
            rank: 1,
        }];
        let mut vefc = TranscriptVEFC::default();
        vefc.spliced_seq = None;
        vefc.codon_table = 1;
        vefc.five_prime_utr = None;
        vefc.three_prime_utr = None;
        vefc.translateable_seq = None;
        vefc.peptide = None;
        vefc.introns = introns.clone();
        vefc.sorted_exons = exons.clone();
        vefc.mapper = Some(TranscriptMapper {
            start_phase: 0,
            cdna_coding_start: 0,
            cdna_coding_end: 0,
            exon_coord_mapper: ExonCoordMapper::new(vec![
                MapperPair {
                    from_start: 1,
                    from_end: 101,
                    to_start: 100,
                    to_end: 200,
                    ori: 1,
                },
                MapperPair {
                    from_start: 102,
                    from_end: 201,
                    to_start: 20_000_301,
                    to_end: 20_000_400,
                    ori: 1,
                },
            ]),
        });
        vefc.protein_features = vec![];
        vefc.protein_function_predictions = None;
        vefc.seq_edits = vec![];
        let mut tx = Transcript::default();
        tx.stable_id = "ENST_NC_INTRON".into();
        tx.version = Some(1);
        tx.db_id = None;
        tx.gene_stable_id = "ENSG_NC_INTRON".into();
        tx.gene_version = None;
        tx.chr = "21".into();
        tx.start = 100;
        tx.end = 20_000_400;
        tx.strand = Strand::Forward;
        tx.biotype = "lncRNA".into();
        tx.source = "Ensembl".into();
        tx.gene_symbol = Some("TESTNCI".into());
        tx.gene_symbol_source = None;
        tx.gene_symbol_id = None;
        tx.hgnc_id = None;
        tx.gene_phenotype = None;
        tx.canonical = false;
        tx.mane_select = None;
        tx.mane_plus_clinical = None;
        tx.tsl = None;
        tx.appris = None;
        tx.ccds = None;
        tx.protein_id = None;
        tx.refseq = None;
        tx.swissprot = None;
        tx.trembl = None;
        tx.uniparc = None;
        tx.uniprot_isoform = None;
        tx.exons = exons.clone();
        tx.exon_ids = None;
        tx.introns = introns;
        tx.cdna_coding_start = None;
        tx.cdna_coding_end = None;
        tx.coding_region_start = None;
        tx.coding_region_end = None;
        tx.translation_start = None;
        tx.translation_end = None;
        tx.translation = None;
        tx.cdna_sequence = None;
        tx.protein_sequence = None;
        tx.flags = Arc::from([]);
        tx.gencode_basic = false;
        tx.gencode_primary = false;
        tx.attributes = vec![];
        tx.vefc = Some(vefc);
        tx.source_cache = None;
        tx.bam_edit_status = None;
        tx.circular_length = None;
        tx.region_files = None;
        tx.derived = Default::default();
        tx.id_rank = 0;

        // BND: 1000 to 10_002_000 (>10M span). Overlaps intron but not exons.
        let v = make_giant_derived_sb(1000, 10_002_000);
        let result = calculate_sv_consequences(&v, &tx, 5000, 5000);
        assert!(result.is_some(), "Giant BND should annotate");
        let tc = result.unwrap();
        assert!(
            tc.consequences.contains(&Consequence::FeatureTruncation),
            "Should have feature_truncation: {:?}",
            tc.consequences
        );
        assert!(
            tc.consequences
                .contains(&Consequence::NonCodingTranscriptVariant),
            "Should have non_coding_transcript_variant (Ensembl VEP parity): {:?}",
            tc.consequences
        );
        // `intron_variant` IS owed on the three-term intron-only shape
        // `feature_truncation, intron_variant, non_coding_transcript_variant`:
        // `--max_sv_size` decides whether an SV is annotated, never which terms it
        // gets.
        assert!(
            tc.consequences.contains(&Consequence::IntronVariant),
            "an intron-only overlap owes intron_variant regardless of span size: {:?}",
            tc.consequences
        );
        assert!(
            !tc.consequences
                .contains(&Consequence::NonCodingTranscriptExonVariant),
            "Should not have non_coding_transcript_exon_variant: {:?}",
            tc.consequences
        );
    }

    #[test]
    fn test_cds_predicates_fall_back_to_the_mapper_when_fields_are_absent() {
        // The SV CDS predicates must fall back to the mapper when
        // `coding_region_start` / `_end` are absent: Ensembl VEP derives the bounds through
        // its own mapper, so a transcript whose cache entry carries its CDS only as
        // cDNA offsets still gets `coding_sequence_variant` and both UTR terms.
        //
        // Built by clearing the fields on a transcript that already carries a mapper, so
        // the two configurations differ in exactly one thing and the assertion cannot pass
        // for an unrelated reason.
        let with_fields = crate::test_helpers::make_test_transcript();
        assert!(
            with_fields.coding_region_start.is_some() && with_fields.vefc.is_some(),
            "fixture must carry both the fields and a mapper for this to isolate anything"
        );
        let (lo, hi) = (
            with_fields.coding_region_start.unwrap(),
            with_fields.coding_region_end.unwrap(),
        );
        assert!(
            overlaps_cds_exon(&with_fields, lo, lo),
            "sanity: the CDS start must read as a coding exon overlap"
        );

        let mut cleared = with_fields.clone();
        cleared.coding_region_start = None;
        cleared.coding_region_end = None;
        assert_eq!(
            crate::consequences::genomic_coding_bounds(&cleared),
            Some((lo, hi)),
            "the mapper must reproduce the bounds the cleared fields carried"
        );
        assert!(
            overlaps_cds_exon(&cleared, lo, lo),
            "with the fields cleared the predicate must still see the coding exon"
        );
    }

    #[test]
    fn test_small_bnd_non_coding_partial_exon_overlap_keeps_specific_terms() {
        // This BND extends beyond the transcript's 5' end but stops inside exon 3, so
        // it partially overlaps rather than engulfing, `complete_overlap_feature` is
        // false, and Ensembl VEP's `non_coding_exon_variant` applies; `deletion::calculate`
        // derives the specific terms and nothing may strip them to the generic parent.
        //
        // All three positional terms are MODIFIER and the retained `feature_truncation` is
        // HIGH, so IMPACT is identical either way: only a term-level assertion can see
        // this, which is why it is asserted per term rather than through the impact field.
        let tx = make_non_coding_transcript(); // 25.000M - 25.006M, 3 exons
        let mut v = InputVariant::new(
            "21".into(),
            24_990_000,
            25_005_000, // inside exon 3 (25.004M - 25.006M), so the transcript survives
            b"N".to_vec(),
            b"-".to_vec(),
        );
        v.variant_class = VariantClass::Translocation;
        v.is_structural = true;
        v.is_single_breakend = true;
        v.sv_end = Some(25_005_000);
        v.mate_id = Some("mate_nc_002".into());

        let tc = calculate_sv_consequences(&v, &tx, 5000, 5000)
            .expect("partial-overlap BND must annotate a non-coding transcript");
        assert!(
            tc.consequences.contains(&Consequence::FeatureTruncation),
            "partial overlap truncates the feature: {:?}",
            tc.consequences
        );
        assert!(
            !tc.consequences.contains(&Consequence::TranscriptAblation),
            "the transcript is not engulfed, so nothing is ablated: {:?}",
            tc.consequences
        );
        assert!(
            tc.consequences
                .contains(&Consequence::NonCodingTranscriptExonVariant),
            "the specific exon term must survive; nothing may strip it to the generic \
             parent: {:?}",
            tc.consequences
        );
        assert!(
            !tc.consequences
                .contains(&Consequence::NonCodingTranscriptVariant),
            "Ensembl VEP's two non-coding forms are mutually exclusive (non_coding_exon_variant \
             at VariationEffect.pm:502-519 against within_non_coding_gene at :495-500), \
             so the generic term must NOT accompany the exon term: {:?}",
            tc.consequences
        );
    }

    #[test]
    fn test_small_bnd_non_coding_exon_and_intron_gives_the_three_term_form() {
        // Ensembl VEP's three-term shape,
        // `feature_truncation,non_coding_transcript_exon_variant,intron_variant`: the
        // span extends beyond the 5' end, covers exon 1 and reaches into intron 1, so
        // both positional terms apply and the generic parent does not, Ensembl VEP's two
        // non-coding forms being complements rather than a hierarchy.
        let tx = make_non_coding_transcript();
        let mut v = InputVariant::new(
            "21".into(),
            24_990_000,
            25_001_000, // covers exon 1 (25.000000-25.000299), ends inside intron 1
            b"N".to_vec(),
            b"-".to_vec(),
        );
        v.variant_class = VariantClass::Translocation;
        v.is_structural = true;
        v.is_single_breakend = true;
        v.sv_end = Some(25_001_000);
        v.mate_id = Some("mate_nc_003".into());

        let tc = calculate_sv_consequences(&v, &tx, 5000, 5000)
            .expect("intron-reaching BND must annotate a non-coding transcript");
        for expected in [
            Consequence::FeatureTruncation,
            Consequence::NonCodingTranscriptExonVariant,
            Consequence::IntronVariant,
        ] {
            assert!(
                tc.consequences.contains(&expected),
                "the three-term form requires {expected:?}: {:?}",
                tc.consequences
            );
        }
        assert!(
            !tc.consequences
                .contains(&Consequence::NonCodingTranscriptVariant),
            "the generic parent must not accompany the exon term: {:?}",
            tc.consequences
        );
    }

    #[test]
    fn test_small_bnd_non_coding_containment_uses_generic_term() {
        // Small BND that engulfs a non-coding transcript, which is the ablation path.
        // For an engulfing variant the generic term is correct and the exon term is
        // wrong: Ensembl VEP's `non_coding_exon_variant` returns 0 under
        // `complete_overlap_feature` (Utils/VariationEffect.pm:502-519 testing
        // `:169-178`).
        let tx = make_non_coding_transcript(); // 25M - 25.006M
        let mut v = InputVariant::new(
            "21".into(),
            24_990_000,
            25_010_000,
            b"N".to_vec(),
            b"-".to_vec(),
        );
        v.variant_class = VariantClass::Translocation;
        v.is_structural = true;
        v.is_single_breakend = true;
        v.sv_end = Some(25_010_000); // 20K span, below 10M
        v.mate_id = Some("mate_nc_001".into());

        let result = calculate_sv_consequences(&v, &tx, 5000, 5000);
        assert!(result.is_some(), "Small BND should annotate non-coding tx");
        let tc = result.unwrap();
        assert!(
            tc.consequences.contains(&Consequence::FeatureTruncation),
            "Should have feature_truncation (ablation converted): {:?}",
            tc.consequences
        );
        assert!(
            !tc.consequences.contains(&Consequence::TranscriptAblation),
            "Should not have transcript_ablation (converted to truncation): {:?}",
            tc.consequences
        );
        // The generic term comes from the ablation branch's own push: this variant's
        // 20 kb span contains the whole 6 kb transcript, so `complete_overlap_feature`
        // holds and no specific term is applicable.
        assert!(
            !tc.consequences
                .contains(&Consequence::NonCodingTranscriptExonVariant),
            "an engulfing BND must not carry the specific exon term: {:?}",
            tc.consequences
        );
        assert!(
            tc.consequences
                .contains(&Consequence::NonCodingTranscriptVariant),
            "BND non-coding should have generic non_coding_transcript_variant: {:?}",
            tc.consequences
        );
    }

    #[test]
    fn test_small_bnd_coding_intron_keeps_intron_variant() {
        // Ensembl VEP keeps intron_variant for a coding BND-format SV alongside
        // feature_truncation.
        let tx = crate::test_helpers::make_test_transcript(); // coding, 25M - 25.006M
        let mut v = InputVariant::new(
            "21".into(),
            24_998_000,
            25_001_500,
            b"N".to_vec(),
            b"-".to_vec(),
        );
        v.variant_class = VariantClass::Translocation;
        v.is_structural = true;
        v.is_single_breakend = true;
        v.sv_end = Some(25_001_500); // Spans exon 1 + into intron 1, below 10M
        v.mate_id = Some("mate_coding_001".into());

        let result = calculate_sv_consequences(&v, &tx, 5000, 5000);
        assert!(result.is_some(), "Small BND should annotate coding tx");
        let tc = result.unwrap();
        assert!(
            tc.consequences.contains(&Consequence::FeatureTruncation),
            "Should have feature_truncation: {:?}",
            tc.consequences
        );
        assert!(
            tc.consequences.contains(&Consequence::IntronVariant),
            "Small BND should keep intron_variant \
             (Ensembl VEP keeps it for real-world SVs): {:?}",
            tc.consequences
        );
    }

    /// The engulfed-transcript context terms by biotype and translation, one row per
    /// combination Ensembl VEP's `include`-gated predicates can produce, and the row default
    /// `engulfed_transcript_row_terms` adds when they produce nothing.
    #[test]
    fn test_engulfed_transcript_context_terms_by_biotype_and_translation() {
        let cases: [(&str, bool, &[Consequence]); 6] = [
            (
                "protein_coding",
                true,
                &[Consequence::CodingTranscriptVariant],
            ),
            ("protein_coding", false, &[]),
            (
                "nonsense_mediated_decay",
                true,
                &[Consequence::NmdTranscriptVariant],
            ),
            (
                "nonsense_mediated_decay",
                false,
                &[
                    Consequence::NmdTranscriptVariant,
                    Consequence::NonCodingTranscriptVariant,
                ],
            ),
            ("IG_V_gene", true, &[]),
            ("lncRNA", false, &[Consequence::NonCodingTranscriptVariant]),
        ];
        for (biotype, translated, expected) in cases {
            let mut tx = crate::test_helpers::make_test_transcript();
            tx.biotype = biotype.into();
            if !translated {
                tx.coding_region_start = None;
                tx.coding_region_end = None;
                tx.translation = None;
                tx.protein_id = None;
            }
            let terms = engulfed_transcript_context_terms(&tx, 24_999_000, 25_007_000);
            assert_eq!(
                terms.to_vec(),
                expected.to_vec(),
                "biotype {biotype}, translated {translated}"
            );
            let row = engulfed_transcript_row_terms(&tx, 24_999_000, 25_007_000);
            let want_row: Vec<Consequence> = if expected.is_empty() {
                vec![Consequence::IntergenicVariant]
            } else {
                expected.to_vec()
            };
            assert_eq!(
                row.to_vec(),
                want_row,
                "row for biotype {biotype}, translated {translated}"
            );
        }
    }

    /// A mature-miRNA overlap is the tier-2 term alone; the same transcript with the
    /// mature window off the span gets the tier-3 non-coding term.
    #[test]
    fn test_engulfed_transcript_context_terms_mature_mirna_is_alone() {
        let tx = make_mature_mirna_transcript();
        assert_eq!(
            engulfed_transcript_context_terms(&tx, 24_999_000, 25_001_000).to_vec(),
            vec![Consequence::MatureMirnaVariant]
        );
        let mut off = make_mature_mirna_transcript();
        off.attributes[0].value = "5000-5010".into();
        assert_eq!(
            engulfed_transcript_context_terms(&off, 24_999_000, 25_001_000).to_vec(),
            vec![Consequence::NonCodingTranscriptVariant]
        );
    }

    /// Build a non-coding **miRNA** transcript whose mature-miRNA subfeature is
    /// resolvable via the cDNA->genomic mapper.
    ///
    /// Layout (forward strand, chr21):
    ///   Exon 1: 25_000_000 - 25_000_100  (cDNA 1-101)
    ///   miRNA attribute "50-70" => cDNA 50-70 => genomic 25_000_049 - 25_000_069
    ///
    /// The transcript is intentionally single-exon and non-coding so that the only
    /// consequence Ensembl VEP can reach is `mature_miRNA_variant` (tier 2) or the tier-3
    /// context term `non_coding_transcript_variant`.
    pub(crate) fn make_mature_mirna_transcript() -> Transcript {
        use std::sync::Arc;
        use vep_core::transcript::{
            Attribute, Exon, ExonCoordMapper, MapperPair, TranscriptMapper, TranscriptVEFC,
        };

        let exons = vec![Exon {
            start: 25_000_000,
            end: 25_000_100,
            rank: 1,
            phase: -1,
            end_phase: -1,
        }];

        let mut vefc = TranscriptVEFC::default();
        vefc.spliced_seq = None;
        vefc.codon_table = 1;
        vefc.five_prime_utr = None;
        vefc.three_prime_utr = None;
        vefc.translateable_seq = None;
        vefc.peptide = None;
        vefc.introns = vec![];
        vefc.sorted_exons = exons.clone();
        vefc.mapper = Some(TranscriptMapper {
            start_phase: 0,
            cdna_coding_start: 0,
            cdna_coding_end: 0,
            exon_coord_mapper: ExonCoordMapper::new(vec![MapperPair {
                from_start: 1,
                from_end: 101,
                to_start: 25_000_000,
                to_end: 25_000_100,
                ori: 1,
            }]),
        });
        vefc.protein_features = vec![];
        vefc.protein_function_predictions = None;
        vefc.seq_edits = vec![];

        let mut transcript = Transcript::default();
        transcript.stable_id = "ENST_MIR_1".into();
        transcript.version = Some(1);
        transcript.db_id = None;
        transcript.gene_stable_id = "ENSG_MIR_1".into();
        transcript.gene_version = None;
        transcript.chr = "21".into();
        transcript.start = 25_000_000;
        transcript.end = 25_000_100;
        transcript.strand = Strand::Forward;
        transcript.biotype = "miRNA".into();
        transcript.source = "Ensembl".into();
        transcript.gene_symbol = Some("MIRTEST".into());
        transcript.gene_symbol_source = Some("HGNC".into());
        transcript.gene_symbol_id = None;
        transcript.hgnc_id = None;
        transcript.gene_phenotype = None;
        transcript.canonical = false;
        transcript.mane_select = None;
        transcript.mane_plus_clinical = None;
        transcript.tsl = None;
        transcript.appris = None;
        transcript.ccds = None;
        transcript.protein_id = None;
        transcript.refseq = None;
        transcript.swissprot = None;
        transcript.trembl = None;
        transcript.uniparc = None;
        transcript.uniprot_isoform = None;
        transcript.exons = exons;
        transcript.exon_ids = None;
        transcript.introns = vec![];
        transcript.cdna_coding_start = None;
        transcript.cdna_coding_end = None;
        transcript.coding_region_start = None;
        transcript.coding_region_end = None;
        transcript.translation_start = None;
        transcript.translation_end = None;
        transcript.translation = None;
        transcript.cdna_sequence = None;
        transcript.protein_sequence = None;
        transcript.flags = Arc::from([]);
        transcript.gencode_basic = false;
        transcript.gencode_primary = false;
        transcript.attributes = vec![Attribute {
            code: "miRNA".into(),
            value: "50-70".into(),
        }];
        transcript.vefc = Some(vefc);
        transcript.source_cache = None;
        transcript.bam_edit_status = None;
        transcript.circular_length = None;
        transcript.region_files = None;
        transcript.derived = Default::default();
        transcript.id_rank = 0;
        transcript
    }

    /// Every structural class writes at least one term on every row, as Ensembl VEP's
    /// `$cons = [$DEFAULT_OVERLAP_CONSEQUENCE] unless @$cons`
    /// (`BaseVariationFeatureOverlapAllele.pm:285`) leaves no row without one. The
    /// spans are every pair of bases within three of an exon end, on a transcript
    /// with ordinary introns and on one with frameshift introns.
    #[test]
    fn no_structural_row_is_written_without_a_term() {
        let classes: [(VariantClass, &[u8]); 13] = [
            (VariantClass::StructuralDeletion, b"<DEL>"),
            (VariantClass::MobileElementDeletion, b"<DEL:ME>"),
            (VariantClass::Duplication, b"<DUP>"),
            (VariantClass::TandemDuplication, b"<DUP:TANDEM>"),
            (VariantClass::CopyNumberVariation, b"<CNV>"),
            (VariantClass::CopyNumberVariation, b"<CN0>"),
            (VariantClass::CopyNumberVariation, b"<CN2>"),
            (VariantClass::Inversion, b"<INV>"),
            (VariantClass::StructuralInsertion, b"<INS>"),
            (VariantClass::MobileElementInsertion, b"<INS:ME>"),
            (VariantClass::TandemRepeat, b"<CNV:TR>"),
            (VariantClass::Translocation, b"<BND>"),
            (VariantClass::ComplexStructural, b"<CPX>"),
        ];
        let transcripts = [
            crate::test_helpers::make_test_transcript(),
            crate::sv::deletion::frameshift_intron_test_transcript(),
        ];
        for tx in &transcripts {
            let mut bases: Vec<u64> = tx
                .exons
                .iter()
                .flat_map(|exon| [exon.start, exon.end])
                .flat_map(|edge| edge - 3..=edge + 3)
                .collect();
            bases.sort_unstable();
            bases.dedup();
            for (class, alt) in classes {
                for (i, &start) in bases.iter().enumerate() {
                    for &end in &bases[i..] {
                        let mut v =
                            InputVariant::new("21".into(), start, end, b"N".to_vec(), alt.to_vec());
                        v.variant_class = class;
                        v.is_structural = true;
                        v.sv_end = Some(end);
                        if let Some(tc) = calculate_sv_consequences(&v, tx, 5000, 5000) {
                            assert!(
                                !tc.consequences.is_empty(),
                                "{class:?} {} {start}-{end}",
                                String::from_utf8_lossy(alt)
                            );
                        }
                    }
                }
            }
        }
    }

    /// A span on only the first or last two bases of an intron, which no predicate
    /// claims. Ensembl VEP 116.3 writes `intergenic_variant` on the transcript row for
    /// `<DEL>`, `<DEL:ME>`, `<CN0>`, `<DUP>`, `<DUP:TANDEM>`, `<CN2>`, `<CNV>`, `<INV>`,
    /// `<INS>`, `<INS:ME>`, `<CNV:TR>` and `<BND>` over GRCh37 `21:38600108-38600109`
    /// and `21:38600522-38600523` on ENST00000288304 (the ends of its 416-base
    /// intron), `intron_variant` once the span reaches the third base, and
    /// `non_coding_transcript_variant` for the same classes over GRCh38
    /// `21:6354523-6354524` on the lncRNA ENST00000624847.
    #[test]
    fn a_span_on_the_splice_bases_of_an_intron_takes_the_default_term() {
        // Intron 1 of the test transcript is 25_000_300-25_001_999.
        let tx = crate::test_helpers::make_test_transcript();
        let mut lncrna = tx.clone();
        lncrna.biotype = "lncRNA".into();
        lncrna.coding_region_start = None;
        lncrna.coding_region_end = None;
        lncrna.translation = None;
        // `within_nmd_transcript` holds on the biotype for any span inside the
        // transcript (`Utils/VariationEffect.pm:477-482`), so the row of a
        // nonsense-mediated-decay transcript carries that term and no default.
        let mut nmd = tx.clone();
        nmd.biotype = "nonsense_mediated_decay".into();
        for (class, alt, _direction) in symbolic_classes() {
            let name = String::from_utf8_lossy(alt);
            for (start, end) in [
                (25_000_300, 25_000_301),
                (25_000_300, 25_000_300),
                (25_000_301, 25_000_301),
                (25_001_998, 25_001_999),
            ] {
                assert_eq!(
                    symbolic_span_terms(&tx, class, alt, start, end),
                    ["intergenic_variant"],
                    "{name} {start}-{end}"
                );
                assert_eq!(
                    symbolic_span_terms(&nmd, class, alt, start, end),
                    ["NMD_transcript_variant"],
                    "{name} {start}-{end} on the nonsense-mediated-decay transcript"
                );
            }
            for (start, end) in [
                (25_000_300, 25_000_301),
                (25_000_300, 25_000_300),
                (25_000_301, 25_000_301),
                (25_001_998, 25_001_999),
            ] {
                assert_eq!(
                    symbolic_span_terms(&lncrna, class, alt, start, end),
                    ["non_coding_transcript_variant"],
                    "{name} {start}-{end} on the lncRNA"
                );
            }
            assert_eq!(
                symbolic_span_terms(&tx, class, alt, 25_000_301, 25_000_302),
                ["intron_variant"],
                "{name}"
            );
        }
    }

    /// A nonsense-mediated-decay transcript without a translation takes both context
    /// terms: `within_nmd_transcript` reads the biotype
    /// (`Utils/VariationEffect.pm:477-482`), `within_non_coding_gene` asks for no
    /// translation and never reads the biotype (`:495-500`), and the `include` hash of
    /// `non_coding_transcript_variant` leaves out `protein_coding` alone
    /// (`Utils/Constants.pm:1205-1208`). Ensembl VEP 116.3 on a GFF3 transcript of that
    /// biotype with no CDS line writes
    /// `NMD_transcript_variant,non_coding_transcript_variant` on the first two bases of
    /// an intron, and `intron_variant` beside them inside it, for `<DEL>`, `<DEL:ME>`,
    /// `<CN0>`, `<DUP>`, `<DUP:TANDEM>`, `<CN2>`, `<INS>`, `<INS:ME>`, `<CNV>`, `<INV>`
    /// and `<BND>`, the one-base and the pair forms of both insertions included. Over
    /// an exon it writes `non_coding_transcript_exon_variant,NMD_transcript_variant`
    /// with the class's direction term and no non-coding context term.
    #[test]
    fn an_nmd_transcript_without_a_translation_takes_both_context_terms() {
        let mut nmd = crate::test_helpers::make_test_transcript();
        nmd.biotype = "nonsense_mediated_decay".into();
        nmd.coding_region_start = None;
        nmd.coding_region_end = None;
        nmd.translation = None;
        nmd.protein_id = None;
        if let Some(mapper) = nmd.vefc.as_mut().and_then(|v| v.mapper.as_mut()) {
            mapper.cdna_coding_start = 0;
            mapper.cdna_coding_end = 0;
        }
        let both = ["NMD_transcript_variant", "non_coding_transcript_variant"];
        let intronic = [
            "NMD_transcript_variant",
            "intron_variant",
            "non_coding_transcript_variant",
        ];
        // Intron 1 of the test transcript is 25_000_300-25_001_999; a span whose start
        // is one past its end is the flank pair of a record without a span.
        for (class, alt, direction) in symbolic_classes() {
            let name = String::from_utf8_lossy(alt);
            for (start, end) in [
                (25_000_300, 25_000_301),
                (25_000_300, 25_000_300),
                (25_001_998, 25_001_999),
                (25_000_301, 25_000_300),
            ] {
                assert_eq!(
                    symbolic_span_terms(&nmd, class, alt, start, end),
                    both,
                    "{name} {start}-{end}"
                );
            }
            for (start, end) in [(25_001_000, 25_001_100), (25_001_001, 25_001_000)] {
                assert_eq!(
                    symbolic_span_terms(&nmd, class, alt, start, end),
                    intronic,
                    "{name} {start}-{end}"
                );
            }
            let mut over_an_exon = with_direction(direction, "non_coding_transcript_exon_variant");
            over_an_exon.push("NMD_transcript_variant".to_string());
            over_an_exon.sort();
            assert_eq!(
                symbolic_span_terms(&nmd, class, alt, 25_002_050, 25_002_100),
                over_an_exon,
                "{name} over an exon"
            );
        }
    }

    /// A breakend span that earns `feature_truncation` carries it without the default
    /// term, which stands only on a row with no other
    /// (`BaseVariationFeatureOverlapAllele.pm:285`).
    #[test]
    fn a_truncating_breakend_span_on_the_splice_bases_carries_no_default_term() {
        let tx = crate::test_helpers::make_test_transcript();
        let mut v = InputVariant::new(
            "21".into(),
            25_000_300,
            25_000_301,
            b"N".to_vec(),
            b"<BND>".to_vec(),
        );
        v.variant_class = VariantClass::Translocation;
        v.is_structural = true;
        v.sv_end = Some(25_000_301);
        v.is_single_breakend = true;
        v.mate_id = Some("mate".into());
        let tc = calculate_sv_consequences(&v, &tx, 5000, 5000).expect("inside the transcript");
        assert_eq!(
            tc.consequences.to_vec(),
            vec![Consequence::FeatureTruncation]
        );
    }
}
