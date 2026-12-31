// Copyright (c) 2026-present Natera, Inc.
// Licensed under the Apache License, Version 2.0 (see LICENSE).

//! Copy number variation (`<CNV>`, `<CN0>`–`<CN9>`, `<CPX>`) consequence calculation.
//!
//! Ensembl VEP's `Parser.pm:702-709` classifies CN alleles by their structural effect:
//!
//! - **CN0** → deletion class: transcript_ablation if fully contained, otherwise
//!   feature_truncation + regional consequences (like `<DEL>`).
//! - **CN2** → duplication class: transcript_amplification if fully contained,
//!   otherwise feature_elongation + regional consequences (like `<DUP>`).
//! - **CN1, CN3–CN9, generic `<CNV>`** → copy_number_variation class: regional
//!   overlap consequences and start_lost only. No
//!   feature_truncation/elongation/amplification/ablation.
//!
//! `Parser.pm` is `Bio/EnsEMBL/VEP/Parser.pm` in ensembl-vep release/116; the other
//! Ensembl VEP source citations name modules of ensembl-variation release/116
//! (`Bio/EnsEMBL/Variation/...`, `Config.pm` being `Utils/Config.pm`).

use super::{
    engulfed_transcript_row_terms, frameshift_intron_span, insertion::structural_start_lost,
    is_mature_mirna_sv, overlaps_any_exon, overlaps_any_intron_trimmed, overlaps_cds_exon,
    overlaps_five_prime_utr, overlaps_polypyrimidine_tract, overlaps_three_prime_utr,
    structural_stop_lost,
};
use smallvec::{smallvec, SmallVec};
use std::sync::Arc;
use vep_core::consequence::{Consequence, ConsequenceList, Impact, TranscriptConsequence};
use vep_core::coordinate::Strand;
use vep_core::transcript::Transcript;
use vep_core::variant::{InputVariant, VariantClass};

/// Structural effect class inferred from the ALT allele, matching Ensembl VEP's
/// `Parser.pm` classification of CN alleles.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum CopyNumberClass {
    /// CN0: deletion (0 copies), same behavior as `<DEL>`
    Deletion,
    /// CN2: duplication (2 copies), same behavior as `<DUP>`
    Duplication,
    /// CN1, CN3–CN9, generic `<CNV>`: ambiguous copy number variation
    Generic,
}

/// Whether the record's copy number is the duplication shape (`<CN2>`), the one
/// copy-number allele this module reads as a `copy_number_gain`
/// (`Utils/VariationEffect.pm:246-256`).
pub(super) fn is_copy_number_gain(variant: &InputVariant) -> bool {
    parse_copy_number(variant) == CopyNumberClass::Duplication
}

/// Whether the record's copy number is the deletion shape (`<CN0>`), the one
/// copy-number allele this module reads as a `deletion`
/// (`Utils/VariationEffect.pm:205-213`).
pub(super) fn is_copy_number_loss(variant: &InputVariant) -> bool {
    parse_copy_number(variant) == CopyNumberClass::Deletion
}

/// The copy-number reading of a variant annotated as a copy number variation.
///
/// A variant that carries its record's SO term belongs to a `copy_number_variation`
/// record, and Ensembl VEP's `deletion` and `duplication` predicates test that
/// `class_SO_term` alone (VariationEffect.pm), so `<CN0>` beside `<CN2>` is neither
/// a deletion nor a duplication. The ALT bytes decide only for a variant built
/// without a record term: CN0 → Deletion, CN2 → Duplication, everything else → Generic.
fn parse_copy_number(variant: &InputVariant) -> CopyNumberClass {
    if variant.record_so_term.is_some() {
        return CopyNumberClass::Generic;
    }
    // The raw alt allele bytes, not display_allele(), which returns the SO term for SVs.
    let alt = String::from_utf8_lossy(variant.alt_allele());
    let upper = alt.to_ascii_uppercase();

    if upper.starts_with("<CN") && upper.ends_with('>') {
        let inner = &upper[3..upper.len() - 1]; // strip "<CN" and ">"
        let num_str = inner.strip_prefix('=').unwrap_or(inner);
        if let Ok(cn) = num_str.parse::<u32>() {
            return match cn {
                0 => CopyNumberClass::Deletion,
                2 => CopyNumberClass::Duplication,
                _ => CopyNumberClass::Generic,
            };
        }
    }

    CopyNumberClass::Generic
}

/// Calculate consequences for a copy number variant against a transcript.
///
/// CNVs use span-based overlap (start to sv_end) like deletions/duplications.
/// The specific consequences depend on the inferred copy number class.
pub(crate) fn calculate(
    variant: &InputVariant,
    transcript: &Arc<Transcript>,
    upstream_distance: u64,
    downstream_distance: u64,
) -> Option<TranscriptConsequence> {
    let sv_start = variant.start;
    let sv_end = variant.sv_end.unwrap_or(variant.end);

    let tx_start = transcript.start;
    let tx_end = transcript.end;

    if sv_end < tx_start.saturating_sub(upstream_distance.max(downstream_distance))
        || sv_start > tx_end.saturating_add(upstream_distance.max(downstream_distance))
    {
        return None;
    }

    let cn_class = parse_copy_number(variant);

    let fully_contains = sv_start <= tx_start && sv_end >= tx_end;

    // mature_miRNA_variant is tier 2 in Ensembl VEP's OverlapConsequence table
    // (Config.pm rank 24). For a complete-overlap SV `_bvfo_preds`
    // (BaseVariationFeatureOverlapAllele.pm:465-477) sets only
    // `complete_overlap`/`within_feature`/<biotype>, so the miRNA predicate is
    // never skipped, and `get_all_OverlapConsequences` (lines 267/277-279)
    // records `assigned_tier = 2` and stops before every tier-3 term: Ensembl VEP
    // emits mature_miRNA_variant alone for a CNV containing a miRNA transcript.
    if is_mature_mirna_sv(transcript, sv_start, sv_end) {
        return Some(build_consequence(
            transcript,
            smallvec![Consequence::MatureMirnaVariant],
            Impact::MODIFIER,
            None,
        ));
    }

    if cn_class == CopyNumberClass::Deletion && fully_contains {
        return Some(build_consequence(
            transcript,
            smallvec![Consequence::TranscriptAblation],
            Impact::HIGH,
            None,
        ));
    }

    if cn_class == CopyNumberClass::Duplication && fully_contains {
        return Some(build_consequence(
            transcript,
            smallvec![Consequence::TranscriptAmplification],
            Impact::HIGH,
            None,
        ));
    }

    // For generic CNVs (CN1, CN3–CN9, <CNV>, <CPX>) that fully contain the
    // transcript, Ensembl VEP runs only the biotype-gated context predicates.
    if fully_contains {
        let consequences = engulfed_transcript_row_terms(transcript, sv_start, sv_end);
        let impact = consequences
            .first()
            .map(|c| c.impact())
            .unwrap_or(Impact::MODIFIER);
        return Some(build_consequence(transcript, consequences, impact, None));
    }

    if sv_end < tx_start || sv_start > tx_end {
        return compute_upstream_downstream(
            transcript,
            sv_start,
            sv_end,
            upstream_distance,
            downstream_distance,
        );
    }

    let mut consequences: ConsequenceList = SmallVec::new();
    let is_deletion = cn_class == CopyNumberClass::Deletion;
    let is_duplication = cn_class == CopyNumberClass::Duplication;

    // Ensembl VEP predicates (only for CN0=deletion and CN2=duplication classes):
    // feature_truncation = within_cdna AND (partial_overlap OR complete_within) AND deletion
    // feature_elongation = within_cdna AND complete_within_feature AND duplication
    // `within_cdna` holds for an exonic span and for one wholly inside a frameshift
    // intron, which takes the terms of `frameshift_intron_span` in place of the
    // exon and intron tests below.
    let frameshift_intron = frameshift_intron_span(transcript, sv_start, sv_end);
    let within_cdna =
        overlaps_any_exon(transcript, sv_start, sv_end) || frameshift_intron.is_some();
    let complete_within = sv_start >= tx_start && sv_end <= tx_end;
    let extends_beyond = sv_start < tx_start || sv_end > tx_end;

    if is_deletion && within_cdna && (extends_beyond || complete_within) {
        consequences.push(Consequence::FeatureTruncation);
    }
    if is_duplication && within_cdna && complete_within {
        consequences.push(Consequence::FeatureElongation);
    }

    // `stop_lost` carries `include {coding => 1}`, so the codon window is tested
    // only for a span the `coding` pre-predicate admits: one that overlaps the
    // coding region and an exon. A deletion inside an intron that splits the
    // stop codon reaches the window but is `non_coding`. Ensembl VEP's
    // structural `stop_lost` reads no flag and no base, `partial_codon` being
    // its only completeness test (`Utils/VariationEffect.pm:1240, 1268-1280`);
    // here a `<CN0>` loses a stop codon only where one stands at the coding end
    // and the span takes a base of it (`structural_stop_lost`).
    if is_deletion && structural_stop_lost(transcript, sv_start, sv_end) {
        consequences.push(Consequence::StopLost);
    }

    let is_coding = transcript.has_cds();

    if is_coding {
        // A VCF record of a type Ensembl VEP lacks, `<CPX>` among them, is one it
        // skips, and its row claims overlap alone (`docs/divergences/defect-c.md`);
        // the same type in the Ensembl format is annotated.
        let claims_overlap_alone =
            variant.variant_class == VariantClass::ComplexStructural && variant.vep_skip;
        if !claims_overlap_alone && structural_start_lost(transcript, sv_start, sv_end) {
            consequences.push(Consequence::StartLost);
        }

        // A complete and an incomplete CDS get the same term.
        if overlaps_cds_exon(transcript, sv_start, sv_end)
            || frameshift_intron.is_some_and(|span| span.coding)
        {
            consequences.push(Consequence::CodingSequenceVariant);
        }

        if overlaps_five_prime_utr(transcript, sv_start, sv_end)
            || frameshift_intron.is_some_and(|span| span.five_prime_utr)
        {
            consequences.push(Consequence::FivePrimeUtrVariant);
        }

        if overlaps_three_prime_utr(transcript, sv_start, sv_end)
            || frameshift_intron.is_some_and(|span| span.three_prime_utr)
        {
            consequences.push(Consequence::ThreePrimeUtrVariant);
        }
    }

    // Exon overlap for non-coding transcripts.
    // mature_miRNA overlap already returned above (tier-2 short-circuit), so any
    // transcript reaching here is not a mature-miRNA hit.
    if !is_coding && overlaps_any_exon(transcript, sv_start, sv_end) {
        consequences.push(Consequence::NonCodingTranscriptExonVariant);
    }

    // Intron overlap on Ensembl's trimmed boundaries: `_intron_effects` sets
    // `intronic` with `overlap($r_start, $r_end, $intron_start + 2, $intron_end - 2)`
    // (`BaseTranscriptVariationAllele.pm:143-150`), so an SV touching only the four
    // invariant donor/acceptor bases gets no `intron_variant`.
    if overlaps_any_intron_trimmed(transcript, sv_start, sv_end) {
        consequences.push(Consequence::IntronVariant);
    }
    if overlaps_polypyrimidine_tract(transcript, sv_start, sv_end) {
        consequences.push(Consequence::SplicePolypyrimidineTractVariant);
    }

    // Context term for a transcript without a translation, whatever its biotype, added
    // beside intron_variant and the splice terms and withheld when
    // non_coding_transcript_exon_variant or mature_miRNA_variant is present: Ensembl VEP's
    // `within_non_coding_gene` (`Utils/VariationEffect.pm:495-500`) excludes the mature
    // miRNA and non-coding exon hits.
    if !is_coding
        && !consequences.iter().any(|c| {
            matches!(
                c,
                Consequence::NonCodingTranscriptExonVariant | Consequence::MatureMirnaVariant
            )
        })
    {
        consequences.push(Consequence::NonCodingTranscriptVariant);
    }

    // NMD transcript context is always added alongside other consequences.
    if transcript.facts().is_nmd {
        consequences.push(Consequence::NmdTranscriptVariant);
    }

    // A row no predicate claims carries Ensembl VEP's default term,
    // `intergenic_variant` (`BaseVariationFeatureOverlapAllele.pm:285`).
    if consequences.is_empty() {
        consequences.push(Consequence::IntergenicVariant);
    }

    consequences.sort_by_key(|c| c.rank());
    consequences.dedup();

    let impact = consequences
        .first()
        .map(|c| c.impact())
        .unwrap_or(Impact::MODIFIER);

    Some(build_consequence(transcript, consequences, impact, None))
}

/// Compute upstream/downstream gene variant consequence.
fn compute_upstream_downstream(
    transcript: &Arc<Transcript>,
    sv_start: u64,
    sv_end: u64,
    upstream_distance: u64,
    downstream_distance: u64,
) -> Option<TranscriptConsequence> {
    let tx_start = transcript.start;
    let tx_end = transcript.end;

    let consequence;
    let distance;

    match transcript.strand {
        Strand::Forward => {
            if sv_end < tx_start && tx_start.saturating_sub(sv_end) <= upstream_distance {
                consequence = Consequence::UpstreamGeneVariant;
                distance = tx_start - sv_end;
            } else if sv_start > tx_end && sv_start.saturating_sub(tx_end) <= downstream_distance {
                consequence = Consequence::DownstreamGeneVariant;
                distance = sv_start - tx_end;
            } else {
                return None;
            }
        }
        Strand::Reverse => {
            if sv_start > tx_end && sv_start.saturating_sub(tx_end) <= upstream_distance {
                consequence = Consequence::UpstreamGeneVariant;
                distance = sv_start - tx_end;
            } else if sv_end < tx_start && tx_start.saturating_sub(sv_end) <= downstream_distance {
                consequence = Consequence::DownstreamGeneVariant;
                distance = tx_start - sv_end;
            } else {
                return None;
            }
        }
    }

    Some(build_consequence(
        transcript,
        smallvec![consequence],
        Impact::MODIFIER,
        Some(distance),
    ))
}

/// Build a `TranscriptConsequence` from common transcript fields.
fn build_consequence(
    transcript: &Arc<Transcript>,
    consequences: ConsequenceList,
    impact: Impact,
    distance: Option<u64>,
) -> TranscriptConsequence {
    let mut consequence = TranscriptConsequence::for_transcript(transcript);
    consequence.consequences = consequences;
    consequence.impact = impact;
    consequence.distance = distance;
    consequence
}

#[cfg(test)]
mod tests {
    use super::*;
    // Shared with `sv::tests` so the tier-ordering fixture has one definition.
    //
    use crate::sv::tests::make_mature_mirna_transcript;
    use crate::test_helpers::make_test_transcript;
    use vep_core::consequence::FeatureType;
    use vep_core::variant::VariantClass;

    /// `super::calculate` on a transcript the test owns: the row shares a copy of
    /// it, as the index shares its handle.
    fn calculate(
        variant: &InputVariant,
        transcript: &Transcript,
        upstream_distance: u64,
        downstream_distance: u64,
    ) -> Option<TranscriptConsequence> {
        super::calculate(
            variant,
            &Arc::new(transcript.clone()),
            upstream_distance,
            downstream_distance,
        )
    }

    /// Helper: build a CNV variant with specified alt allele and sv_end.
    fn make_cnv(alt: &[u8], start: u64, sv_end: u64) -> InputVariant {
        let mut v = InputVariant::new("21".into(), start, sv_end, b"N".to_vec(), alt.to_vec());
        v.variant_class = VariantClass::CopyNumberVariation;
        v.is_structural = true;
        v.sv_end = Some(sv_end);
        v
    }

    // --- Test transcript layout (from make_test_transcript) ---
    // Transcript: chr21:25_000_000 - 25_006_000, forward strand, protein_coding
    // Exon 1:   25_000_000 - 25_000_299
    // Intron 1: 25_000_300 - 25_001_999
    // Exon 2:   25_002_000 - 25_002_299
    // Intron 2: 25_002_300 - 25_003_999
    // Exon 3:   25_004_000 - 25_006_000
    // CDS: 25_000_050 - 25_004_299
    // 5' UTR: 25_000_000 - 25_000_049
    // 3' UTR: 25_004_300 - 25_006_000

    /// The miRNA tier-2 short-circuit.
    ///
    /// A generic `<CNV>` that fully contains a miRNA transcript must produce
    /// `mature_miRNA_variant` alone, not `non_coding_transcript_variant`.
    ///
    /// Ensembl VEP mechanism: `mature_miRNA_variant` is tier 2 (Config.pm rank 24). For a
    /// complete-overlap SV, `_bvfo_preds`
    /// (BaseVariationFeatureOverlapAllele.pm:465-477) emits only
    /// `complete_overlap`/`within_feature`/<biotype>, so the miRNA predicate is not
    /// skipped by `_skip_oc`; `get_all_OverlapConsequences` then sets
    /// `assigned_tier = 2` and stops before the tier-3 context terms.
    #[test]
    fn test_cnv_fully_containing_mirna_gives_mature_mirna_only() {
        let tx = make_mature_mirna_transcript();
        // CNV strictly contains the whole transcript (25_000_000-25_000_100).
        let v = make_cnv(b"<CNV>", 24_999_000, 25_001_000);
        let tc = calculate(&v, &tx, 5000, 5000).expect("CNV must annotate the miRNA transcript");
        assert_eq!(
            tc.consequences.to_vec(),
            vec![Consequence::MatureMirnaVariant],
            "CNV fully containing a mature miRNA must be mature_miRNA_variant ALONE \
             (Ensembl VEP tier-2 short-circuit), got: {:?}",
            tc.consequences
        );
        assert!(
            !tc.consequences
                .contains(&Consequence::NonCodingTranscriptVariant),
            "must not emit the tier-3 non_coding_transcript_variant context term"
        );
    }

    /// The miRNA tier-2 short-circuit, CN0 (deletion-class) variant.
    ///
    /// The tier-2 miRNA short-circuit outranks even `transcript_ablation` (tier 1
    /// but gated on `deletion => 1, complete_overlap => 1`): Ensembl VEP's output
    /// for a CN0 fully covering a mature miRNA is `mature_miRNA_variant`, because
    /// the miRNA OC is reached and pins the tier before the ablation candidate is
    /// accepted for a non-coding feature.
    ///
    /// With ablation checked first this assert fails with `[TranscriptAblation]`.
    #[test]
    fn test_cn0_fully_containing_mirna_gives_mature_mirna_not_ablation() {
        let tx = make_mature_mirna_transcript();
        let v = make_cnv(b"<CN0>", 24_999_000, 25_001_000);
        let tc = calculate(&v, &tx, 5000, 5000).expect("CN0 must annotate the miRNA transcript");
        assert_eq!(
            tc.consequences.to_vec(),
            vec![Consequence::MatureMirnaVariant],
            "CN0 fully containing a mature miRNA must be mature_miRNA_variant alone, got: {:?}",
            tc.consequences
        );
        assert!(
            !tc.consequences.contains(&Consequence::TranscriptAblation),
            "must not emit transcript_ablation for a mature-miRNA hit"
        );
    }

    /// Guard: a CNV fully containing a miRNA transcript but missing the mature
    /// subfeature window still uses the tier-3 context term. This pins the rule to
    /// the mature-miRNA window rather than to the miRNA biotype.
    #[test]
    fn test_cnv_containing_mirna_tx_without_mature_overlap_uses_context_term() {
        let mut tx = make_mature_mirna_transcript();
        // Move the mature window off the transcript so is_mature_mirna_sv is false.
        tx.attributes[0].value = "5000-5010".into();
        let v = make_cnv(b"<CNV>", 24_999_000, 25_001_000);
        let tc = calculate(&v, &tx, 5000, 5000).expect("CNV must annotate the transcript");
        assert_eq!(
            tc.consequences.to_vec(),
            vec![Consequence::NonCodingTranscriptVariant],
            "no mature-miRNA overlap => tier-3 non_coding_transcript_variant, got: {:?}",
            tc.consequences
        );
    }

    /// A generic `<CNV>` engulfing a translated `IG_V_gene` transcript lands on Ensembl VEP's
    /// `intergenic_variant` fallthrough; the transcript row is still written.
    #[test]
    fn test_generic_cnv_engulfing_translated_ig_v_gene_is_intergenic_variant() {
        let mut tx = make_test_transcript();
        tx.biotype = "IG_V_gene".into();
        let v = make_cnv(b"<CNV>", 24_999_000, 25_007_000);
        let tc = calculate(&v, &tx, 5000, 5000).expect("CNV must annotate the transcript");
        assert_eq!(
            tc.consequences.to_vec(),
            vec![Consequence::IntergenicVariant]
        );
        assert_eq!(tc.impact, Impact::MODIFIER);
        assert_eq!(tc.transcript_id(), "ENST00000000001");
    }

    #[test]
    fn test_parse_copy_number_cn0() {
        let v = make_cnv(b"<CN0>", 100, 200);
        assert_eq!(parse_copy_number(&v), CopyNumberClass::Deletion);
    }

    #[test]
    fn test_parse_copy_number_cn1() {
        let v = make_cnv(b"<CN1>", 100, 200);
        assert_eq!(parse_copy_number(&v), CopyNumberClass::Generic);
    }

    #[test]
    fn test_parse_copy_number_cn2() {
        let v = make_cnv(b"<CN2>", 100, 200);
        assert_eq!(parse_copy_number(&v), CopyNumberClass::Duplication);
    }

    #[test]
    fn test_parse_copy_number_cn3_gain() {
        let v = make_cnv(b"<CN3>", 100, 200);
        assert_eq!(parse_copy_number(&v), CopyNumberClass::Generic);
    }

    #[test]
    fn test_parse_copy_number_cn9_gain() {
        let v = make_cnv(b"<CN9>", 100, 200);
        assert_eq!(parse_copy_number(&v), CopyNumberClass::Generic);
    }

    #[test]
    fn test_parse_copy_number_generic_cnv() {
        let v = make_cnv(b"<CNV>", 100, 200);
        assert_eq!(parse_copy_number(&v), CopyNumberClass::Generic);
    }

    /// A `<CN0>` allele of a `copy_number_variation` record keeps the record's
    /// reading: Ensembl VEP's `deletion` predicate tests the record's `class_SO_term`
    /// alone (VariationEffect.pm `deletion`, `copy_number_loss`), so the allele's
    /// own copy number never makes it a deletion. Ensembl VEP 116.3 writes
    /// `coding_sequence_variant,3_prime_UTR_variant` and `IMPACT=MODIFIER` on both
    /// rows of `21 30165840 multi_cn0_cn2 N <CN0>,<CN2>` against ENST00000286808 in
    /// the GRCh38-release116 golden corpus, never `feature_truncation`.
    #[test]
    fn a_record_term_makes_every_allele_generic() {
        let mut v = make_cnv(b"<CN0>", 24_999_000, 25_007_000);
        v.record_so_term = Some("copy_number_variation".into());
        assert_eq!(parse_copy_number(&v), CopyNumberClass::Generic);
        let tc = calculate(&v, &make_test_transcript(), 5000, 5000).unwrap();
        assert_eq!(
            tc.consequences.to_vec(),
            vec![Consequence::CodingTranscriptVariant]
        );
        assert_eq!(tc.impact, Impact::MODIFIER);
    }

    #[test]
    fn test_cn0_full_containment_transcript_ablation() {
        let tx = make_test_transcript();
        let v = make_cnv(b"<CN0>", 24_999_000, 25_007_000);
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_some());
        let tc = result.unwrap();
        assert_eq!(
            tc.consequences.to_vec(),
            vec![Consequence::TranscriptAblation]
        );
        assert_eq!(tc.impact, Impact::HIGH);
    }

    #[test]
    fn test_cn0_exact_boundaries_transcript_ablation() {
        let tx = make_test_transcript();
        let v = make_cnv(b"<CN0>", 25_000_000, 25_006_000);
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_some());
        let tc = result.unwrap();
        assert_eq!(
            tc.consequences.to_vec(),
            vec![Consequence::TranscriptAblation]
        );
        assert_eq!(tc.impact, Impact::HIGH);
    }

    #[test]
    fn test_cn0_partial_cds_overlap_feature_truncation() {
        let tx = make_test_transcript();
        let v = make_cnv(b"<CN0>", 25_001_500, 25_003_000);
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_some());
        let tc = result.unwrap();
        assert!(
            tc.consequences.contains(&Consequence::FeatureTruncation),
            "CN0 partial CDS overlap should produce feature_truncation, got: {:?}",
            tc.consequences
        );
        assert!(
            tc.consequences
                .contains(&Consequence::CodingSequenceVariant),
            "Should have coding_sequence_variant"
        );
        assert!(
            tc.consequences.contains(&Consequence::IntronVariant),
            "Should overlap introns too"
        );
        assert_eq!(tc.impact, Impact::HIGH);
    }

    #[test]
    fn test_cn2_full_containment_transcript_amplification() {
        // CN2 is classified as duplication in Ensembl VEP, so it gets
        // transcript_amplification when fully containing.
        let tx = make_test_transcript();
        let v = make_cnv(b"<CN2>", 24_999_000, 25_007_000);
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_some());
        let tc = result.unwrap();
        assert_eq!(
            tc.consequences.to_vec(),
            vec![Consequence::TranscriptAmplification]
        );
        assert_eq!(tc.impact, Impact::HIGH);
    }

    #[test]
    fn test_cn3_full_containment_context_term_only() {
        // CN3 is generic copy_number_variation in Ensembl VEP, so it gets the context
        // term only when fully containing (no transcript_amplification).
        let tx = make_test_transcript();
        let v = make_cnv(b"<CN3>", 24_999_000, 25_007_000);
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_some());
        let tc = result.unwrap();
        assert_eq!(
            tc.consequences.to_vec(),
            vec![Consequence::CodingTranscriptVariant]
        );
    }

    #[test]
    fn test_cn4_partial_cds_overlap_no_feature_elongation() {
        // CN4 is generic: no feature_elongation (only CN2 gets that).
        let tx = make_test_transcript();
        let v = make_cnv(b"<CN4>", 25_001_500, 25_003_000);
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_some());
        let tc = result.unwrap();
        assert!(
            !tc.consequences.contains(&Consequence::FeatureElongation),
            "CN4 should not produce feature_elongation, got: {:?}",
            tc.consequences
        );
    }

    #[test]
    fn test_generic_cnv_fully_contains_coding_transcript() {
        // Generic CNV (unknown copy number) that fully contains a coding transcript.
        // Ensembl VEP: coding_transcript_variant as the sole consequence.
        let tx = make_test_transcript();
        let v = make_cnv(b"<CNV>", 24_999_000, 25_007_000);
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_some());
        let tc = result.unwrap();
        assert_eq!(
            tc.consequences.to_vec(),
            vec![Consequence::CodingTranscriptVariant],
            "Generic CNV fully containing coding transcript should produce coding_transcript_variant only, got: {:?}",
            tc.consequences
        );
    }

    /// Ensembl VEP's structural `start_lost` tests no variant class
    /// (`Utils/VariationEffect.pm:886-896`), so a copy number variation over the
    /// start codon, 25_000_050-25_000_052, carries the term whatever its copies, and
    /// so does the word `CPX` of an Ensembl-format record; a `<CPX>` of a VCF record,
    /// which Ensembl VEP skips, keeps its overlap terms alone.
    #[test]
    fn a_copy_number_variation_over_the_start_codon_is_start_lost() {
        let tx = make_test_transcript();
        for alt in [&b"<CNV>"[..], b"<CN0>", b"<CN2>", b"<CN3>"] {
            let row = calculate(&make_cnv(alt, 25_000_040, 25_000_100), &tx, 5000, 5000)
                .expect("the record's row");
            assert!(row.consequences.contains(&Consequence::StartLost));
            assert_eq!(row.impact, Impact::HIGH);
        }
        let mut complex = make_cnv(b"CPX", 25_000_040, 25_000_100);
        complex.variant_class = VariantClass::ComplexStructural;
        let row = calculate(&complex, &tx, 5000, 5000).expect("the record's row");
        assert_eq!(
            row.consequences.to_vec(),
            [
                Consequence::StartLost,
                Consequence::CodingSequenceVariant,
                Consequence::FivePrimeUtrVariant
            ]
        );
        complex.vep_skip = true;
        let row = calculate(&complex, &tx, 5000, 5000).expect("the record's row");
        assert_eq!(
            row.consequences.to_vec(),
            [
                Consequence::CodingSequenceVariant,
                Consequence::FivePrimeUtrVariant
            ]
        );
    }

    #[test]
    fn test_generic_cnv_partial_cds_and_intron() {
        let tx = make_test_transcript();
        let v = make_cnv(b"<CNV>", 25_000_100, 25_001_500);
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_some());
        let tc = result.unwrap();
        assert!(tc
            .consequences
            .contains(&Consequence::CodingSequenceVariant));
        assert!(tc.consequences.contains(&Consequence::IntronVariant));
        assert_eq!(tc.impact, Impact::MODIFIER);
    }

    #[test]
    fn test_generic_cnv_intron_only() {
        let tx = make_test_transcript();
        let v = make_cnv(b"<CNV>", 25_000_500, 25_001_500);
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_some());
        let tc = result.unwrap();
        assert!(
            tc.consequences.contains(&Consequence::IntronVariant),
            "Intron-only CNV should have intron_variant, got: {:?}",
            tc.consequences
        );
    }

    #[test]
    fn test_generic_cnv_5prime_utr() {
        let tx = make_test_transcript();
        let v = make_cnv(b"<CNV>", 25_000_010, 25_000_040);
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_some());
        let tc = result.unwrap();
        assert!(
            tc.consequences.contains(&Consequence::FivePrimeUtrVariant),
            "Should have 5_prime_UTR_variant, got: {:?}",
            tc.consequences
        );
    }

    #[test]
    fn test_generic_cnv_3prime_utr() {
        let tx = make_test_transcript();
        let v = make_cnv(b"<CNV>", 25_004_500, 25_005_000);
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_some());
        let tc = result.unwrap();
        assert!(
            tc.consequences.contains(&Consequence::ThreePrimeUtrVariant),
            "Should have 3_prime_UTR_variant, got: {:?}",
            tc.consequences
        );
    }

    #[test]
    fn test_cnv_upstream() {
        let tx = make_test_transcript();
        let v = make_cnv(b"<CNV>", 24_996_000, 24_998_000);
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_some());
        let tc = result.unwrap();
        assert_eq!(
            tc.consequences.to_vec(),
            vec![Consequence::UpstreamGeneVariant]
        );
        assert_eq!(tc.impact, Impact::MODIFIER);
        assert_eq!(tc.distance, Some(2000));
    }

    #[test]
    fn test_cnv_downstream() {
        let tx = make_test_transcript();
        let v = make_cnv(b"<CNV>", 25_007_000, 25_009_000);
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_some());
        let tc = result.unwrap();
        assert_eq!(
            tc.consequences.to_vec(),
            vec![Consequence::DownstreamGeneVariant]
        );
        assert_eq!(tc.impact, Impact::MODIFIER);
        assert_eq!(tc.distance, Some(1000));
    }

    #[test]
    fn test_cnv_beyond_upstream_distance_returns_none() {
        let tx = make_test_transcript();
        let v = make_cnv(b"<CNV>", 24_990_000, 24_993_000);
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_none());
    }

    #[test]
    fn test_cnv_non_coding_transcript() {
        let mut tx = make_test_transcript();
        tx.biotype = "lncRNA".into();
        tx.coding_region_start = None;
        tx.coding_region_end = None;
        tx.translation = None;
        tx.protein_id = None;

        let v = make_cnv(b"<CNV>", 25_000_050, 25_000_200);
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_some());
        let tc = result.unwrap();
        assert!(
            tc.consequences
                .contains(&Consequence::NonCodingTranscriptExonVariant),
            "Non-coding exon overlap should have non_coding_transcript_exon_variant, got: {:?}",
            tc.consequences
        );
    }

    #[test]
    fn test_cnv_non_coding_intron_only() {
        let mut tx = make_test_transcript();
        tx.biotype = "lncRNA".into();
        tx.coding_region_start = None;
        tx.coding_region_end = None;
        tx.translation = None;
        tx.protein_id = None;

        let v = make_cnv(b"<CNV>", 25_000_500, 25_001_500);
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_some());
        let tc = result.unwrap();
        assert!(tc.consequences.contains(&Consequence::IntronVariant));
        assert!(tc
            .consequences
            .contains(&Consequence::NonCodingTranscriptVariant));
    }

    #[test]
    fn test_cnv_consequence_fields() {
        let tx = make_test_transcript();
        let v = make_cnv(b"<CNV>", 25_000_100, 25_001_500);
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert_eq!(tc.transcript_id(), "ENST00000000001");
        assert_eq!(tc.gene_id(), "ENSG00000000001");
        assert_eq!(tc.gene_symbol(), Some("TEST1"));
        assert_eq!(tc.strand, 1);
        assert!(tc.canonical);
        assert_eq!(tc.biotype(), Some("protein_coding"));
        assert_eq!(tc.feature_type, FeatureType::Transcript);
        assert!(tc.cdna_position.is_none());
        assert!(tc.cds_position.is_none());
        assert!(tc.protein_position.is_none());
        assert!(tc.amino_acids.is_none());
        assert!(tc.codons.is_none());
    }

    #[test]
    fn test_cn0_overlapping_stop_codon_has_stop_lost() {
        let tx = crate::concordance_tests::make_transcript_with_terminal_stop();
        // The coding region ends at 25_004_298 on a stop codon, 25_004_296-25_004_298.
        let v = make_cnv(b"<CN0>", 25_004_200, 25_005_000);
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_some());
        let tc = result.unwrap();
        assert!(
            tc.consequences.contains(&Consequence::StopLost),
            "CN0 overlapping stop codon should have stop_lost, got: {:?}",
            tc.consequences
        );
        assert!(tc.consequences.contains(&Consequence::FeatureTruncation));
    }

    #[test]
    fn test_cnv_no_sv_end_uses_variant_end() {
        let tx = make_test_transcript();
        let mut v = InputVariant::new(
            "21".into(),
            25_000_100,
            25_001_500,
            b"N".to_vec(),
            b"<CNV>".to_vec(),
        );
        v.variant_class = VariantClass::CopyNumberVariation;
        v.is_structural = true;
        v.sv_end = None;
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_some());
    }

    #[test]
    fn test_consequences_sorted_by_rank() {
        let tx = make_test_transcript();
        // CN0 partial CDS overlap => feature_truncation + coding_sequence_variant + intron_variant
        let v = make_cnv(b"<CN0>", 25_001_500, 25_003_000);
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        // feature_truncation (rank 10) < coding_sequence_variant (rank 23) < intron_variant (rank 28)
        let ranks: Vec<u32> = tc.consequences.iter().map(|c| c.rank()).collect();
        let mut sorted_ranks = ranks.clone();
        sorted_ranks.sort();
        assert_eq!(ranks, sorted_ranks, "Consequences should be sorted by rank");
    }

    #[test]
    fn test_cnv_reverse_strand_upstream() {
        let mut tx = make_test_transcript();
        tx.strand = Strand::Reverse;
        // For reverse strand, upstream is past the genomic end
        let v = make_cnv(b"<CNV>", 25_007_000, 25_009_000);
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_some());
        let tc = result.unwrap();
        assert_eq!(
            tc.consequences.to_vec(),
            vec![Consequence::UpstreamGeneVariant]
        );
        assert_eq!(tc.distance, Some(1000));
    }

    #[test]
    fn test_cnv_reverse_strand_downstream() {
        let mut tx = make_test_transcript();
        tx.strand = Strand::Reverse;
        // For reverse strand, downstream is before the genomic start
        let v = make_cnv(b"<CNV>", 24_996_000, 24_998_000);
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_some());
        let tc = result.unwrap();
        assert_eq!(
            tc.consequences.to_vec(),
            vec![Consequence::DownstreamGeneVariant]
        );
        assert_eq!(tc.distance, Some(2000));
    }

    /// A `<CN0>` loss inside the intron that splits the stop codon (cDNA 599..601,
    /// the coding region ending on the first base of exon 3): no `stop_lost`,
    /// because the span overlaps no exon and Ensembl VEP's `coding` pre-predicate, which
    /// `stop_lost` requires, is unset; reaching the exonic codon base sets it.
    #[test]
    fn test_cn0_in_intron_splitting_stop_codon_has_no_stop_lost() {
        let tx = crate::sv::deletion::tx_with_stop_codon_split_by_intron_2();

        let v = make_cnv(b"<CN0>", 25_003_900, 25_003_999);
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert!(
            !tc.consequences.contains(&Consequence::StopLost),
            "{:?}",
            tc.consequences
        );

        let v = make_cnv(b"<CN0>", 25_003_900, 25_004_010);
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert!(
            tc.consequences.contains(&Consequence::StopLost),
            "{:?}",
            tc.consequences
        );
    }

    /// A `<CN0>` over the last base of a `cds_end_NF` segment whose 12 coding bases end
    /// on a codon boundary, running off the 3' end: no stop codon stands at that
    /// coding end, so the row is `3_prime_UTR_variant`, `coding_sequence_variant` and
    /// `feature_truncation` without `stop_lost`, as for a `<DEL>`. Ensembl VEP's
    /// `stop_lost` reads no completeness flag and `partial_codon` is false (a
    /// three-base last codon), so its positional test writes the term
    /// (`Utils/VariationEffect.pm:1268-1280`).
    #[test]
    fn cn0_loses_no_stop_codon_on_the_last_codon_of_an_open_ended_segment_that_names_a_residue() {
        let tx = crate::test_helpers::make_open_ended_segment(Strand::Forward, "ACTGGGGGATAC");
        assert_eq!(tx.coding_region_end, Some(40_000_042));
        let v = make_cnv(b"<CN0>", 40_000_042, 40_001_000);
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        crate::test_helpers::assert_consequence_set_eq(
            &tc,
            &[
                "3_prime_UTR_variant",
                "coding_sequence_variant",
                "feature_truncation",
            ],
        );
    }

    /// A `<CN0>` whose transcript-5' base is CDS 13 of 13, the one-base terminal codon
    /// of the segment: `partial_codon` is true and `stop_lost` is withheld, the three
    /// other terms unchanged.
    #[test]
    fn cn0_withholds_stop_lost_in_the_partial_terminal_codon() {
        let tx = crate::test_helpers::make_open_ended_segment(Strand::Forward, "ACTGGGGGATACG");
        let v = make_cnv(b"<CN0>", 40_000_043, 40_001_000);
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        crate::test_helpers::assert_consequence_set_eq(
            &tc,
            &[
                "3_prime_UTR_variant",
                "coding_sequence_variant",
                "feature_truncation",
            ],
        );
    }

    /// A `cds_start_NF` transcript with a complete stop codon (15 coding bases ending in
    /// `TAG`): the flag is no part of Ensembl VEP's `stop_lost`, and `partial_codon` is false
    /// for the span's first coding base, CDS 13, so a `<CN0>` over the stop codon keeps
    /// `stop_lost`.
    #[test]
    fn cn0_keeps_stop_lost_on_a_cds_start_nf_transcript_with_a_complete_stop_codon() {
        let mut tx = crate::test_helpers::make_single_exon_transcript(
            Strand::Forward,
            "ACTGGGGGATACTAG",
            "",
        );
        tx.flags = vec!["cds_start_NF".to_string()].into();
        let v = make_cnv(b"<CN0>", 40_000_043, 40_001_000);
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        crate::test_helpers::assert_consequence_set_eq(
            &tc,
            &[
                "3_prime_UTR_variant",
                "coding_sequence_variant",
                "feature_truncation",
                "stop_lost",
            ],
        );
    }

    /// A copy-number span wholly inside a frameshift intron. Ensembl VEP 116.3 writes
    /// `coding_sequence_variant` for `<CNV>`, `<CN1>` and `<CN3>` over GRCh37
    /// `21:38600094-38600097` on ENST00000288304 (a 4-base intron inside its coding
    /// region) and `intron_variant` for the same alleles in an ordinary intron; the
    /// deletion and duplication classes add `feature_truncation` and
    /// `feature_elongation`.
    #[test]
    fn a_copy_number_span_inside_a_frameshift_intron_is_coding() {
        let tx = crate::sv::deletion::frameshift_intron_test_transcript();
        let terms = |alt: &[u8], start: u64, end: u64| {
            let tc = calculate(&make_cnv(alt, start, end), &tx, 5000, 5000).unwrap();
            let mut terms: Vec<String> = tc.consequences.iter().map(|c| c.to_string()).collect();
            terms.sort();
            terms
        };
        // The 9-base intron of the coding region.
        assert_eq!(
            terms(b"<CNV>", 25_002_101, 25_002_109),
            ["coding_sequence_variant"]
        );
        assert_eq!(
            terms(b"<CN0>", 25_002_101, 25_002_109),
            ["coding_sequence_variant", "feature_truncation"]
        );
        assert_eq!(
            terms(b"<CN2>", 25_002_103, 25_002_107),
            ["coding_sequence_variant", "feature_elongation"]
        );
        // The introns of the two UTRs.
        assert_eq!(
            terms(b"<CNV>", 25_000_021, 25_000_025),
            ["5_prime_UTR_variant"]
        );
        assert_eq!(
            terms(b"<CN0>", 25_005_001, 25_005_013),
            ["3_prime_UTR_variant", "feature_truncation"]
        );
        // Nine bases inside an ordinary intron keep the intronic reading.
        for alt in [&b"<CNV>"[..], b"<CN0>", b"<CN2>"] {
            assert_eq!(terms(alt, 25_001_000, 25_001_008), ["intron_variant"]);
        }
    }

    /// The sorted term names of a `<CN0>` over `start..=end` on `tx`.
    fn loss_terms(tx: &Transcript, start: u64, end: u64) -> Vec<String> {
        let tc = calculate(&make_cnv(b"<CN0>", start, end), tx, 5000, 5000).unwrap();
        let mut terms: Vec<String> = tc.consequences.iter().map(|c| c.to_string()).collect();
        terms.sort();
        terms
    }

    /// A `<CN0>` over the last coding bases of a transcript takes `stop_lost`
    /// only where a stop codon stands at the coding end, as a `<DEL>` does:
    /// none where the last codon names a residue, with `cds_end_NF` or
    /// without it; a stop codon that the last coding base begins stands on
    /// a record that shows polyadenylation completes it, where it is read at
    /// that base and lost, and on no other record. Ensembl VEP's structural
    /// arm reads neither a flag nor a base (VariationEffect.pm:1268-1280).
    #[test]
    fn cn0_loses_a_stop_codon_only_where_one_stands_at_the_coding_end() {
        use crate::test_helpers::make_single_exon_transcript;
        let kept = [
            "3_prime_UTR_variant",
            "coding_sequence_variant",
            "feature_truncation",
        ];
        let lost = [
            "3_prime_UTR_variant",
            "coding_sequence_variant",
            "feature_truncation",
            "stop_lost",
        ];
        // Four codons, the last naming Tyr: coding bases 40_000_031 to
        // 40_000_042, the transcript's last.
        let residue = ["ATG", "GCT", "GCT", "TAC"].concat();
        let unflagged = make_single_exon_transcript(Strand::Forward, &residue, "");
        let mut flagged = unflagged.clone();
        flagged.flags = vec!["cds_end_NF".to_string()].into();
        assert_eq!(loss_terms(&unflagged, 40_000_040, 40_001_000), kept);
        assert_eq!(loss_terms(&flagged, 40_000_040, 40_001_000), kept);
        // The same four codons closed by a stop codon.
        let closed = ["ATG", "GCT", "GCT", "TAC", "TAA"].concat();
        let closed = make_single_exon_transcript(Strand::Forward, &closed, "");
        assert_eq!(loss_terms(&closed, 40_000_043, 40_001_000), lost);
        // Four codons and the first base of a stop codon, coding base 13 at
        // 40_000_043.
        let begun = ["ATG", "GCT", "GCT", "CCA", "T"].concat();
        let not_shown = make_single_exon_transcript(Strand::Forward, &begun, "");
        let mut shown = not_shown.clone();
        shown.vefc.as_mut().unwrap().codon_table = 2;
        assert_eq!(loss_terms(&shown, 40_000_043, 40_001_000), lost);
        assert_eq!(loss_terms(&not_shown, 40_000_043, 40_001_000), kept);
        assert_eq!(loss_terms(&shown, 40_000_041, 40_001_000), lost);
        assert_eq!(loss_terms(&not_shown, 40_000_041, 40_001_000), kept);
        // The last base of the last whole codon alone.
        for tx in [&shown, &not_shown] {
            assert_eq!(
                loss_terms(tx, 40_000_042, 40_000_042),
                ["coding_sequence_variant", "feature_truncation"]
            );
        }
    }
}
