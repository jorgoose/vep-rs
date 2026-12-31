// Copyright (c) 2026-present Natera, Inc.
// Licensed under the Apache License, Version 2.0 (see LICENSE).

//! Structural inversion (`<INV>`) consequence calculation.
//!
//! Mirrors Ensembl VEP's `StructuralVariationOverlapAllele` logic for inversions.
//! Inversions disrupt the reading frame by reversing the strand of the affected
//! region but do not remove or add sequence. Ensembl VEP consequently never assigns
//! `transcript_ablation` for inversions, even when the INV fully contains the
//! transcript, and reports `coding_transcript_variant` for fully-contained
//! protein-coding transcripts instead.
//!
//! Ensembl VEP source citations name modules of ensembl-variation release/116
//! (`Bio/EnsEMBL/Variation/...`, `Config.pm` being `Utils/Config.pm`); `OutputFactory.pm`
//! is in ensembl-vep release/116.3 (`Bio/EnsEMBL/VEP/`).

use super::{
    engulfed_transcript_row_terms, frameshift_intron_span, insertion::structural_start_lost,
    is_mature_mirna_sv, overlaps_any_exon, overlaps_any_intron_trimmed, overlaps_cds_exon,
    overlaps_five_prime_utr, overlaps_polypyrimidine_tract, overlaps_three_prime_utr,
};
use smallvec::{smallvec, SmallVec};
use std::sync::Arc;
use vep_core::consequence::{Consequence, ConsequenceList, Impact, TranscriptConsequence};
use vep_core::coordinate::Strand;
use vep_core::transcript::Transcript;
use vep_core::variant::InputVariant;

/// Calculate consequences for a structural inversion against a transcript.
///
/// Inversions take the region-based overlap terms Ensembl VEP assigns:
/// - `start_lost` when the INV covers a start-codon base with both ends in exons
/// - `coding_sequence_variant`, `5_prime_UTR_variant`, `3_prime_UTR_variant`,
///   `intron_variant` when the INV overlaps those regions
/// - `coding_transcript_variant` for protein-coding transcripts fully contained
///   within the INV (100% overlap) where the CDS/UTR/intron overlap is not
///   individually resolved by Ensembl VEP
/// - `non_coding_transcript_exon_variant`, `non_coding_transcript_variant`
///   for non-coding transcripts
/// - `upstream_gene_variant`, `downstream_gene_variant` when within distance
///   but not overlapping the transcript body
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

    let overlaps_transcript = sv_end >= tx_start && sv_start <= tx_end;

    if !overlaps_transcript {
        return calculate_distance_consequence(
            transcript,
            sv_start,
            sv_end,
            upstream_distance,
            downstream_distance,
        );
    }

    let mut consequences: ConsequenceList = SmallVec::new();

    // Ensembl VEP `coding_transcript_variant` predicate:
    //   (not coding_unknown) AND complete_overlap_feature AND within_coding_gene
    // An inversion (neither gain nor loss) fully containing the transcript gets
    // the context term as the sole consequence, with no regional breakdown.
    let fully_contains = sv_start <= tx_start && sv_end >= tx_end;

    // mature_miRNA_variant is tier 2 in Ensembl VEP's OverlapConsequence table
    // (Config.pm rank 24). For a complete-overlap SV `_bvfo_preds`
    // (BaseVariationFeatureOverlapAllele.pm:465-477) sets only
    // `complete_overlap`/`within_feature`/<biotype>, so the miRNA predicate is
    // never skipped, and `get_all_OverlapConsequences` (267/277-279) pins
    // `assigned_tier = 2` before every tier-3 context term: Ensembl VEP emits
    // mature_miRNA_variant alone. Tested here for the partial-overlap path, which has no miRNA
    // arm; `engulfed_transcript_context_terms` repeats the test for the `fully_contains` branch.
    if is_mature_mirna_sv(transcript, sv_start, sv_end) {
        return Some(build_transcript_consequence(
            transcript,
            smallvec![Consequence::MatureMirnaVariant],
            Impact::MODIFIER,
            None,
        ));
    }

    if fully_contains {
        consequences = engulfed_transcript_row_terms(transcript, sv_start, sv_end);
    } else {
        if transcript.has_cds() {
            calculate_protein_coding_consequences(&mut consequences, transcript, sv_start, sv_end);
        } else {
            calculate_non_coding_consequences(&mut consequences, transcript, sv_start, sv_end);
        }
        if overlaps_polypyrimidine_tract(transcript, sv_start, sv_end) {
            push_unique(
                &mut consequences,
                Consequence::SplicePolypyrimidineTractVariant,
            );
        }

        // NMD context: always add alongside other consequences.
        if transcript.facts().is_nmd && !consequences.contains(&Consequence::NmdTranscriptVariant) {
            consequences.push(Consequence::NmdTranscriptVariant);
        }

        // A row no predicate claims carries Ensembl VEP's default term,
        // `intergenic_variant` (`BaseVariationFeatureOverlapAllele.pm:285`).
        if consequences.is_empty() {
            consequences.push(Consequence::IntergenicVariant);
        }
    }

    consequences.sort_by_key(|c| c.rank());
    consequences.dedup();

    let impact = consequences
        .iter()
        .map(|c| c.impact())
        .min()
        .unwrap_or(Impact::MODIFIER);

    Some(build_transcript_consequence(
        transcript,
        consequences,
        impact,
        None,
    ))
}

/// Calculate consequences for a protein-coding transcript.
fn calculate_protein_coding_consequences(
    consequences: &mut ConsequenceList,
    transcript: &Transcript,
    sv_start: u64,
    sv_end: u64,
) {
    if structural_start_lost(transcript, sv_start, sv_end) {
        push_unique(consequences, Consequence::StartLost);
    }

    // An inversion wholly inside a frameshift intron takes its region's term: the
    // coding or UTR term of `frameshift_intron_span` here, the non-coding term of
    // `calculate_non_coding_consequences` on a transcript without a translation.
    let frameshift_intron = frameshift_intron_span(transcript, sv_start, sv_end);
    if overlaps_cds_exon(transcript, sv_start, sv_end)
        || frameshift_intron.is_some_and(|span| span.coding)
    {
        push_unique(consequences, Consequence::CodingSequenceVariant);
    }

    if overlaps_five_prime_utr(transcript, sv_start, sv_end)
        || frameshift_intron.is_some_and(|span| span.five_prime_utr)
    {
        push_unique(consequences, Consequence::FivePrimeUtrVariant);
    }

    if overlaps_three_prime_utr(transcript, sv_start, sv_end)
        || frameshift_intron.is_some_and(|span| span.three_prime_utr)
    {
        push_unique(consequences, Consequence::ThreePrimeUtrVariant);
    }

    // Ensembl VEP's `within_intron` reads the `intronic` flag from `_intron_effects`,
    // set with the intron span trimmed by 2bp at each end
    // (BaseTranscriptVariationAllele.pm:143-150), so an inversion touching only
    // the donor/acceptor dinucleotides is not `intron_variant`.
    if overlaps_any_intron_trimmed(transcript, sv_start, sv_end) {
        push_unique(consequences, Consequence::IntronVariant);
    }
}

/// Calculate consequences for a non-coding transcript.
fn calculate_non_coding_consequences(
    consequences: &mut ConsequenceList,
    transcript: &Transcript,
    sv_start: u64,
    sv_end: u64,
) {
    let overlaps_exon = overlaps_any_exon(transcript, sv_start, sv_end);
    // Trimmed intron span, as in `calculate_protein_coding_consequences`.
    let overlaps_intron = overlaps_any_intron_trimmed(transcript, sv_start, sv_end);

    // mature_miRNA overlap already returned above (tier-2 short-circuit), so any
    // transcript reaching here is not a mature-miRNA hit.
    if overlaps_exon {
        push_unique(consequences, Consequence::NonCodingTranscriptExonVariant);
    }
    if overlaps_intron {
        push_unique(consequences, Consequence::IntronVariant);
    }
    // Ensembl VEP adds non_coding_transcript_variant to a non-coding transcript when
    // there is NO exon overlap and not mature_miRNA.
    if !overlaps_exon {
        push_unique(consequences, Consequence::NonCodingTranscriptVariant);
    }
}

/// Calculate upstream or downstream consequence for an SV that doesn't overlap
/// the transcript body.
fn calculate_distance_consequence(
    transcript: &Arc<Transcript>,
    sv_start: u64,
    sv_end: u64,
    upstream_distance: u64,
    downstream_distance: u64,
) -> Option<TranscriptConsequence> {
    let tx_start = transcript.start;
    let tx_end = transcript.end;

    let distance = if sv_end < tx_start {
        tx_start - sv_end
    } else if sv_start > tx_end {
        sv_start - tx_end
    } else {
        return None;
    };

    let is_upstream = match transcript.strand {
        Strand::Forward => sv_end < tx_start,
        Strand::Reverse => sv_start > tx_end,
    };

    if is_upstream && distance <= upstream_distance {
        Some(build_transcript_consequence(
            transcript,
            smallvec![Consequence::UpstreamGeneVariant],
            Impact::MODIFIER,
            Some(distance),
        ))
    } else if !is_upstream && distance <= downstream_distance {
        Some(build_transcript_consequence(
            transcript,
            smallvec![Consequence::DownstreamGeneVariant],
            Impact::MODIFIER,
            Some(distance),
        ))
    } else {
        None
    }
}

/// Build a `TranscriptConsequence` with SV-specific fields.
fn build_transcript_consequence(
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

fn push_unique(consequences: &mut ConsequenceList, consequence: Consequence) {
    if !consequences.contains(&consequence) {
        consequences.push(consequence);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    // Shared with `sv::tests` so the tier-ordering fixture has one definition.
    //
    use crate::sv::tests::make_mature_mirna_transcript;
    use crate::test_helpers::{make_test_transcript, make_test_transcript_with_flags};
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

    /// Helper: build a structural inversion variant.
    fn make_inversion(start: u64, sv_end: u64) -> InputVariant {
        let mut v = InputVariant::new("21".into(), start, sv_end, b"N".to_vec(), b"-".to_vec());
        v.variant_class = VariantClass::Inversion;
        v.is_structural = true;
        v.sv_end = Some(sv_end);
        v.allele_string = format!("{}/{}", "N", "inversion");
        v
    }

    // Test transcript layout (from make_test_transcript):
    //   Exon 1:   25_000_000 - 25_000_299  (300bp)
    //   Intron 1: 25_000_300 - 25_001_999  (1700bp)
    //   Exon 2:   25_002_000 - 25_002_299  (300bp)
    //   Intron 2: 25_002_300 - 25_003_999  (1700bp)
    //   Exon 3:   25_004_000 - 25_006_000  (2001bp)
    //
    //   CDS: coding_region_start=25_000_050, coding_region_end=25_004_299
    //   5' UTR: 25_000_000 - 25_000_049 (exon 1 portion)
    //   3' UTR: 25_004_300 - 25_006_000 (exon 3 portion)

    /// Ensembl VEP's 2bp-trimmed intron span.
    ///
    /// Ensembl VEP's `within_intron` (VariationEffect.pm:629) returns the `intronic` flag
    /// from `_intron_effects`, which is set with the intron span trimmed 2bp at each
    /// end (BaseTranscriptVariationAllele.pm:143-150):
    ///   `overlap($r_start, $r_end, $intron_start + 2, $intron_end - 2)`
    /// An inversion whose only intron contact is the 2bp splice donor/acceptor
    /// dinucleotides must therefore not get `intron_variant`.
    ///
    /// Intron 1 of `make_test_transcript` is 25_000_300 - 25_001_999, so the trimmed
    /// interior is 25_000_302 - 25_001_997. An INV ending at 25_000_301 touches only
    /// the donor dinucleotide.
    ///
    /// An untrimmed intron test would report `intron_variant` here.
    #[test]
    fn test_inv_touching_only_donor_dinucleotide_has_no_intron_variant() {
        let tx = make_test_transcript();
        // Exon 1 = 25_000_000-25_000_299; INV reaches 2bp into intron 1.
        let v = make_inversion(25_000_200, 25_000_301);
        let csq = calculate(&v, &tx, 5000, 5000).expect("INV must annotate the transcript");
        assert!(
            !csq.consequences.contains(&Consequence::IntronVariant),
            "INV touching only the 2bp donor dinucleotide must NOT be intron_variant \
             (Ensembl VEP trims intron_start+2), got: {:?}",
            csq.consequences
        );
        // The exonic overlap is still reported.
        assert!(
            csq.consequences
                .contains(&Consequence::CodingSequenceVariant),
            "exonic CDS overlap must still be reported, got: {:?}",
            csq.consequences
        );
    }

    /// The row carries the transcript lengths the pick family ranks by
    /// (OutputFactory.pm:743-748 at release/116.3), as every other row does.
    #[test]
    fn inversion_rows_carry_the_transcript_lengths() {
        let tx = make_test_transcript();
        let csq = calculate(&make_inversion(25_000_200, 25_000_301), &tx, 5000, 5000).unwrap();
        assert_eq!(csq.cds_length(), tx.cds_length());
        assert_eq!(csq.cdna_length(), tx.spliced_length());
        assert!(csq.cds_length().is_some_and(|n| n > 0) && csq.cdna_length() > 0);
    }

    /// Non-coding counterpart of the donor-dinucleotide test above.
    ///
    /// `overlaps_any_intron_trimmed` is called at two sites: once in
    /// `calculate_protein_coding_consequences` and once in
    /// `calculate_non_coding_consequences`. The coding-site test alone does not
    /// cover the non-coding site: with only that site untrimmed the coding tests
    /// stay green while the non-coding path yields
    /// `[NonCodingTranscriptExonVariant, IntronVariant]`, so each site has its own test.
    #[test]
    fn test_inv_non_coding_touching_only_donor_dinucleotide_has_no_intron_variant() {
        let mut tx = make_test_transcript();
        tx.biotype = "lncRNA".into();
        tx.coding_region_start = None;
        tx.coding_region_end = None;
        tx.translation = None;
        tx.protein_id = None;

        // Exon 1 = 25_000_000-25_000_299; INV reaches exactly 2bp into intron 1,
        // i.e. only the donor dinucleotide, which Ensembl VEP's `intronic` flag trims.
        let v = make_inversion(25_000_200, 25_000_301);
        let csq = calculate(&v, &tx, 5000, 5000).expect("INV must annotate the transcript");
        assert!(
            !csq.consequences.contains(&Consequence::IntronVariant),
            "non-coding INV touching only the 2bp donor dinucleotide must NOT be \
             intron_variant (Ensembl VEP trims intron_start+2), got: {:?}",
            csq.consequences
        );
        // The exonic overlap on the non-coding path is still reported.
        assert!(
            csq.consequences
                .contains(&Consequence::NonCodingTranscriptExonVariant),
            "non-coding exonic overlap must still be reported, got: {:?}",
            csq.consequences
        );
    }

    /// Companion to the above: one base further in (25_000_302, the first trimmed
    /// interior base) does yield `intron_variant`. Proves the trim narrows the
    /// window by exactly 2bp rather than disabling the predicate.
    #[test]
    fn test_inv_reaching_trimmed_intron_interior_has_intron_variant() {
        let tx = make_test_transcript();
        let v = make_inversion(25_000_200, 25_000_302);
        let csq = calculate(&v, &tx, 5000, 5000).expect("INV must annotate the transcript");
        assert!(
            csq.consequences.contains(&Consequence::IntronVariant),
            "INV reaching intron_start+2 must be intron_variant, got: {:?}",
            csq.consequences
        );
    }

    /// Acceptor side of the trimmed intron boundary: intron 1 ends at 25_001_999, so the trimmed
    /// interior ends at 25_001_997. An INV starting at 25_001_998 touches only the
    /// acceptor dinucleotide and must not be `intron_variant`.
    #[test]
    fn test_inv_touching_only_acceptor_dinucleotide_has_no_intron_variant() {
        let tx = make_test_transcript();
        let v = make_inversion(25_001_998, 25_002_100);
        let csq = calculate(&v, &tx, 5000, 5000).expect("INV must annotate the transcript");
        assert!(
            !csq.consequences.contains(&Consequence::IntronVariant),
            "INV touching only the 2bp acceptor dinucleotide must NOT be intron_variant, \
             got: {:?}",
            csq.consequences
        );
    }

    /// The miRNA tier-2 short-circuit on the inversion path.
    ///
    /// An inversion fully containing a mature miRNA must produce
    /// `mature_miRNA_variant` alone (Ensembl VEP tier-2 short-circuit), not the tier-3
    /// `non_coding_transcript_variant`.
    #[test]
    fn test_inv_fully_containing_mirna_gives_mature_mirna_only() {
        let tx = make_mature_mirna_transcript();
        let v = make_inversion(24_999_000, 25_001_000);
        let csq = calculate(&v, &tx, 5000, 5000).expect("INV must annotate the miRNA transcript");
        assert_eq!(
            csq.consequences.to_vec(),
            vec![Consequence::MatureMirnaVariant],
            "INV fully containing a mature miRNA must be mature_miRNA_variant alone, got: {:?}",
            csq.consequences
        );
        assert!(
            !csq.consequences
                .contains(&Consequence::NonCodingTranscriptVariant),
            "must not emit the tier-3 non_coding_transcript_variant context term"
        );
    }

    #[test]
    fn test_inv_spanning_entire_transcript() {
        // INV fully contains the transcript: Ensembl VEP assigns coding_transcript_variant
        // as the sole consequence (not transcript_ablation, no regional breakdown).
        let tx = make_test_transcript();
        let v = make_inversion(24_999_000, 25_007_000);
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_some());
        let csq = result.unwrap();
        assert_eq!(
            csq.consequences.to_vec(),
            vec![Consequence::CodingTranscriptVariant],
            "INV fully containing coding transcript should produce coding_transcript_variant only, got: {:?}",
            csq.consequences
        );
        assert_eq!(csq.impact, Impact::MODIFIER);
        assert!(
            !csq.consequences.contains(&Consequence::TranscriptAblation),
            "Inversions must not produce transcript_ablation"
        );
    }

    /// An INV engulfing a translated NMD transcript is `NMD_transcript_variant`
    /// alone: `coding_transcript_variant` is gated on biotype `protein_coding`
    /// (`engulfed_transcript_row_terms`), not on the CDS the NMD transcript carries.
    #[test]
    fn test_inv_spanning_entire_nmd_transcript_is_nmd_transcript_variant() {
        let mut tx = make_test_transcript();
        tx.biotype = "nonsense_mediated_decay".into();
        let v = make_inversion(24_999_000, 25_007_000);
        let csq = calculate(&v, &tx, 5000, 5000).expect("INV must annotate the transcript");
        assert_eq!(
            csq.consequences.to_vec(),
            vec![Consequence::NmdTranscriptVariant],
            "got: {:?}",
            csq.consequences
        );
    }

    /// An INV engulfing a translated transcript of a non-`protein_coding` biotype
    /// matches no context predicate and carries Ensembl VEP's `intergenic_variant` fallback.
    #[test]
    fn test_inv_spanning_entire_translated_ig_v_gene_is_intergenic_variant() {
        let mut tx = make_test_transcript();
        tx.biotype = "IG_V_gene".into();
        let v = make_inversion(24_999_000, 25_007_000);
        let csq = calculate(&v, &tx, 5000, 5000).expect("INV must annotate the transcript");
        assert_eq!(
            csq.consequences.to_vec(),
            vec![Consequence::IntergenicVariant],
            "got: {:?}",
            csq.consequences
        );
        assert_eq!(csq.impact, Impact::MODIFIER);
    }

    /// Ensembl VEP's structural `start_lost` tests no variant class
    /// (`Utils/VariationEffect.pm:886-896`): an INV over the start codon,
    /// 25_000_050-25_000_052, carries the term where both its ends lie in exons.
    #[test]
    fn an_inversion_over_the_start_codon_is_start_lost() {
        let tx = make_test_transcript();
        let row = calculate(&make_inversion(25_000_040, 25_000_100), &tx, 5000, 5000)
            .expect("the inversion's row");
        assert_eq!(
            row.consequences.to_vec(),
            [
                Consequence::StartLost,
                Consequence::CodingSequenceVariant,
                Consequence::FivePrimeUtrVariant
            ]
        );
        assert_eq!(row.impact, Impact::HIGH);
        // An end inside intron 1 has no cDNA position, so the codon is not tested.
        let into_intron = calculate(&make_inversion(25_000_040, 25_001_000), &tx, 5000, 5000)
            .expect("the inversion's row");
        assert_eq!(
            into_intron.consequences.to_vec(),
            [
                Consequence::CodingSequenceVariant,
                Consequence::FivePrimeUtrVariant,
                Consequence::IntronVariant
            ]
        );
    }

    #[test]
    fn test_inv_overlapping_cds_and_utr() {
        let tx = make_test_transcript();
        let v = make_inversion(25_002_100, 25_005_000);
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_some());
        let csq = result.unwrap();
        assert!(
            csq.consequences
                .contains(&Consequence::CodingSequenceVariant),
            "Expected coding_sequence_variant, got: {:?}",
            csq.consequences
        );
        assert!(
            csq.consequences
                .contains(&Consequence::ThreePrimeUtrVariant),
            "Expected 3_prime_UTR_variant, got: {:?}",
            csq.consequences
        );
        assert!(
            csq.consequences.contains(&Consequence::IntronVariant),
            "Expected intron_variant, got: {:?}",
            csq.consequences
        );
    }

    #[test]
    fn test_inv_intron_only() {
        let tx = make_test_transcript();
        let v = make_inversion(25_000_500, 25_001_500);
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_some());
        let csq = result.unwrap();
        assert!(
            csq.consequences.contains(&Consequence::IntronVariant),
            "Expected intron_variant, got: {:?}",
            csq.consequences
        );
        assert!(
            !csq.consequences
                .contains(&Consequence::CodingSequenceVariant),
            "Should not have coding_sequence_variant for intron-only overlap"
        );
    }

    #[test]
    fn test_inv_five_prime_utr_only() {
        let tx = make_test_transcript();
        let v = make_inversion(25_000_010, 25_000_040);
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_some());
        let csq = result.unwrap();
        assert!(
            csq.consequences.contains(&Consequence::FivePrimeUtrVariant),
            "Expected 5_prime_UTR_variant, got: {:?}",
            csq.consequences
        );
        assert!(
            !csq.consequences
                .contains(&Consequence::CodingSequenceVariant),
            "Should not have coding_sequence_variant for UTR-only overlap"
        );
    }

    #[test]
    fn test_inv_three_prime_utr_only() {
        let tx = make_test_transcript();
        let v = make_inversion(25_004_500, 25_005_500);
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_some());
        let csq = result.unwrap();
        assert!(
            csq.consequences
                .contains(&Consequence::ThreePrimeUtrVariant),
            "Expected 3_prime_UTR_variant, got: {:?}",
            csq.consequences
        );
        assert!(
            !csq.consequences
                .contains(&Consequence::CodingSequenceVariant),
            "Should not have coding_sequence_variant for UTR-only overlap"
        );
    }

    /// As for a duplication: no 3' UTR exists when the coding region reaches the
    /// transcript's first genomic base, and Ensembl VEP's inverted `_before_coding`
    /// window admits only a span that starts before the transcript.
    #[test]
    fn test_inv_reverse_strand_cds_start_nf_has_no_three_prime_utr() {
        let mut tx = make_test_transcript_with_flags(&["cds_start_NF", "cds_end_NF"]);
        tx.strand = Strand::Reverse;
        tx.coding_region_start = Some(tx.start);

        let v = make_inversion(tx.start, 25_001_000);
        let csq = calculate(&v, &tx, 5000, 5000).unwrap();

        assert!(csq
            .consequences
            .contains(&Consequence::CodingSequenceVariant));
        assert!(!csq
            .consequences
            .contains(&Consequence::ThreePrimeUtrVariant));
        assert!(csq.consequences.contains(&Consequence::IntronVariant));

        let v = make_inversion(tx.start - 1, 25_001_000);
        let csq = calculate(&v, &tx, 5000, 5000).unwrap();
        assert!(csq
            .consequences
            .contains(&Consequence::ThreePrimeUtrVariant));
    }

    #[test]
    fn test_inv_upstream() {
        let tx = make_test_transcript();
        let v = make_inversion(24_996_000, 24_998_000);
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_some());
        let csq = result.unwrap();
        assert!(
            csq.consequences.contains(&Consequence::UpstreamGeneVariant),
            "Expected upstream_gene_variant, got: {:?}",
            csq.consequences
        );
        assert!(csq.distance.is_some());
        assert_eq!(csq.distance.unwrap(), 2000); // 25_000_000 - 24_998_000
    }

    #[test]
    fn test_inv_downstream() {
        let tx = make_test_transcript();
        let v = make_inversion(25_007_000, 25_009_000);
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_some());
        let csq = result.unwrap();
        assert!(
            csq.consequences
                .contains(&Consequence::DownstreamGeneVariant),
            "Expected downstream_gene_variant, got: {:?}",
            csq.consequences
        );
        assert!(csq.distance.is_some());
        assert_eq!(csq.distance.unwrap(), 1000); // 25_007_000 - 25_006_000
    }

    #[test]
    fn test_inv_too_far_away() {
        let tx = make_test_transcript();
        let v = make_inversion(24_990_000, 24_993_000);
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_none(), "INV beyond distance should return None");
    }

    #[test]
    fn test_inv_non_coding_transcript_exon_overlap() {
        let mut tx = make_test_transcript();
        tx.biotype = "lncRNA".into();
        tx.coding_region_start = None;
        tx.coding_region_end = None;
        tx.translation = None;
        tx.protein_id = None;

        let v = make_inversion(25_000_100, 25_000_200);
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_some());
        let csq = result.unwrap();
        assert!(
            csq.consequences
                .contains(&Consequence::NonCodingTranscriptExonVariant),
            "Expected non_coding_transcript_exon_variant, got: {:?}",
            csq.consequences
        );
    }

    #[test]
    fn test_inv_non_coding_intron_only() {
        // Non-coding transcript with intron-only overlap.
        // Ensembl VEP adds both intron_variant and non_coding_transcript_variant.
        let mut tx = make_test_transcript();
        tx.biotype = "lncRNA".into();
        tx.coding_region_start = None;
        tx.coding_region_end = None;
        tx.translation = None;
        tx.protein_id = None;

        let v = make_inversion(25_000_500, 25_001_500);
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_some());
        let csq = result.unwrap();
        assert!(
            csq.consequences.contains(&Consequence::IntronVariant),
            "Expected intron_variant, got: {:?}",
            csq.consequences
        );
        assert!(
            csq.consequences
                .contains(&Consequence::NonCodingTranscriptVariant),
            "Expected non_coding_transcript_variant for intron-only non-coding overlap, got: {:?}",
            csq.consequences
        );
    }

    #[test]
    fn test_inv_non_coding_fully_contained() {
        // Non-coding transcript fully within INV: Ensembl VEP assigns
        // non_coding_transcript_variant as the sole consequence.
        let mut tx = make_test_transcript();
        tx.biotype = "lncRNA".into();
        tx.coding_region_start = None;
        tx.coding_region_end = None;
        tx.translation = None;
        tx.protein_id = None;
        tx.exons = vec![tx.exons[0].clone()];
        tx.introns.clear();
        if let Some(ref mut vefc) = tx.vefc {
            vefc.introns.clear();
        }
        tx.end = 25_000_299;

        let v = make_inversion(24_999_000, 25_001_000);
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_some());
        let csq = result.unwrap();
        assert_eq!(
            csq.consequences.to_vec(),
            vec![Consequence::NonCodingTranscriptVariant],
            "INV fully containing non-coding transcript should produce non_coding_transcript_variant only, got: {:?}",
            csq.consequences
        );
    }

    #[test]
    fn test_inv_cds_overlap_only() {
        let tx = make_test_transcript();
        let v = make_inversion(25_002_050, 25_002_250);
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_some());
        let csq = result.unwrap();
        assert!(
            csq.consequences
                .contains(&Consequence::CodingSequenceVariant),
            "Expected coding_sequence_variant, got: {:?}",
            csq.consequences
        );
        assert!(
            !csq.consequences.contains(&Consequence::IntronVariant),
            "Should not have intron_variant for exon-only overlap"
        );
    }

    #[test]
    fn test_inv_transcript_metadata() {
        let tx = make_test_transcript();
        let v = make_inversion(25_000_100, 25_000_200);
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_some());
        let csq = result.unwrap();
        assert_eq!(csq.transcript_id(), "ENST00000000001");
        assert_eq!(csq.gene_id(), "ENSG00000000001");
        assert_eq!(csq.gene_symbol(), Some("TEST1"));
        assert_eq!(csq.biotype(), Some("protein_coding"));
        assert!(csq.canonical);
        assert_eq!(csq.strand, 1);
        assert_eq!(csq.feature_type, FeatureType::Transcript);
    }

    #[test]
    fn test_inv_consequences_sorted_by_rank() {
        let tx = make_test_transcript();
        let v = make_inversion(24_999_000, 25_007_000);
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_some());
        let csq = result.unwrap();
        for window in csq.consequences.windows(2) {
            assert!(
                window[0].rank() <= window[1].rank(),
                "Consequences not sorted: {:?} (rank {}) before {:?} (rank {})",
                window[0],
                window[0].rank(),
                window[1],
                window[1].rank()
            );
        }
    }

    #[test]
    fn test_inv_reverse_strand_upstream_downstream() {
        // Reverse-strand transcript: upstream is at higher genomic coords.
        let mut tx = make_test_transcript();
        tx.strand = Strand::Reverse;

        // SV beyond transcript end (higher genomic coords) = upstream for reverse strand.
        let v = make_inversion(25_007_000, 25_009_000);
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_some());
        let csq = result.unwrap();
        assert!(
            csq.consequences.contains(&Consequence::UpstreamGeneVariant),
            "Higher genomic coords should be upstream for reverse strand, got: {:?}",
            csq.consequences
        );

        // SV before transcript start (lower genomic coords) = downstream for reverse strand.
        let v2 = make_inversion(24_996_000, 24_998_000);
        let result2 = calculate(&v2, &tx, 5000, 5000);
        assert!(result2.is_some());
        let csq2 = result2.unwrap();
        assert!(
            csq2.consequences
                .contains(&Consequence::DownstreamGeneVariant),
            "Lower genomic coords should be downstream for reverse strand, got: {:?}",
            csq2.consequences
        );
    }

    #[test]
    fn test_inv_no_sv_end_falls_back_to_end() {
        // If sv_end is None, should use variant.end.
        let mut v = InputVariant::new(
            "21".into(),
            25_000_100,
            25_000_200,
            b"N".to_vec(),
            b"-".to_vec(),
        );
        v.variant_class = VariantClass::Inversion;
        v.is_structural = true;
        v.sv_end = None;

        let tx = make_test_transcript();
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_some());
    }

    #[test]
    fn test_inv_over_an_intron_without_a_coding_region_is_intron_variant() {
        // With `coding_region_start` cleared, `has_cds` is false; the inversion over
        // the first intron yields `intron_variant`, so the empty-list fallback never runs.
        let mut tx = make_test_transcript();
        tx.coding_region_start = None;
        tx.coding_region_end = None;

        let v = make_inversion(25_000_500, 25_001_500);
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_some());
        let csq = result.unwrap();
        assert!(
            csq.consequences.contains(&Consequence::IntronVariant),
            "Expected intron_variant, got: {:?}",
            csq.consequences
        );
    }

    #[test]
    fn test_inv_nmd_transcript() {
        // NMD transcript with overlap should get NMD_transcript_variant as context.
        let mut tx = make_test_transcript();
        tx.biotype = "nonsense_mediated_decay".into();
        tx.coding_region_start = None;
        tx.coding_region_end = None;
        tx.translation = None;
        tx.protein_id = None;
        tx.exons = vec![];
        tx.introns.clear();
        if let Some(ref mut vefc) = tx.vefc {
            vefc.introns.clear();
            vefc.sorted_exons.clear();
        }

        let v = make_inversion(25_000_100, 25_000_200);
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_some());
        let csq = result.unwrap();
        assert!(
            csq.consequences
                .contains(&Consequence::NmdTranscriptVariant),
            "Expected NMD_transcript_variant, got: {:?}",
            csq.consequences
        );
    }
}
