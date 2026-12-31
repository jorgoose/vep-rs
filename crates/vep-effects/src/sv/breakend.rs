// Copyright (c) 2026-present Natera, Inc.
// Licensed under the Apache License, Version 2.0 (see LICENSE).

//! Breakend (BND / translocation) consequence calculation.
//!
//! Breakends represent chromosome-level rearrangements encoded in BND notation
//! (bracket/dot syntax). They are point-like: `calculate` places one
//! breakpoint, `variant.start`, against a transcript. A paired allele carries
//! its mate breakpoint too (`mate_chr`, `mate_pos`), on the same chromosome or
//! another: `calculate` reads it for `feature_truncation` and for whether the
//! allele has a row on the transcript, and `calculate_paired_mate` builds the
//! same allele's row on a transcript within the selection window of the mate
//! coordinate.
//!
//! Consequence logic (mirrors Ensembl VEP `StructuralVariationOverlapAllele`):
//!
//! - **Within transcript body (exon, intron, or UTR)**: `feature_truncation`
//!   when the allele's own breakend lies in the body (never for a single
//!   breakend that names no mate), combined with the positional consequence
//!   (coding_sequence_variant, intron_variant, 5_prime_UTR_variant,
//!   3_prime_UTR_variant, etc.).
//! - **Upstream/downstream**: standard distance-based consequences.
//! - **No overlap at all**: None (caller handles intergenic).
//!
//! Ensembl VEP source citations name modules of ensembl-variation release/116
//! (`Bio/EnsEMBL/Variation/...`).

use super::is_mature_mirna_sv;
use smallvec::SmallVec;
use std::sync::Arc;
use vep_core::consequence::{
    Consequence, ConsequenceList, Impact, ProteinIdDisplay, TranscriptConsequence,
};
use vep_core::coordinate::Strand;
use vep_core::transcript::Transcript;
use vep_core::variant::InputVariant;

/// Calculate consequences for a breakend/translocation against a transcript.
///
/// The breakpoint is at `variant.start` (a single position); it is mapped into
/// transcript coordinates and consequences follow from where it falls.
pub fn calculate(
    variant: &InputVariant,
    transcript: &Arc<Transcript>,
    upstream_distance: u64,
    downstream_distance: u64,
) -> Option<TranscriptConsequence> {
    let bp = variant.start;
    let is_native_single_breakend = variant.is_single_breakend && variant.mate_id.is_none();
    let max_extend = upstream_distance.max(downstream_distance);

    if bp < transcript.start.saturating_sub(max_extend)
        || bp > transcript.end.saturating_add(max_extend)
    {
        return None;
    }

    let mut consequences: ConsequenceList = SmallVec::new();
    let mut distance: Option<u64> = None;
    let mut cdna_position: Option<String> = None;
    let mut cds_position: Option<String> = None;
    let mut protein_position: Option<String> = None;

    // has_cds() includes NMD transcripts, which have CDS/UTR like protein_coding.
    let is_coding = transcript.has_cds();

    let overlaps_transcript = bp >= transcript.start && bp <= transcript.end;

    // Ensembl VEP adds feature_truncation to an upstream/downstream BND whose mate
    // falls inside the transcript body.
    let same_chr_mate = variant
        .mate_chr
        .as_deref()
        .is_some_and(|mc| mc == &*variant.chr);
    let mate_inside_transcript = variant
        .mate_pos
        .filter(|_| same_chr_mate)
        .map(|mp| mp >= transcript.start && mp <= transcript.end)
        .unwrap_or(false);

    // Ensembl VEP emits upstream/downstream for a paired allele outside the body only
    // when the mate is also within the extended region; otherwise only the
    // single-breakend form gets those consequences.
    let is_paired_bnd = !variant.is_single_breakend && variant.mate_chr.is_some();
    let mate_near_transcript = variant
        .mate_pos
        .filter(|_| same_chr_mate)
        .map(|mp| {
            mp >= transcript.start.saturating_sub(max_extend)
                && mp <= transcript.end.saturating_add(max_extend)
        })
        .unwrap_or(false);

    // Ensembl builds the bracket allele of a breakend for a feature only when the
    // mate coordinate is close to that feature. `StructuralVariationOverlap::new`
    // (`StructuralVariationOverlap.pm:90-102`) adds one allele per entry of
    // `($vf, @$breakends)` that passes `_close_to_feature` (`:144-160`; an
    // intergenic overlap takes every entry): the same seq region, then `overlap`
    // against the feature slice expanded by `MAX_DISTANCE_FROM_TRANSCRIPT`
    // (`Utils/VariationEffect.pm:60`). The local POS is carried by the `$vf` allele
    // (`N.`, `.T`, `A.`), so a bracket allele whose mate is farther than that gets
    // no row for this transcript however the local POS overlaps it. A
    // cross-chromosome mate fails the same seq-region test; the callers apply that
    // half by not annotating an inter-chromosomal paired allele against the local
    // chromosome at all.
    if is_paired_bnd && same_chr_mate && !mate_near_transcript {
        return None;
    }

    if !overlaps_transcript && bp < transcript.start {
        let dist = transcript.start - bp;

        match transcript.strand {
            Strand::Forward => {
                if dist <= upstream_distance {
                    if mate_inside_transcript {
                        consequences.push(Consequence::FeatureTruncation);
                    }
                    if !is_paired_bnd || mate_near_transcript {
                        consequences.push(Consequence::UpstreamGeneVariant);
                        distance = Some(dist);
                    }
                }
            }
            Strand::Reverse => {
                if dist <= downstream_distance {
                    if mate_inside_transcript {
                        consequences.push(Consequence::FeatureTruncation);
                    }
                    if !is_paired_bnd || mate_near_transcript {
                        consequences.push(Consequence::DownstreamGeneVariant);
                        distance = Some(dist);
                    }
                }
            }
        }
    } else if !overlaps_transcript && bp > transcript.end {
        let dist = bp - transcript.end;

        match transcript.strand {
            Strand::Forward => {
                if dist <= downstream_distance {
                    if mate_inside_transcript {
                        consequences.push(Consequence::FeatureTruncation);
                    }
                    if !is_paired_bnd || mate_near_transcript {
                        consequences.push(Consequence::DownstreamGeneVariant);
                        distance = Some(dist);
                    }
                }
            }
            Strand::Reverse => {
                if dist <= upstream_distance {
                    if mate_inside_transcript {
                        consequences.push(Consequence::FeatureTruncation);
                    }
                    if !is_paired_bnd || mate_near_transcript {
                        consequences.push(Consequence::UpstreamGeneVariant);
                        distance = Some(dist);
                    }
                }
            }
        }
    } else {
        // feature_truncation (`Utils/VariationEffect.pm:350-359`): for a
        // `chromosome_breakpoint` the live arm is `within_feature` on the allele's
        // own breakend entry, the variation feature's own span for the record's own
        // breakend and the mate coordinate for a bracket allele; an allele without
        // a breakend string (a single breakend on its own, a `<BND>` that names no
        // mate) is built without one, and the empty breakend ensembl-vep's
        // `OutputFactory.pm:2038` autovivifies before the terms are computed matches
        // no feature's chromosome, so it never truncates (`truncation_arm_passes` in
        // `sv/mod.rs` states how that order depends on statistics).
        let add_truncation = if is_native_single_breakend {
            false
        } else if variant.is_single_breakend {
            // Ensembl VEP emits only mature_miRNA_variant, no feature_truncation, when the
            // breakpoint falls within a mature miRNA exon.
            !is_mature_mirna_sv(transcript, bp, bp)
        } else if let Some(mate_pos) = variant.mate_pos {
            let same_chr = variant
                .mate_chr
                .as_deref()
                .map(|mc| mc == variant.chr)
                .unwrap_or(false);
            same_chr && mate_pos >= transcript.start && mate_pos <= transcript.end
        } else {
            // A paired BND always carries mate info; truncation is the safe default.
            true
        };
        if add_truncation {
            consequences.push(Consequence::FeatureTruncation);
        }

        let positional = classify_position_in_transcript(bp, transcript, is_coding);
        match positional {
            BreakendPosition::CodingExon {
                cdna_pos,
                cds_pos,
                prot_pos,
            } => {
                // The structural `start_lost` tests no variant class
                // (`Utils/VariationEffect.pm:886-896`).
                if super::insertion::structural_start_lost(transcript, bp, bp) {
                    consequences.push(Consequence::StartLost);
                }
                consequences.push(Consequence::CodingSequenceVariant);
                cdna_position = Some(cdna_pos.to_string());
                cds_position = Some(cds_pos.to_string());
                protein_position = Some(prot_pos.to_string());
            }
            BreakendPosition::FivePrimeUtr { cdna_pos } => {
                consequences.push(Consequence::FivePrimeUtrVariant);
                cdna_position = Some(cdna_pos.to_string());
            }
            BreakendPosition::ThreePrimeUtr { cdna_pos } => {
                consequences.push(Consequence::ThreePrimeUtrVariant);
                cdna_position = Some(cdna_pos.to_string());
            }
            BreakendPosition::Intron {
                dist_to_donor,
                dist_to_acceptor,
            } => {
                // trimmed intron boundaries: Ensembl sets its `intronic` flag with
                // `overlap($r_start, $r_end, $intron_start + 2, $intron_end - 2)`
                // (`BaseTranscriptVariationAllele.pm:143-150`). {`dist_to_donor`,
                // `dist_to_acceptor`} is a strand permutation of {`bp - intron.start`,
                // `intron.end - bp`}, so requiring both to be at least 2 is that same
                // interval with no strand case; an intron of 4 bp or less is never
                // `intronic`.
                // A breakend inside a frameshift intron takes its region's term, not
                // the intronic one: the coding or UTR term of `frameshift_intron_span`
                // or the non-coding term below on a transcript without a translation.
                if let Some(span) = super::frameshift_intron_span(transcript, bp, bp) {
                    // `within_cds` and the UTR predicates need a translation
                    // (`Utils/VariationEffect.pm:656`, `:698`, `:715`).
                    if is_coding {
                        if span.coding {
                            consequences.push(Consequence::CodingSequenceVariant);
                        }
                        if span.five_prime_utr {
                            consequences.push(Consequence::FivePrimeUtrVariant);
                        }
                        if span.three_prime_utr {
                            consequences.push(Consequence::ThreePrimeUtrVariant);
                        }
                    }
                } else if dist_to_donor >= 2 && dist_to_acceptor >= 2 {
                    consequences.push(Consequence::IntronVariant);
                }
                if super::overlaps_polypyrimidine_tract(transcript, bp, bp) {
                    consequences.push(Consequence::SplicePolypyrimidineTractVariant);
                }
                if !is_coding {
                    consequences.push(Consequence::NonCodingTranscriptVariant);
                }
            }
            BreakendPosition::NonCodingExon { cdna_pos } => {
                if is_mature_mirna_sv(transcript, bp, bp) {
                    consequences.push(Consequence::MatureMirnaVariant);
                } else {
                    consequences.push(Consequence::NonCodingTranscriptExonVariant);
                }
                // Ensembl VEP: within_non_coding_gene requires not non_coding_exon_variant
                // and not mature_miRNA. So non_coding_transcript_variant is not added
                // when there IS exon overlap (either type).
                cdna_position = Some(cdna_pos.to_string());
            }
        }
    }

    // `within_nmd_transcript` (`Utils/VariationEffect.pm`) is `within_transcript`
    // on the local variation feature's own span and the transcript's biotype, so
    // a mate breakend inside the transcript earns `feature_truncation` but never
    // this term when the local breakend lies outside the body. The span runs
    // from the breakend to the record's END when that lies past it.
    let local_end = variant.sv_end.unwrap_or(variant.end).max(bp);
    let local_within_transcript = bp <= transcript.end && local_end >= transcript.start;
    if transcript.facts().is_nmd
        && local_within_transcript
        && (overlaps_transcript || !consequences.is_empty())
        && !consequences.contains(&Consequence::NmdTranscriptVariant)
    {
        consequences.push(Consequence::NmdTranscriptVariant);
    }

    if consequences.is_empty() {
        if !overlaps_transcript {
            return None;
        }
        // A breakend inside the transcript that no predicate claims (the first or
        // last two bases of an intron) keeps its row under Ensembl VEP's default
        // term, `intergenic_variant` (`BaseVariationFeatureOverlapAllele.pm:285`).
        consequences.push(Consequence::IntergenicVariant);
    }

    let impact = consequences
        .iter()
        .map(|c| c.impact())
        .min_by_key(|i| match i {
            Impact::HIGH => 0,
            Impact::MODERATE => 1,
            Impact::LOW => 2,
            Impact::MODIFIER => 3,
        })
        .unwrap_or(Impact::MODIFIER);

    consequences.sort_by_key(|c| c.rank());

    let mut tc = TranscriptConsequence::for_transcript(transcript);
    tc.consequences = consequences;
    tc.impact = impact;
    tc.cdna_position = cdna_position;
    tc.cds_position = cds_position;
    tc.protein_position = protein_position;
    tc.distance = distance;
    if !is_coding {
        tc.protein_id_display = ProteinIdDisplay::Hidden;
    }
    Some(tc)
}

/// The mate-side row of a paired breakend: `transcript` lies on the mate chromosome
/// within the selection window of the mate coordinate, and the row describes the mate
/// breakend at that coordinate as `calculate` describes a local one. `feature_truncation`
/// when the mate lies inside the transcript, with the region term at that position
/// (`intron_variant`, `coding_sequence_variant`, the UTR terms,
/// `non_coding_transcript_exon_variant`, `non_coding_transcript_variant`,
/// `NMD_transcript_variant`); `upstream_gene_variant` or `downstream_gene_variant` with
/// the distance when it lies within the window outside; no row beyond it.
///
/// Ensembl's `feature_truncation` (`Utils/VariationEffect.pm:358`) is the one predicate
/// written for the breakend: it passes `$bvfoa->breakend`, the mate coordinate, into
/// `within_feature` with the seq-region test on. Every other predicate receives the
/// local variation feature (`BaseVariationFeatureOverlapAllele.pm:257,273`, `_bvfo_preds`
/// `:454`, `upstream` and `downstream` `Utils/VariationEffect.pm:444-458`), so on a
/// mate-side row Ensembl measures the local coordinate against the mate chromosome's
/// transcript: a coordinate on another chromosome, or a same-chromosome coordinate far
/// from the transcript, and the row falls to bare `feature_truncation` or to the default
/// `intergenic_variant` on a Transcript row. The region and distance terms here are
/// those of the mate coordinate instead, and so are the display columns (`EXON`,
/// `INTRON`), which is why the row is built through `calculate_consequences`.
pub fn calculate_paired_mate(
    variant: &InputVariant,
    transcript: &Arc<Transcript>,
    config: &crate::consequences::EffectsConfig,
) -> Option<TranscriptConsequence> {
    let mate = mate_breakpoint(variant)?;
    let mut row = crate::consequences::calculate_consequences(&mate, transcript, config)?;
    // A mate-side row names the region the mate lies in, not the codon
    // (`docs/divergences/defect-e.md`).
    if row.consequences.contains(&Consequence::StartLost) {
        row.consequences.retain(|c| *c != Consequence::StartLost);
        row.impact = super::most_severe_impact(&row.consequences);
    }
    Some(row)
}

/// The mate breakend of a paired allele as a point breakend on its own chromosome: the
/// bracket coordinate is both its position and its mate, so `calculate` reads the
/// position for the region and distance terms and the mate for `feature_truncation`.
fn mate_breakpoint(variant: &InputVariant) -> Option<InputVariant> {
    if variant.is_single_breakend {
        return None;
    }
    let mate_chr = variant.mate_chr.clone()?;
    let mate_pos = variant.mate_pos?;
    let mut mate = InputVariant::new(
        mate_chr.clone(),
        mate_pos,
        mate_pos,
        variant.ref_allele.clone(),
        variant.alt_alleles.first().cloned().unwrap_or_default(),
    );
    mate.variant_class = variant.variant_class;
    mate.is_structural = variant.is_structural;
    mate.is_single_breakend = false;
    mate.mate_id = variant.mate_id.clone();
    mate.mate_chr = Some(mate_chr);
    mate.mate_pos = Some(mate_pos);
    mate.sv_end = Some(mate_pos);
    Some(mate)
}

/// Position classification for a breakpoint within a transcript body.
enum BreakendPosition {
    CodingExon {
        cdna_pos: u64,
        cds_pos: u64,
        prot_pos: u64,
    },
    FivePrimeUtr {
        cdna_pos: u64,
    },
    ThreePrimeUtr {
        cdna_pos: u64,
    },
    Intron {
        dist_to_donor: u64,
        dist_to_acceptor: u64,
    },
    NonCodingExon {
        cdna_pos: u64,
    },
}

/// Classify where a genomic breakpoint falls within a transcript.
///
/// The breakpoint `bp` is guaranteed to be within `transcript.start..=transcript.end`.
fn classify_position_in_transcript(
    bp: u64,
    transcript: &Transcript,
    is_coding: bool,
) -> BreakendPosition {
    // Check introns first (they occupy more genomic space).
    for intron in &transcript.introns {
        if bp >= intron.start && bp <= intron.end {
            let dist_to_genomic_start = bp - intron.start;
            let dist_to_genomic_end = intron.end - bp;
            // Donor/acceptor assignment is strand-dependent:
            // Forward strand: donor at intron start, acceptor at intron end
            // Reverse strand: donor at intron end, acceptor at intron start
            let (dist_to_donor, dist_to_acceptor) = match transcript.strand {
                Strand::Forward => (dist_to_genomic_start, dist_to_genomic_end),
                Strand::Reverse => (dist_to_genomic_end, dist_to_genomic_start),
            };
            return BreakendPosition::Intron {
                dist_to_donor,
                dist_to_acceptor,
            };
        }
    }

    let cdna_pos = genomic_to_cdna(bp, transcript);

    if !is_coding {
        return BreakendPosition::NonCodingExon {
            cdna_pos: cdna_pos.unwrap_or(1),
        };
    }

    let cdna_coding_start = transcript.cdna_coding_start.unwrap_or(1);
    let cdna_coding_end = transcript.cdna_coding_end.unwrap_or(u64::MAX);

    if let Some(cp) = cdna_pos {
        if cp < cdna_coding_start {
            // cDNA positions are already transcript-oriented, so "before CDS start"
            // is always 5' UTR regardless of genomic strand.
            BreakendPosition::FivePrimeUtr { cdna_pos: cp }
        } else if cp > cdna_coding_end {
            BreakendPosition::ThreePrimeUtr { cdna_pos: cp }
        } else {
            let cds_pos = cp - cdna_coding_start + 1;
            let prot_pos = (cds_pos - 1) / 3 + 1;
            BreakendPosition::CodingExon {
                cdna_pos: cp,
                cds_pos,
                prot_pos,
            }
        }
    } else {
        // Exonic, but the mapper resolved no cDNA position: a coding exon with
        // unknown positions.
        BreakendPosition::CodingExon {
            cdna_pos: 0,
            cds_pos: 0,
            prot_pos: 0,
        }
    }
}

/// Map a genomic position to cDNA position using the transcript mapper pairs.
///
/// Returns `None` if the position doesn't map to any exon (shouldn't happen if
/// the caller already excluded introns).
fn genomic_to_cdna(bp: u64, transcript: &Transcript) -> Option<u64> {
    let vefc = transcript.vefc.as_ref()?;
    let mapper = vefc.mapper.as_ref()?;

    for pair in &mapper.exon_coord_mapper.pairs {
        if bp >= pair.to_start && bp <= pair.to_end {
            // Forward strand: offset from start of exonic block.
            // Reverse strand: offset from end of exonic block.
            let cdna = match transcript.strand {
                Strand::Forward => pair.from_start + (bp - pair.to_start),
                Strand::Reverse => pair.from_start + (pair.to_end - bp),
            };
            return Some(cdna);
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::consequences::EffectsConfig;
    use crate::test_helpers::make_test_transcript;
    use vep_core::consequence::FeatureType;
    use vep_core::variant::VariantClass;

    /// [`super::calculate`] on a transcript the test owns: the row shares a copy of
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

    /// [`super::calculate_paired_mate`] on a transcript the test owns.
    fn calculate_paired_mate(
        variant: &InputVariant,
        transcript: &Transcript,
        config: &EffectsConfig,
    ) -> Option<TranscriptConsequence> {
        super::calculate_paired_mate(variant, &Arc::new(transcript.clone()), config)
    }

    /// Build a BND variant at a given position.
    fn make_bnd(pos: u64) -> InputVariant {
        let mut v = InputVariant::new("21".into(), pos, pos, b"N".to_vec(), b"-".to_vec());
        v.variant_class = VariantClass::Translocation;
        v.is_structural = true;
        v.mate_id = Some("bnd_mate".into());
        v
    }

    fn make_native_single_breakend(pos: u64) -> InputVariant {
        let mut v = make_bnd(pos);
        v.alt_alleles = vec![b"A.".to_vec()];
        v.allele_string = "N/A.".into();
        v.is_single_breakend = true;
        v.mate_id = None;
        v
    }

    /// A breakend inside a frameshift intron takes the region's term. Ensembl VEP
    /// 116.3 writes `coding_sequence_variant` for a single breakend inside a 9-base
    /// coding intron of a forward-strand transcript, `5_prime_UTR_variant` and
    /// `3_prime_UTR_variant` inside a 7-base and a 13-base UTR intron, and
    /// `feature_truncation` beside the term for a bracket breakend whose mate lies in
    /// the transcript, on the intron's first base as on its inner ones.
    #[test]
    fn a_breakend_inside_a_frameshift_intron_takes_its_region_term() {
        let tx = crate::sv::deletion::frameshift_intron_test_transcript();
        for (pos, region) in [
            (25_000_023, Consequence::FivePrimeUtrVariant),
            (25_002_101, Consequence::CodingSequenceVariant),
            (25_002_105, Consequence::CodingSequenceVariant),
            (25_002_109, Consequence::CodingSequenceVariant),
            (25_005_007, Consequence::ThreePrimeUtrVariant),
        ] {
            let single = calculate(&make_native_single_breakend(pos), &tx, 5000, 5000)
                .expect("the breakend lies inside the transcript");
            assert_eq!(single.consequences.to_vec(), vec![region], "{pos}");
            let paired = calculate(&make_bnd(pos), &tx, 5000, 5000)
                .expect("the breakend lies inside the transcript");
            assert_eq!(
                paired.consequences.to_vec(),
                vec![Consequence::FeatureTruncation, region],
                "{pos}"
            );
        }
        // Without a translation `within_cds` and the UTR predicates are 0
        // (`Utils/VariationEffect.pm:656`, `:698`, `:715`), so the breakend takes the
        // context term alone, whatever coding range the coordinate mapper carries.
        let mut untranslated = tx.clone();
        untranslated.biotype = "lncRNA".into();
        untranslated.coding_region_start = None;
        untranslated.coding_region_end = None;
        untranslated.translation = None;
        for pos in [25_000_023, 25_002_105, 25_005_007] {
            let single = calculate(&make_native_single_breakend(pos), &untranslated, 5000, 5000)
                .expect("the breakend lies inside the transcript");
            assert_eq!(
                single.consequences.to_vec(),
                vec![Consequence::NonCodingTranscriptVariant],
                "{pos}"
            );
        }
    }

    // ---- Test transcript layout (from make_test_transcript) ----
    //   Exon 1:   25_000_000 - 25_000_299  (cDNA 1-300)
    //   Intron 1: 25_000_300 - 25_001_999
    //   Exon 2:   25_002_000 - 25_002_299  (cDNA 301-600)
    //   Intron 2: 25_002_300 - 25_003_999
    //   Exon 3:   25_004_000 - 25_006_000  (cDNA 601-2601)
    //
    //   CDS: cDNA 51-900  (genomic 25_000_050 - 25_004_299)
    //   5' UTR: cDNA 1-50  (genomic 25_000_000 - 25_000_049)
    //   3' UTR: cDNA 901-2601 (genomic 25_004_300 - 25_006_000)

    #[test]
    fn test_bnd_upstream_forward_strand() {
        let tx = make_test_transcript();
        let v = make_bnd(24_999_000); // 1000bp upstream
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert!(tc.consequences.contains(&Consequence::UpstreamGeneVariant));
        assert_eq!(tc.impact, Impact::MODIFIER);
        assert_eq!(tc.distance, Some(1000));
    }

    #[test]
    fn test_bnd_upstream_paired_with_mate_inside_gets_truncation_and_upstream() {
        // Paired BND upstream of transcript, mate falls inside transcript body.
        // Ensembl VEP: emits feature_truncation + upstream_gene_variant together.
        let tx = make_test_transcript(); // 25_000_000 - 25_006_000
        let mut v = make_bnd(24_999_000); // 1000bp upstream
        v.mate_chr = Some("21".into());
        v.mate_pos = Some(25_003_000); // Inside transcript body
        v.is_single_breakend = false;
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert!(
            tc.consequences.contains(&Consequence::FeatureTruncation),
            "Paired BND upstream with mate inside transcript should have feature_truncation"
        );
        assert!(
            tc.consequences.contains(&Consequence::UpstreamGeneVariant),
            "Paired BND with mate inside should also get upstream_gene_variant (Ensembl VEP parity)"
        );
        assert_eq!(tc.impact, Impact::HIGH);
        assert_eq!(tc.distance, Some(1000));
    }

    #[test]
    fn test_bnd_upstream_paired_with_mate_outside_returns_none() {
        // Paired BND upstream of transcript, mate also outside → no consequences at all.
        // Ensembl VEP: paired alleles outside the transcript body with no mate inside
        // produce no transcript-level consequence.
        let tx = make_test_transcript();
        let mut v = make_bnd(24_999_000); // 1000bp upstream
        v.mate_chr = Some("21".into());
        v.mate_pos = Some(24_990_000); // Also outside transcript
        v.is_single_breakend = false;
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(
            result.is_none(),
            "Paired BND upstream with mate outside should return None (no consequences)"
        );
    }

    #[test]
    fn test_bnd_downstream_forward_strand() {
        let tx = make_test_transcript();
        let v = make_bnd(25_007_000); // 1000bp downstream
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert!(tc
            .consequences
            .contains(&Consequence::DownstreamGeneVariant));
        assert_eq!(tc.impact, Impact::MODIFIER);
        assert_eq!(tc.distance, Some(1000));
    }

    #[test]
    fn test_bnd_too_far_returns_none() {
        let tx = make_test_transcript();
        let v = make_bnd(24_990_000); // 10000bp upstream, beyond 5000 limit
        let result = calculate(&v, &tx, 5000, 5000);
        assert!(result.is_none());
    }

    #[test]
    fn test_bnd_in_5prime_utr() {
        let tx = make_test_transcript();
        // 5' UTR is genomic 25_000_000 - 25_000_049 (cDNA 1-50).
        let v = make_bnd(25_000_025);
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert!(tc.consequences.contains(&Consequence::FivePrimeUtrVariant));
        assert!(tc.consequences.contains(&Consequence::FeatureTruncation));
        assert_eq!(tc.impact, Impact::HIGH);
        assert_eq!(tc.cdna_position, Some("26".to_string()));
    }

    #[test]
    fn test_bnd_in_3prime_utr() {
        let tx = make_test_transcript();
        // 3' UTR is genomic 25_004_300 - 25_006_000 (cDNA 901-2601).
        let v = make_bnd(25_004_500);
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert!(tc.consequences.contains(&Consequence::ThreePrimeUtrVariant));
        assert!(tc.consequences.contains(&Consequence::FeatureTruncation));
        assert_eq!(tc.impact, Impact::HIGH);
    }

    #[test]
    fn test_bnd_in_coding_exon() {
        let tx = make_test_transcript();
        // CDS in exon 1: genomic 25_000_050 - 25_000_299 (cDNA 51-300, CDS 1-250).
        let v = make_bnd(25_000_100);
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert!(tc.consequences.contains(&Consequence::FeatureTruncation));
        assert!(tc
            .consequences
            .contains(&Consequence::CodingSequenceVariant));
        assert_eq!(tc.impact, Impact::HIGH);
        // cDNA pos: 25_000_100 - 25_000_000 + 1 = 101
        assert_eq!(tc.cdna_position, Some("101".to_string()));
        // CDS pos: 101 - 51 + 1 = 51
        assert_eq!(tc.cds_position, Some("51".to_string()));
        // Protein pos: (51 - 1) / 3 + 1 = 17
        assert_eq!(tc.protein_position, Some("17".to_string()));
    }

    /// A breakend on a base of the start codon, 25_000_050-25_000_052, is `start_lost`,
    /// as Ensembl VEP 116.3 writes it for a record with and without a mate; the row of
    /// a mate that lies there names its region alone.
    #[test]
    fn a_breakend_in_the_start_codon_is_start_lost() {
        let tx = make_test_transcript();
        for bp in 25_000_050..=25_000_052 {
            let row = calculate(&make_native_single_breakend(bp), &tx, 5000, 5000)
                .expect("the breakend's row");
            assert_eq!(
                row.consequences.to_vec(),
                [Consequence::StartLost, Consequence::CodingSequenceVariant]
            );
            assert_eq!(row.impact, Impact::HIGH);
        }
        let mate_side = calculate_paired_mate(
            &make_cross_chromosome_bnd(25_000_051),
            &tx,
            &EffectsConfig::default(),
        )
        .expect("the mate's row");
        assert_eq!(
            mate_side.consequences.to_vec(),
            [
                Consequence::FeatureTruncation,
                Consequence::CodingSequenceVariant
            ]
        );
        let after = calculate(&make_native_single_breakend(25_000_053), &tx, 5000, 5000)
            .expect("the breakend's row");
        assert_eq!(
            after.consequences.to_vec(),
            [Consequence::CodingSequenceVariant]
        );
    }

    #[test]
    fn test_bnd_in_coding_exon2() {
        let tx = make_test_transcript();
        // CDS in exon 2: genomic 25_002_000 - 25_002_299 (cDNA 301-600, CDS 251-550).
        let v = make_bnd(25_002_150);
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert!(tc.consequences.contains(&Consequence::FeatureTruncation));
        assert!(tc
            .consequences
            .contains(&Consequence::CodingSequenceVariant));
        assert_eq!(tc.impact, Impact::HIGH);
        // cDNA pos: 301 + (25_002_150 - 25_002_000) = 451
        assert_eq!(tc.cdna_position, Some("451".to_string()));
        // CDS pos: 451 - 51 + 1 = 401
        assert_eq!(tc.cds_position, Some("401".to_string()));
    }

    #[test]
    fn test_bnd_in_intron() {
        let tx = make_test_transcript();
        let v = make_bnd(25_001_000); // Middle of intron 1
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        // Ensembl VEP adds feature_truncation when the allele's own breakend lies in
        // the transcript body, in an intron as in an exon.
        assert!(tc.consequences.contains(&Consequence::FeatureTruncation));
        assert!(tc.consequences.contains(&Consequence::IntronVariant));
        assert_eq!(tc.impact, Impact::HIGH);
        assert!(tc.cdna_position.is_none());
    }

    #[test]
    fn test_bnd_intron_near_donor_splice_site() {
        let tx = make_test_transcript();
        // Intron 1 starts at 25_000_300. Position +0 from donor = splice donor site.
        // Ensembl VEP does not add splice_donor_variant for SVs, only polypyrimidine tract.
        let v = make_bnd(25_000_300);
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert!(tc.consequences.contains(&Consequence::FeatureTruncation));
        // No `intron_variant` either: this position is one of the two invariant donor
        // bases Ensembl's `intronic` flag excludes via `$intron_start + 2`.
        assert!(!tc.consequences.contains(&Consequence::IntronVariant));
        assert!(
            !tc.consequences.contains(&Consequence::SpliceDonorVariant),
            "BNDs should not get splice_donor_variant (Ensembl VEP parity)"
        );
        assert_eq!(tc.impact, Impact::HIGH);
    }

    #[test]
    fn test_bnd_intron_near_acceptor_splice_site() {
        let tx = make_test_transcript();
        // Intron 1 ends at 25_001_999. Position at end = splice acceptor site.
        // Ensembl VEP does not add splice_acceptor_variant for SVs.
        let v = make_bnd(25_001_999);
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert!(tc.consequences.contains(&Consequence::FeatureTruncation));
        // No `intron_variant`: an invariant acceptor base, excluded by `$intron_end - 2`.
        assert!(!tc.consequences.contains(&Consequence::IntronVariant));
        assert!(
            !tc.consequences
                .contains(&Consequence::SpliceAcceptorVariant),
            "BNDs should not get splice_acceptor_variant (Ensembl VEP parity)"
        );
        assert_eq!(tc.impact, Impact::HIGH);
    }

    /// Pins the exact trimmed boundary: offsets 0 and 1 from either intron end are
    /// not `intronic`, offset 2 is the first base that is, per
    /// `overlap($r_start, $r_end, $intron_start + 2, $intron_end - 2)`
    /// (`BaseTranscriptVariationAllele.pm:143-150`).
    #[test]
    fn test_bnd_intron_variant_starts_two_bases_inside_the_intron() {
        let tx = make_test_transcript();
        // Intron 1: 25_000_300 - 25_001_999.
        for (offset_from_start, want_intronic) in [(0u64, false), (1, false), (2, true), (3, true)]
        {
            let v = make_bnd(25_000_300 + offset_from_start);
            let tc = calculate(&v, &tx, 5000, 5000).unwrap();
            assert_eq!(
                tc.consequences.contains(&Consequence::IntronVariant),
                want_intronic,
                "donor side, offset {offset_from_start}: got {:?}",
                tc.consequences
            );
        }
        for (offset_from_end, want_intronic) in [(0u64, false), (1, false), (2, true), (3, true)] {
            let v = make_bnd(25_001_999 - offset_from_end);
            let tc = calculate(&v, &tx, 5000, 5000).unwrap();
            assert_eq!(
                tc.consequences.contains(&Consequence::IntronVariant),
                want_intronic,
                "acceptor side, offset {offset_from_end}: got {:?}",
                tc.consequences
            );
        }
    }

    #[test]
    fn test_bnd_intron_polypyrimidine_tract() {
        let tx = make_test_transcript();
        // Intron 1 ends at 25_001_999. Position 10 bases from acceptor.
        // dist_to_acceptor = 25_001_999 - 25_001_989 = 10 (in polypyrimidine range 2..=16).
        let v = make_bnd(25_001_989);
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert!(tc.consequences.contains(&Consequence::FeatureTruncation));
        assert!(tc.consequences.contains(&Consequence::IntronVariant));
        assert!(tc
            .consequences
            .contains(&Consequence::SplicePolypyrimidineTractVariant));
    }

    #[test]
    fn test_bnd_intron_polypyrimidine_tract_reverse_strand() {
        // Reverse strand: donor is at intron END, acceptor at intron start.
        // Intron 1: 25_000_300 - 25_001_999.
        // Position 25_000_310 is 10bp from genomic start (=acceptor on reverse strand).
        // dist_to_acceptor = 25_000_310 - 25_000_300 = 10 (in polypyrimidine range 2..=16).
        let mut tx = make_test_transcript();
        tx.strand = Strand::Reverse;
        if let Some(ref mut vefc) = tx.vefc {
            if let Some(ref mut mapper) = vefc.mapper {
                for pair in &mut mapper.exon_coord_mapper.pairs {
                    pair.ori = -1;
                }
            }
        }
        let v = make_bnd(25_000_310);
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert!(tc.consequences.contains(&Consequence::FeatureTruncation));
        assert!(tc.consequences.contains(&Consequence::IntronVariant));
        assert!(
            tc.consequences
                .contains(&Consequence::SplicePolypyrimidineTractVariant),
            "Reverse-strand BND 10bp from acceptor (genomic start) should have polypyrimidine tract"
        );
    }

    #[test]
    fn test_bnd_intron_no_splice_donor_reverse_strand() {
        // Reverse strand: donor is at intron END (25_001_999).
        // Ensembl VEP does not add splice_donor_variant for SVs.
        let mut tx = make_test_transcript();
        tx.strand = Strand::Reverse;
        if let Some(ref mut vefc) = tx.vefc {
            if let Some(ref mut mapper) = vefc.mapper {
                for pair in &mut mapper.exon_coord_mapper.pairs {
                    pair.ori = -1;
                }
            }
        }
        let v = make_bnd(25_001_999);
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert!(tc.consequences.contains(&Consequence::FeatureTruncation));
        // No `intron_variant`: the trimmed exclusion is symmetric in genomic
        // coordinates, so it holds on the reverse strand at the same two bases.
        assert!(!tc.consequences.contains(&Consequence::IntronVariant));
        assert!(
            !tc.consequences.contains(&Consequence::SpliceDonorVariant),
            "BNDs should not get splice_donor_variant (Ensembl VEP parity)"
        );
    }

    #[test]
    fn test_bnd_feature_truncation_mate_inside_transcript() {
        // Paired BND with mate inside the transcript → feature_truncation added.
        let tx = make_test_transcript();
        let mut v = make_bnd(25_001_000); // Intron 1
        v.mate_chr = Some("21".into());
        v.mate_pos = Some(25_003_000); // Inside transcript (intron 2)
        v.is_single_breakend = false;
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert!(
            tc.consequences.contains(&Consequence::FeatureTruncation),
            "BND with mate inside transcript should have feature_truncation"
        );
        assert!(tc.consequences.contains(&Consequence::IntronVariant));
    }

    #[test]
    fn test_bnd_no_feature_truncation_mate_outside_transcript() {
        // Paired BND with mate outside the transcript body but within the 5 kb
        // selection window → the bracket allele exists for the transcript and
        // carries the local POS's positional term, with NO feature_truncation.
        let tx = make_test_transcript();
        let mut v = make_bnd(25_001_000); // Intron 1 (inside transcript)
        v.mate_chr = Some("21".into());
        v.mate_pos = Some(24_997_000); // 3 kb before the transcript start
        v.is_single_breakend = false;
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert!(
            !tc.consequences.contains(&Consequence::FeatureTruncation),
            "BND with mate outside transcript should not have feature_truncation"
        );
        assert!(tc.consequences.contains(&Consequence::IntronVariant));
        assert_eq!(tc.impact, Impact::MODIFIER); // No HIGH impact without truncation
    }

    #[test]
    fn test_bnd_bracket_allele_with_mate_beyond_5kb_is_not_built_for_the_transcript() {
        // The local POS is inside the transcript (intron 1) and the mate is 10 kb
        // before its start. `_close_to_feature` rejects the bracket entry, so
        // Ensembl writes no row for this allele on this transcript; the `A.` allele
        // carries the local intron_variant.
        let tx = make_test_transcript();
        let mut v = make_bnd(25_001_000);
        v.mate_chr = Some("21".into());
        v.mate_pos = Some(24_990_000);
        v.is_single_breakend = false;
        assert!(
            calculate(&v, &tx, 5000, 5000).is_none(),
            "mate 10 kb outside the transcript: no bracket allele for it"
        );

        // The window is inclusive at exactly MAX_DISTANCE_FROM_TRANSCRIPT.
        v.mate_pos = Some(25_000_000 - 5000);
        assert!(
            calculate(&v, &tx, 5000, 5000).is_some(),
            "mate exactly 5 kb before the transcript start is within the window"
        );
        v.mate_pos = Some(25_000_000 - 5001);
        assert!(
            calculate(&v, &tx, 5000, 5000).is_none(),
            "mate 5,001 bp before the transcript start is outside the window"
        );
    }

    #[test]
    fn test_bnd_no_feature_truncation_mate_different_chromosome() {
        // Paired BND with mate on different chromosome → NO feature_truncation.
        let tx = make_test_transcript();
        let mut v = make_bnd(25_001_000); // Intron 1 (inside transcript)
        v.mate_chr = Some("1".into()); // Different chromosome
        v.mate_pos = Some(12345678);
        v.is_single_breakend = false;
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert!(
            !tc.consequences.contains(&Consequence::FeatureTruncation),
            "BND with mate on different chromosome should not have feature_truncation"
        );
        assert!(tc.consequences.contains(&Consequence::IntronVariant));
    }

    #[test]
    fn test_bnd_non_coding_intron() {
        let mut tx = make_test_transcript();
        tx.biotype = "lncRNA".into();
        tx.coding_region_start = None;
        tx.coding_region_end = None;
        tx.cdna_coding_start = None;
        tx.cdna_coding_end = None;
        tx.translation = None;
        tx.protein_id = None;

        let v = make_bnd(25_001_000); // Intron 1
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        // Ensembl VEP adds feature_truncation when the allele's own breakend lies in
        // the transcript body, in an intron of a non-coding transcript as elsewhere.
        assert!(tc.consequences.contains(&Consequence::FeatureTruncation));
        assert!(tc.consequences.contains(&Consequence::IntronVariant));
        assert!(tc
            .consequences
            .contains(&Consequence::NonCodingTranscriptVariant));
        assert_eq!(tc.impact, Impact::HIGH);
    }

    #[test]
    fn test_bnd_non_coding_exon() {
        let mut tx = make_test_transcript();
        tx.biotype = "lncRNA".into();
        tx.coding_region_start = None;
        tx.coding_region_end = None;
        tx.cdna_coding_start = None;
        tx.cdna_coding_end = None;
        tx.translation = None;
        tx.protein_id = None;

        let v = make_bnd(25_000_100); // Exon 1
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert!(tc.consequences.contains(&Consequence::FeatureTruncation));
        assert!(tc
            .consequences
            .contains(&Consequence::NonCodingTranscriptExonVariant));
        // Ensembl VEP: within_non_coding_gene requires not non_coding_exon_variant.
        // So non_coding_transcript_variant is not added when there IS exon overlap.
        assert!(
            !tc.consequences
                .contains(&Consequence::NonCodingTranscriptVariant),
            "BND in non-coding exon should not have non_coding_transcript_variant"
        );
        assert_eq!(tc.impact, Impact::HIGH);
    }

    #[test]
    fn test_bnd_at_transcript_start_boundary() {
        let tx = make_test_transcript();
        // Exactly at transcript start (25_000_000), which is in the 5' UTR.
        let v = make_bnd(25_000_000);
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert!(tc.consequences.contains(&Consequence::FivePrimeUtrVariant));
        assert!(tc.consequences.contains(&Consequence::FeatureTruncation));
    }

    #[test]
    fn test_bnd_at_transcript_end_boundary() {
        let tx = make_test_transcript();
        // Exactly at transcript end (25_006_000), which is in the 3' UTR.
        let v = make_bnd(25_006_000);
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert!(tc.consequences.contains(&Consequence::ThreePrimeUtrVariant));
        assert!(tc.consequences.contains(&Consequence::FeatureTruncation));
    }

    #[test]
    fn test_bnd_no_splice_donor_sub_terms() {
        let tx = make_test_transcript();
        // Intron 1 starts at 25_000_300. Position +4 = donor 5th base.
        // Ensembl VEP does not add splice_donor_5th_base or splice_region for SVs.
        let v = make_bnd(25_000_304);
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert!(
            !tc.consequences
                .contains(&Consequence::SpliceDonor5thBaseVariant),
            "BNDs should not get splice sub-terms (Ensembl VEP parity)"
        );
        assert!(!tc
            .consequences
            .contains(&Consequence::SpliceDonorRegionVariant));
        assert!(!tc.consequences.contains(&Consequence::SpliceRegionVariant));
    }

    #[test]
    fn test_bnd_no_splice_donor_region() {
        let tx = make_test_transcript();
        // Intron 1 starts at 25_000_300. Position +3 = donor region.
        // Ensembl VEP does not add splice_donor_region or splice_region for SVs.
        let v = make_bnd(25_000_303);
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert!(
            !tc.consequences
                .contains(&Consequence::SpliceDonorRegionVariant),
            "BNDs should not get splice_donor_region (Ensembl VEP parity)"
        );
        assert!(
            !tc.consequences.contains(&Consequence::SpliceRegionVariant),
            "BNDs should not get splice_region_variant (Ensembl VEP parity)"
        );
    }

    #[test]
    fn test_bnd_strand_reported_correctly() {
        let tx = make_test_transcript();
        let v = make_bnd(25_000_100);
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert_eq!(tc.strand, 1);
    }

    #[test]
    fn test_bnd_metadata_fields() {
        let tx = make_test_transcript();
        let v = make_bnd(25_000_100);
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert_eq!(tc.transcript_id(), "ENST00000000001");
        assert_eq!(tc.gene_id(), "ENSG00000000001");
        assert_eq!(tc.gene_symbol(), Some("TEST1"));
        assert_eq!(tc.biotype(), Some("protein_coding"));
        assert!(tc.canonical);
        assert_eq!(tc.feature_type, FeatureType::Transcript);
    }

    #[test]
    fn test_bnd_row_takes_span_rank_strand_and_gated_protein_id() {
        let mut tx = make_test_transcript();
        tx.strand = Strand::Reverse;
        tx.id_rank = 7;
        let v = make_bnd(25_001_000); // Intron 1
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert_eq!(tc.strand, -1);
        assert_eq!((tc.feature_start, tc.feature_end), (tx.start, tx.end));
        assert_eq!(tc.id_rank, 7);
        assert_eq!(tc.protein_id().as_deref(), Some("ENSP00000000001"));

        tx.coding_region_start = None;
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert_eq!(
            tc.protein_id(),
            None,
            "has_cds() reads coding_region_start, so a transcript without one reports no protein id however it names one"
        );
    }

    #[test]
    fn test_bnd_coding_exon_in_exon3() {
        let tx = make_test_transcript();
        // CDS in exon 3: genomic 25_004_000 - 25_004_299 (cDNA 601-900, CDS 551-850).
        let v = make_bnd(25_004_100);
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert!(tc.consequences.contains(&Consequence::FeatureTruncation));
        assert!(tc
            .consequences
            .contains(&Consequence::CodingSequenceVariant));
        // cDNA pos: 601 + (25_004_100 - 25_004_000) = 701
        assert_eq!(tc.cdna_position, Some("701".to_string()));
        // CDS pos: 701 - 51 + 1 = 651
        assert_eq!(tc.cds_position, Some("651".to_string()));
    }

    #[test]
    fn test_bnd_intron2() {
        let tx = make_test_transcript();
        // Intron 2: 25_002_300 - 25_003_999.
        let v = make_bnd(25_003_000);
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert!(tc.consequences.contains(&Consequence::FeatureTruncation));
        assert!(tc.consequences.contains(&Consequence::IntronVariant));
        assert_eq!(tc.impact, Impact::HIGH);
    }

    /// A paired allele whose record sits on chromosome 1 and whose bracket names
    /// chromosome 21 at `mate_pos`: the shape of every mate-side row.
    fn make_cross_chromosome_bnd(mate_pos: u64) -> InputVariant {
        let mut v = InputVariant::new(
            "1".into(),
            14_374_334,
            14_374_334,
            b"A".to_vec(),
            format!("]21:{mate_pos}]A").into_bytes(),
        );
        v.variant_class = VariantClass::Translocation;
        v.is_structural = true;
        v.is_single_breakend = false;
        v.mate_id = Some("bnd_mate".into());
        v.mate_chr = Some("21".into());
        v.mate_pos = Some(mate_pos);
        v.sv_end = Some(14_374_334);
        v
    }

    #[test]
    fn test_paired_mate_inside_intron_is_truncation_and_intron_variant() {
        let tx = make_test_transcript();
        let v = make_cross_chromosome_bnd(25_001_000); // intron 1
        let tc = calculate_paired_mate(&v, &tx, &EffectsConfig::default()).unwrap();
        assert_eq!(
            tc.consequences.to_vec(),
            vec![Consequence::FeatureTruncation, Consequence::IntronVariant]
        );
        assert_eq!(tc.impact, Impact::HIGH);
        assert!(tc.distance.is_none());
    }

    #[test]
    fn test_paired_mate_inside_cds_exon_is_truncation_and_coding_sequence_variant() {
        let tx = make_test_transcript();
        let v = make_cross_chromosome_bnd(25_002_100); // exon 2, inside the CDS
        let tc = calculate_paired_mate(&v, &tx, &EffectsConfig::default()).unwrap();
        assert_eq!(
            tc.consequences.to_vec(),
            vec![
                Consequence::FeatureTruncation,
                Consequence::CodingSequenceVariant
            ]
        );
    }

    #[test]
    fn test_paired_mate_outside_within_window_is_distance_term_never_intergenic() {
        let tx = make_test_transcript(); // forward strand, 25_000_000-25_006_000
        let downstream = make_cross_chromosome_bnd(25_006_577);
        let tc = calculate_paired_mate(&downstream, &tx, &EffectsConfig::default()).unwrap();
        assert_eq!(
            tc.consequences.to_vec(),
            vec![Consequence::DownstreamGeneVariant]
        );
        assert_eq!(tc.distance, Some(577));
        assert_eq!(tc.impact, Impact::MODIFIER);

        let upstream = make_cross_chromosome_bnd(24_997_000);
        let tc = calculate_paired_mate(&upstream, &tx, &EffectsConfig::default()).unwrap();
        assert_eq!(
            tc.consequences.to_vec(),
            vec![Consequence::UpstreamGeneVariant]
        );
        assert_eq!(tc.distance, Some(3000));
    }

    /// A mate 5,500 bp before the transcript under `--distance 6000` gets the
    /// distance row, `upstream_gene_variant` with DISTANCE 5500, as a mate within
    /// the default window does, and no row under the default 5,000. Ensembl VEP
    /// writes no row for that mate at any `--distance` above 5,000: the flag
    /// rewrites `$UPSTREAM_DISTANCE` and `$DOWNSTREAM_DISTANCE` (ensembl-vep
    /// BaseRunner.pm:511-512), while `_close_to_feature` admits a bracket allele
    /// through the compile-time `MAX_DISTANCE_FROM_TRANSCRIPT` of 5,000
    /// (StructuralVariationOverlap.pm:157, Utils/VariationEffect.pm:60), so the
    /// mate's overlap carries no allele, which also withholds the intergenic row
    /// (StructuralVariationFeature.pm:679), and the record leaves the output. The
    /// window here follows the flag.
    #[test]
    fn test_paired_mate_within_a_widened_distance_gets_the_distance_row() {
        let tx = make_test_transcript(); // forward strand, 25_000_000-25_006_000
        let v = make_cross_chromosome_bnd(25_000_000 - 5_500);
        let widened = EffectsConfig {
            upstream_distance: 6_000,
            downstream_distance: 6_000,
            ..Default::default()
        };
        let tc = calculate_paired_mate(&v, &tx, &widened).unwrap();
        assert_eq!(
            tc.consequences.to_vec(),
            vec![Consequence::UpstreamGeneVariant]
        );
        assert_eq!(tc.distance, Some(5_500));
        assert_eq!(tc.impact, Impact::MODIFIER);
        assert!(calculate_paired_mate(&v, &tx, &EffectsConfig::default()).is_none());
    }

    #[test]
    fn test_paired_mate_beyond_window_has_no_row() {
        let tx = make_test_transcript();
        let v = make_cross_chromosome_bnd(24_990_000);
        assert!(calculate_paired_mate(&v, &tx, &EffectsConfig::default()).is_none());
        let single = make_native_single_breakend(25_001_000);
        assert!(
            calculate_paired_mate(&single, &tx, &EffectsConfig::default()).is_none(),
            "a single-breakend allele has no mate side"
        );
    }

    /// The local coordinate plays no part: the same mate on the same chromosome as
    /// the record, which lies 10 kb beyond the transcript, gets the same row as the
    /// cross-chromosome shape.
    #[test]
    fn test_paired_mate_row_does_not_read_the_local_coordinate() {
        let tx = make_test_transcript();
        let mut v = make_bnd(25_016_000); // 10 kb beyond the transcript end
        v.mate_chr = Some("21".into());
        v.mate_pos = Some(25_001_000);
        let tc = calculate_paired_mate(&v, &tx, &EffectsConfig::default()).unwrap();
        assert_eq!(
            tc.consequences.to_vec(),
            vec![Consequence::FeatureTruncation, Consequence::IntronVariant]
        );
    }

    #[test]
    fn test_native_single_breakend_in_intron_has_no_feature_truncation() {
        let tx = make_test_transcript();
        let v = make_native_single_breakend(25_001_000);
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert_eq!(tc.consequences.to_vec(), vec![Consequence::IntronVariant]);
        assert_eq!(tc.impact, Impact::MODIFIER);
    }

    #[test]
    fn test_native_single_breakend_in_three_prime_utr_has_no_feature_truncation() {
        let tx = make_test_transcript();
        let v = make_native_single_breakend(25_004_500);
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert_eq!(
            tc.consequences.to_vec(),
            vec![Consequence::ThreePrimeUtrVariant]
        );
        assert_eq!(tc.impact, Impact::MODIFIER);
    }

    #[test]
    fn test_bnd_consequences_sorted_by_rank() {
        let tx = make_test_transcript();
        let v = make_bnd(25_000_300);
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();

        // Verify consequences are sorted by rank (lower rank = more severe = first).
        for window in tc.consequences.windows(2) {
            assert!(
                window[0].rank() <= window[1].rank(),
                "Consequences not sorted: {:?} (rank {}) should come before {:?} (rank {})",
                window[0],
                window[0].rank(),
                window[1],
                window[1].rank(),
            );
        }
    }

    /// A `<BND>` that names no mate is a single breakend without a breakend string,
    /// so `feature_truncation`'s live arm (`Utils/VariationEffect.pm:357-358`,
    /// `within_feature` on `$bvfoa->breakend`) tests the empty breakend ensembl-vep's
    /// `OutputFactory.pm:2038` autovivifies before the terms are computed, whose
    /// chromosome matches no feature's, and the row keeps the region term alone:
    /// Ensembl VEP 116.3 writes `coding_sequence_variant` for a bare `<BND>` inside a
    /// coding exon, as for a native `N.`.
    #[test]
    fn a_bnd_that_names_no_mate_takes_no_feature_truncation() {
        let tx = make_test_transcript();
        let mut v = make_native_single_breakend(25_000_100);
        v.alt_alleles = vec![b"<BND>".to_vec()];
        v.allele_string = "N/<BND>".into();
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert_eq!(
            tc.consequences.to_vec(),
            vec![Consequence::CodingSequenceVariant]
        );
    }

    #[test]
    fn test_native_single_breakend_without_sv_end_gets_no_feature_truncation() {
        // A native single-breakend without sv_end gets no feature_truncation, even
        // with the breakpoint inside the transcript.
        let tx = make_test_transcript();
        let v = make_native_single_breakend(25_001_000); // Intron 1
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert!(
            !tc.consequences.contains(&Consequence::FeatureTruncation),
            "Native single-breakend without sv_end should not have feature_truncation"
        );
        assert_eq!(tc.consequences.to_vec(), vec![Consequence::IntronVariant]);
    }

    /// Build a miRNA transcript matching the one in mod.rs tests.
    /// Single exon: genomic 1000-1100, cDNA 1-101.
    /// miRNA attribute "50-70" = cDNA positions 50-70 → genomic 1049-1069 (forward strand).
    fn make_mirna_transcript() -> vep_core::transcript::Transcript {
        use std::sync::Arc;
        use vep_core::transcript::{
            Attribute, Exon, ExonCoordMapper, MapperPair, TranscriptMapper, TranscriptVEFC,
        };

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

        let mut transcript = vep_core::transcript::Transcript::default();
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

    /// Build a derived single-breakend variant (from a paired BND).
    /// Has is_single_breakend=true and mate_id set (unlike native single-breakend).
    fn make_derived_single_breakend(pos: u64) -> InputVariant {
        let mut v = make_bnd(pos);
        v.is_single_breakend = true;
        // mate_id stays set from make_bnd, which marks it as "derived" from a paired BND.
        v
    }

    #[test]
    fn test_derived_single_breakend_mirna_no_feature_truncation() {
        // Derived single-breakend at a miRNA exon within the mature miRNA region.
        // Ensembl VEP emits only mature_miRNA_variant (no feature_truncation).
        let tx = make_mirna_transcript(); // exon 1000-1100, miRNA 1049-1069
        let v = make_derived_single_breakend(1060); // Inside mature miRNA region
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert!(
            tc.consequences.contains(&Consequence::MatureMirnaVariant),
            "Derived SB in miRNA exon should have mature_miRNA_variant, got: {:?}",
            tc.consequences
        );
        assert!(
            !tc.consequences.contains(&Consequence::FeatureTruncation),
            "Derived SB in miRNA exon should not have feature_truncation, got: {:?}",
            tc.consequences
        );
    }

    #[test]
    fn test_derived_single_breakend_non_mirna_keeps_feature_truncation() {
        // Derived single-breakend at a non-miRNA non-coding exon.
        // Feature_truncation should still be present.
        let mut tx = make_mirna_transcript();
        tx.biotype = "lncRNA".into(); // Not miRNA → is_mature_mirna_sv returns false
        let v = make_derived_single_breakend(1060); // Inside exon
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert!(
            tc.consequences.contains(&Consequence::FeatureTruncation),
            "Derived SB in non-miRNA exon should keep feature_truncation, got: {:?}",
            tc.consequences
        );
        assert!(
            tc.consequences
                .contains(&Consequence::NonCodingTranscriptExonVariant),
            "Should have non_coding_transcript_exon_variant, got: {:?}",
            tc.consequences
        );
    }

    /// Build an NMD variant of the standard test transcript.
    /// NMD transcripts have CDS (has_cds()=true) but biotype="nonsense_mediated_decay".
    fn make_nmd_transcript() -> Transcript {
        let mut tx = crate::test_helpers::make_test_transcript();
        tx.biotype = "nonsense_mediated_decay".into();
        tx
    }

    #[test]
    fn test_nmd_intron_gets_nmd_transcript_variant_not_non_coding() {
        // BND breakpoint in intron of NMD transcript.
        // Ensembl VEP: feature_truncation,intron_variant,NMD_transcript_variant
        let tx = make_nmd_transcript();
        // Intron 1: 25_000_300 - 25_001_999
        let v = make_derived_single_breakend(25_001_000);
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert!(
            tc.consequences.contains(&Consequence::NmdTranscriptVariant),
            "NMD intron should have NMD_transcript_variant, got: {:?}",
            tc.consequences
        );
        assert!(
            !tc.consequences
                .contains(&Consequence::NonCodingTranscriptVariant),
            "NMD intron should not have non_coding_transcript_variant, got: {:?}",
            tc.consequences
        );
        assert!(
            tc.consequences.contains(&Consequence::IntronVariant),
            "Should still have intron_variant, got: {:?}",
            tc.consequences
        );
    }

    #[test]
    fn test_nmd_coding_exon_gets_nmd_transcript_variant() {
        // BND breakpoint in coding exon of NMD transcript.
        // Ensembl VEP: feature_truncation,coding_sequence_variant,NMD_transcript_variant
        let tx = make_nmd_transcript();
        // Exon 1 coding region: 25_000_050 - 25_000_299
        let v = make_derived_single_breakend(25_000_100);
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert!(
            tc.consequences.contains(&Consequence::NmdTranscriptVariant),
            "NMD coding exon should have NMD_transcript_variant, got: {:?}",
            tc.consequences
        );
        assert!(
            tc.consequences
                .contains(&Consequence::CodingSequenceVariant),
            "NMD coding exon should have coding_sequence_variant, got: {:?}",
            tc.consequences
        );
        assert!(
            !tc.consequences
                .contains(&Consequence::NonCodingTranscriptVariant),
            "NMD should not have non_coding_transcript_variant, got: {:?}",
            tc.consequences
        );
    }

    #[test]
    fn test_nmd_utr_gets_nmd_transcript_variant() {
        // BND breakpoint in 5' UTR of NMD transcript.
        // NMD transcripts have UTR because they have CDS.
        let tx = make_nmd_transcript();
        // 5' UTR: 25_000_000 - 25_000_049 (before coding_region_start)
        let v = make_derived_single_breakend(25_000_020);
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert!(
            tc.consequences.contains(&Consequence::NmdTranscriptVariant),
            "NMD UTR should have NMD_transcript_variant, got: {:?}",
            tc.consequences
        );
        assert!(
            tc.consequences.contains(&Consequence::FivePrimeUtrVariant),
            "Should have 5_prime_UTR_variant, got: {:?}",
            tc.consequences
        );
    }

    #[test]
    fn test_paired_bnd_nmd_intron_gets_nmd_context() {
        // Paired BND with mate inside transcript, breakpoint in intron of NMD transcript.
        let tx = make_nmd_transcript();
        let mut v = make_bnd(25_001_000); // bp in intron
        v.mate_chr = Some("21".into());
        v.mate_pos = Some(25_002_100); // mate in exon 2
        v.is_single_breakend = false;
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert!(
            tc.consequences.contains(&Consequence::NmdTranscriptVariant),
            "Paired BND in NMD intron should have NMD_transcript_variant, got: {:?}",
            tc.consequences
        );
        assert!(
            tc.consequences.contains(&Consequence::IntronVariant),
            "Should have intron_variant, got: {:?}",
            tc.consequences
        );
    }

    #[test]
    fn test_bnd_upstream_nmd_no_nmd_context() {
        // BND breakpoint upstream of an NMD transcript should not get NMD_transcript_variant.
        // Ensembl VEP only adds NMD context for body/splice overlaps, not distance-only
        // annotations.
        let tx = make_nmd_transcript();
        // Position within upstream distance of transcript start (25_000_000 - 5000 = 24_995_000)
        let v = make_derived_single_breakend(24_996_000);
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert!(
            tc.consequences.contains(&Consequence::UpstreamGeneVariant),
            "Should have upstream_gene_variant, got: {:?}",
            tc.consequences
        );
        assert!(
            !tc.consequences.contains(&Consequence::NmdTranscriptVariant),
            "Upstream BND should not have NMD_transcript_variant, got: {:?}",
            tc.consequences
        );
    }

    #[test]
    fn test_bnd_downstream_nmd_no_nmd_context() {
        // BND breakpoint downstream of an NMD transcript should not get NMD_transcript_variant.
        let tx = make_nmd_transcript();
        // Position well downstream of transcript end (25_006_000 + 5000 = 25_011_000 boundary)
        let v = make_derived_single_breakend(25_008_000);
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert!(
            tc.consequences
                .contains(&Consequence::DownstreamGeneVariant),
            "Should have downstream_gene_variant, got: {:?}",
            tc.consequences
        );
        assert!(
            !tc.consequences.contains(&Consequence::NmdTranscriptVariant),
            "Downstream BND should not have NMD_transcript_variant, got: {:?}",
            tc.consequences
        );
    }

    /// The bracket allele of a breakend whose local position lies downstream of an
    /// NMD transcript while its mate lies inside it: `feature_truncation` for the mate
    /// (`within_feature($bvfoa->breakend)`, `Utils/VariationEffect.pm:358`) and
    /// `downstream_gene_variant` for the position, and no `NMD_transcript_variant`,
    /// because `within_nmd_transcript` (`:477-482`) reads the local variation
    /// feature, which is outside the body. The same rule with the position upstream
    /// is in `tests/golden/116/GRCh38`: for `synth_bnd_rf_0076_A`
    /// (`21 31659665 A ]21:31659730]A`), whose position lies 22 bases before the
    /// `nonsense_mediated_decay` transcript ENST00000989287 while its mate lies
    /// inside, Ensembl VEP 116.3 writes `feature_truncation,upstream_gene_variant`.
    #[test]
    fn mate_inside_an_nmd_transcript_earns_truncation_without_the_nmd_term() {
        let tx = make_nmd_transcript(); // 25_000_000 - 25_006_000, forward strand
        let mut v = make_bnd(25_007_000);
        v.alt_alleles = vec![b"[21:25001000[TTGG".to_vec()];
        v.mate_chr = Some("21".into());
        v.mate_pos = Some(25_001_000);
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert_eq!(
            tc.consequences.to_vec(),
            vec![
                Consequence::FeatureTruncation,
                Consequence::DownstreamGeneVariant
            ]
        );
        assert_eq!(tc.distance, Some(1000));
    }

    /// The same bracket allele with its local position inside the NMD transcript keeps
    /// the term: `within_transcript` holds on the local feature.
    #[test]
    fn local_breakend_inside_an_nmd_transcript_keeps_the_nmd_term() {
        let tx = make_nmd_transcript();
        let mut v = make_bnd(25_001_000);
        v.mate_chr = Some("21".into());
        v.mate_pos = Some(25_001_500);
        let tc = calculate(&v, &tx, 5000, 5000).unwrap();
        assert!(tc.consequences.contains(&Consequence::FeatureTruncation));
        assert!(tc.consequences.contains(&Consequence::IntronVariant));
        assert!(tc.consequences.contains(&Consequence::NmdTranscriptVariant));
    }

    /// A breakend on the first or last two bases of an intron keeps its transcript
    /// row. Ensembl VEP 116.3 writes `intergenic_variant` for a single breakend and
    /// for a mate-less `<BND>` located at `21:44117964` or `21:44117965`, the first two
    /// bases of a 799-base intron of a forward-strand coding transcript, and
    /// `intron_variant` from its third base on.
    #[test]
    fn a_breakend_on_the_splice_bases_of_an_intron_takes_the_default_term() {
        // Intron 1 of the test transcript is 25_000_300-25_001_999.
        let tx = make_test_transcript();
        for pos in [25_000_300, 25_000_301, 25_001_998, 25_001_999] {
            let tc = calculate(&make_native_single_breakend(pos), &tx, 5000, 5000)
                .expect("the breakend lies inside the transcript");
            assert_eq!(
                tc.consequences.to_vec(),
                vec![Consequence::IntergenicVariant],
                "{pos}"
            );
        }
        let tc = calculate(&make_native_single_breakend(25_000_302), &tx, 5000, 5000).unwrap();
        assert_eq!(tc.consequences.to_vec(), vec![Consequence::IntronVariant]);
        // A nonsense-mediated-decay transcript's own term stands in the default's place
        // (`within_nmd_transcript`, `Utils/VariationEffect.pm:477-482`).
        let mut nmd = make_test_transcript();
        nmd.biotype = "nonsense_mediated_decay".into();
        let tc = calculate(&make_native_single_breakend(25_000_300), &nmd, 5000, 5000).unwrap();
        assert_eq!(
            tc.consequences.to_vec(),
            vec![Consequence::NmdTranscriptVariant]
        );
    }
}
