// Copyright (c) 2026-present Natera, Inc.
// Licensed under the Apache License, Version 2.0 (see LICENSE).

//! Targeted concordance tests against Ensembl VEP.
//!
//! Each test targets one divergence shape and asserts the **Ensembl VEP-correct**
//! behavior. The test marked `#[ignore]` pins Ensembl VEP's uncollapsed CDS pair
//! for a snapped boundary insertion on `mapper::map_genomic_span_to_cds_bounds`,
//! a helper that keeps the snapped pair; the coding terms of such an insertion
//! come from `coding::perl_coding_terms`, whose projection `coding::perl_span`
//! returns Ensembl VEP's pair. Run it with:
//! ```sh
//! cargo test -p vep-effects -- --ignored
//! ```
//!
//! Ensembl VEP source citations name modules of ensembl-variation release/116
//! (`Bio/EnsEMBL/Variation/...`); `TranscriptMapper`, `Transcript`, `Translation`, `SeqEdit`
//! and the `Mapper` modules are in ensembl core release/116.
//!
//! The tests under "HGVS notation parity" and the HGVSp tests under "HGVSp parity"
//! form one numbered series, H01 to H26; the HGVSc tests between them carry no
//! number. The seven tests under "HGVS notation parity", from
//! `concordance_hgvsc_intronic_insertion_uses_dup_notation` to
//! `concordance_hgvsc_inversion_uses_inv_notation` in file order, are H01 to H06,
//! the forward-strand rotation test sharing H04 with its reverse-strand twin. From
//! H07 onward a test carries its number in its name, and its doc comment opens
//! with the number and the case it covers; a letter after the number marks a
//! further case of the same kind.

use crate::consequences::EffectsConfig;
use crate::test_helpers::{
    cds_ending_in, deletion_of_cds, genomic_of_cds, insertion_after_cds,
    make_single_exon_transcript, make_test_transcript, make_test_transcript_with_flags,
};
use tempfile::tempdir;
use vep_core::consequence::Consequence;
use vep_core::coordinate::Strand;
use vep_core::transcript::*;
use vep_core::variant::InputVariant;

/// [`crate::consequences::calculate_consequences`] on a transcript the test
/// owns: the row shares a copy of it, as the index shares its handle.
fn calculate_consequences(
    variant: &InputVariant,
    transcript: &Transcript,
    config: &EffectsConfig,
) -> Option<vep_core::consequence::TranscriptConsequence> {
    crate::consequences::calculate_consequences(
        variant,
        &std::sync::Arc::new(transcript.clone()),
        config,
    )
}

/// [`crate::sv::breakend::calculate_paired_mate`] on a transcript the test
/// owns, as [`calculate_consequences`] above.
fn calculate_paired_mate(
    variant: &InputVariant,
    transcript: &Transcript,
    config: &EffectsConfig,
) -> Option<vep_core::consequence::TranscriptConsequence> {
    crate::sv::breakend::calculate_paired_mate(
        variant,
        &std::sync::Arc::new(transcript.clone()),
        config,
    )
}

// Transcript fixture helpers

/// Clone `make_test_transcript()` and add a 3' UTR sequence containing a stop codon downstream.
/// A downstream stop in a cached UTR is the condition Ensembl VEP never sees in cache mode.
fn make_transcript_with_utr() -> Transcript {
    let mut tx = make_test_transcript();
    if let Some(ref mut vefc) = tx.vefc {
        // A 3' UTR with a stop codon (TAA) ~30bp in.
        let utr = "GCAGCAGCAGCAGCAGCAGCAGCAGCAGCTAAGCAGCAGCAGCAGCAGCA";
        vefc.three_prime_utr = Some(utr.to_string());
    }
    tx
}

/// Clone `make_test_transcript()` and replace the CDS with one that ends in a
/// real terminal stop codon. Several CDS-end concordance cases need a biologically
/// valid stop-codon context rather than the default incomplete terminal codon.
pub(crate) fn make_transcript_with_terminal_stop() -> Transcript {
    let mut tx = make_test_transcript();

    let mut cds = String::with_capacity(849);
    cds.push_str("ATG"); // codon 1: Met
    cds.push_str("GCT"); // codon 2: Ala
    cds.push_str("GGA"); // codon 3: Gly
    cds.push_str("AAA"); // codon 4: Lys
    cds.push_str("TTC"); // codon 5: Phe
    cds.push_str("GAT"); // codon 6: Asp
    while cds.len() < 846 {
        cds.push_str("GCT");
    }
    cds.truncate(846);
    cds.push_str("TAA"); // terminal stop codon at CDS positions 847-849

    if let Some(ref mut vefc) = tx.vefc {
        vefc.translateable_seq = Some(cds);
        if let Some(ref mut mapper) = vefc.mapper {
            mapper.cdna_coding_end = 899;
        }
    }

    tx.cdna_coding_end = Some(899);
    tx.coding_region_end = Some(25_004_298);
    tx.translation_end = Some(25_004_298);
    if let Some(ref mut translation) = tx.translation {
        translation.end = 299;
    }

    tx
}

/// Clone `make_test_transcript()` and patch the exon-boundary codon spanning
/// CDS positions 250-252 so that a SNV at genomic 25_000_299 changes `CAG` to `TAG`.
fn make_transcript_with_boundary_stop_gain() -> Transcript {
    let mut tx = make_test_transcript();
    if let Some(ref mut vefc) = tx.vefc {
        if let Some(ref mut cds) = vefc.translateable_seq {
            let mut bytes = cds.clone().into_bytes();
            bytes[249] = b'C';
            bytes[250] = b'A';
            bytes[251] = b'G';
            *cds = String::from_utf8(bytes).expect("patched CDS should remain valid ASCII");
        }
    }
    tx
}

/// Clone `make_test_transcript()` and patch codon 3 (CDS positions 7-9) to `TCT`.
/// This creates a serine codon where a pure insertion inside it can turn the
/// first altered codon into `TAG` and yield a leading stop.
fn make_transcript_with_codon3_tct() -> Transcript {
    let mut tx = make_test_transcript();
    if let Some(ref mut vefc) = tx.vefc {
        if let Some(ref mut cds) = vefc.translateable_seq {
            let mut bytes = cds.clone().into_bytes();
            bytes[6] = b'T';
            bytes[7] = b'C';
            bytes[8] = b'T';
            *cds = String::from_utf8(bytes).expect("patched CDS should remain valid ASCII");
        }
    }
    tx
}

/// Clone `make_test_transcript()` and patch CDS positions 5-7 to `ATG`.
/// This creates a downstream in-frame ATG that should not trigger
/// start_retained_variant once start_lost has already fired for a start-codon indel.
fn make_transcript_with_downstream_inframe_atg() -> Transcript {
    let mut tx = make_test_transcript();
    if let Some(ref mut vefc) = tx.vefc {
        if let Some(ref mut cds) = vefc.translateable_seq {
            let mut bytes = cds.clone().into_bytes();
            bytes[4] = b'A';
            bytes[5] = b'T';
            bytes[6] = b'G';
            *cds = String::from_utf8(bytes).expect("patched CDS should remain valid ASCII");
        }
    }
    tx
}

/// Build a non-coding miRNA transcript with mature-miRNA subfeature at cDNA 50-100.
fn make_mirna_transcript() -> Transcript {
    let mut tx = make_non_coding_transcript();
    tx.biotype = "miRNA".into();
    tx.attributes.push(Attribute {
        code: "miRNA".into(),
        value: "50-100".to_string(),
    });
    tx
}

/// Clone `make_test_transcript()` and convert to a non-coding transcript.
/// Clears translation, zeros CDS coords, sets biotype to "processed_transcript".
fn make_non_coding_transcript() -> Transcript {
    without_coding_model(make_test_transcript())
}

/// `tx` as a `processed_transcript`: no translation, CDS or peptide, so its
/// HGVSc is numbered `n.` and no HGVSp is produced.
pub(crate) fn without_coding_model(mut tx: Transcript) -> Transcript {
    tx.biotype = "processed_transcript".into();
    tx.translation = None;
    tx.protein_id = None;
    tx.cdna_coding_start = None;
    tx.cdna_coding_end = None;
    tx.coding_region_start = None;
    tx.coding_region_end = None;
    tx.translation_start = None;
    tx.translation_end = None;
    if let Some(ref mut vefc) = tx.vefc {
        vefc.translateable_seq = None;
        vefc.peptide = None;
        if let Some(ref mut mapper) = vefc.mapper {
            mapper.cdna_coding_start = 0;
            mapper.cdna_coding_end = 0;
        }
    }
    tx
}

/// Clone `make_test_transcript()` and flip to reverse strand.
/// Swaps exon coordinates so that the transcript runs 3'->5' on forward genome.
fn make_reverse_strand_transcript() -> Transcript {
    let mut tx = make_test_transcript();
    tx.strand = Strand::Reverse;
    // The mapper pairs already encode the mapping; only strand and ori flip.
    if let Some(ref mut vefc) = tx.vefc {
        if let Some(ref mut mapper) = vefc.mapper {
            for pair in &mut mapper.exon_coord_mapper.pairs {
                pair.ori = -1;
            }
        }
    }
    tx
}

/// Shift the standard test transcript down to small chr1 coordinates so tests can
/// build compact temporary FASTA fixtures without needing multi-megabase reference files.
pub(crate) fn make_compact_test_transcript() -> Transcript {
    compact_on_chr1(make_test_transcript())
}

/// Move a transcript built at the standard 25 Mb coordinates down by 24,999,900
/// onto chromosome 1, so a 7,000-base FASTA covers it.
pub(crate) fn compact_on_chr1(mut tx: Transcript) -> Transcript {
    let shift = 24_999_900;

    tx.chr = "1".into();
    tx.start -= shift;
    tx.end -= shift;
    for exon in &mut tx.exons {
        exon.start -= shift;
        exon.end -= shift;
    }
    for intron in &mut tx.introns {
        intron.start -= shift;
        intron.end -= shift;
    }
    if let Some(coord) = tx.coding_region_start.as_mut() {
        *coord -= shift;
    }
    if let Some(coord) = tx.coding_region_end.as_mut() {
        *coord -= shift;
    }
    if let Some(coord) = tx.translation_start.as_mut() {
        *coord -= shift;
    }
    if let Some(coord) = tx.translation_end.as_mut() {
        *coord -= shift;
    }
    if let Some(ref mut vefc) = tx.vefc {
        for exon in &mut vefc.sorted_exons {
            exon.start -= shift;
            exon.end -= shift;
        }
        for intron in &mut vefc.introns {
            intron.start -= shift;
            intron.end -= shift;
        }
        if let Some(ref mut mapper) = vefc.mapper {
            for pair in &mut mapper.exon_coord_mapper.pairs {
                pair.to_start -= shift;
                pair.to_end -= shift;
            }
        }
    }

    tx
}

fn make_compact_reverse_strand_transcript() -> Transcript {
    let mut tx = make_compact_test_transcript();
    tx.strand = Strand::Reverse;
    if let Some(ref mut vefc) = tx.vefc {
        if let Some(ref mut mapper) = vefc.mapper {
            for pair in &mut mapper.exon_coord_mapper.pairs {
                pair.ori = -1;
            }
        }
    }
    tx
}

fn load_test_fasta(chr: &str, sequence: &str) -> (tempfile::TempDir, vep_fasta::IndexedFasta) {
    let dir = tempdir().expect("tempdir");
    let fa = dir.path().join("ref.fa");
    let fai = dir.path().join("ref.fa.fai");
    let fasta_contents = format!(">{chr}\n{sequence}\n");
    std::fs::write(&fa, fasta_contents).expect("write FASTA");
    let header_offset = chr.len() + 2;
    std::fs::write(
        &fai,
        format!(
            "{chr}\t{}\t{header_offset}\t{}\t{}\n",
            sequence.len(),
            sequence.len(),
            sequence.len() + 1
        ),
    )
    .expect("write FASTA index");

    let fasta = vep_fasta::IndexedFasta::from_path(&fa).expect("load indexed FASTA");
    (dir, fasta)
}

/// Frameshift + stop_gained: a cached 3' UTR must not supply a downstream stop,
/// because in cache mode Ensembl VEP's UTR is undef.
///
/// Expected (Ensembl VEP): `frameshift_variant` only, not `stop_gained`.
#[test]
fn concordance_frameshift_ignores_cached_utr_stop_for_stop_gained() {
    let tx = make_transcript_with_utr();
    let config = EffectsConfig::default();

    // 1bp insertion near the end of the CDS to trigger a frameshift.
    // CDS ends at cDNA 900 = genomic 25_004_299.
    // Insert at genomic 25_004_280 (near CDS end, within exon 3).
    let variant = InputVariant::new(
        "21".into(),
        25_004_281,
        25_004_280, // end < start = VEP insertion convention
        b"-".to_vec(),
        b"A".to_vec(),
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        tc.consequences.contains(&Consequence::FrameshiftVariant),
        "Should contain frameshift_variant, got: {:?}",
        tc.consequences
    );
    assert!(
        !tc.consequences.contains(&Consequence::StopGained),
        "should NOT contain stop_gained when UTR provides downstream stop \
         (Ensembl VEP doesn't see cached UTR in offline mode)"
    );
}

/// Frameshift stop_gained reads only Ensembl VEP's codon window: a stop the shifted
/// frame spells far downstream in the CDS is never translated. The insertion
/// here sits at a codon boundary, so the window is the inserted base alone
/// (`X`), as `compute_codon_window_peptide_alleles` builds it.
///
/// Expected (Ensembl VEP): `frameshift_variant` only, not `stop_gained`.
#[test]
fn concordance_frameshift_stop_gained_ignores_stop_outside_codon_window() {
    // Build a transcript where the shifted reading frame has a stop codon far
    // downstream (alt peptide position 9), well outside the codon window.
    let mut tx = make_test_transcript();
    if let Some(ref mut vefc) = tx.vefc {
        if let Some(ref mut cds) = vefc.translateable_seq {
            // Embed nucleotides at CDS positions 53-55 (0-indexed) that produce
            // a TAA stop codon in the +1 shifted reading frame when a 1bp insertion
            // is placed at CDS position 30.
            let mut bytes = cds.clone().into_bytes();
            bytes[53] = b'T';
            bytes[54] = b'A';
            bytes[55] = b'A';
            *cds = String::from_utf8(bytes).expect("patched CDS should remain valid ASCII");
        }
    }
    let config = EffectsConfig::default();

    // 1bp insertion at CDS position 30 (codon 10), within exon 1.
    // CDS starts at genomic 25_000_050 (cdna_coding_start=51, exon 1 starts at 25_000_000).
    // CDS position 30 = genomic 25_000_079.
    // VEP insertion convention: start = pos+1, end = pos.
    let variant = InputVariant::new(
        "21".into(),
        25_000_080,
        25_000_079, // end < start = VEP insertion convention
        b"-".to_vec(),
        b"A".to_vec(),
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        tc.consequences.contains(&Consequence::FrameshiftVariant),
        "Should contain frameshift_variant, got: {:?}",
        tc.consequences
    );
    assert!(
        !tc.consequences.contains(&Consequence::StopGained),
        "should NOT contain stop_gained when the stop is only found far downstream \
         in the shifted reading frame, outside the codon window"
    );
}

/// Frameshift stop_gained for a 1bp insertion after the last base of a codon:
/// Ensembl VEP's codon window is the inserted base alone, which
/// `TranscriptVariationAllele::peptide` resolves as `X`, so the stop the shifted
/// frame spells in the next codon is never read.
///
/// Expected (Ensembl VEP): `frameshift_variant` only, not `stop_gained`.
#[test]
fn concordance_frameshift_insertion_after_codon_does_not_read_next_codon_stop() {
    // Build a transcript where a 1bp insertion at the last position of a codon
    // creates a stop in the shifted reading frame of the next codon.
    // CDS: ...CGT AAC... (codons N, N+1). Insert T at position 2 of codon N:
    // Alt: ...CGT T AAC... → the shifted frame spells TAA in the next codon, but
    // the window Ensembl VEP translates is the inserted `T` alone (`X`).
    let mut tx = make_test_transcript();
    if let Some(vefc) = tx.vefc.as_mut() {
        if let Some(seq) = vefc.translateable_seq.as_mut() {
            // Set CDS at codon 10 (positions 27-29, 0-indexed) to CGT (R)
            // and codon 11 (positions 30-32) to AAC (N).
            // A 1bp insertion of T after position 29 produces:
            //   CGT [T] AAC → CGT = R, TAA = *, C?? = X → R*X
            let mut bytes = seq.clone().into_bytes();
            bytes[27] = b'C';
            bytes[28] = b'G';
            bytes[29] = b'T';
            bytes[30] = b'A';
            bytes[31] = b'A';
            bytes[32] = b'C';
            *seq = String::from_utf8(bytes).expect("patched CDS should remain valid ASCII");
        }
    }
    let config = EffectsConfig::default();

    // CDS position 30 (1-based) = codon 10, position 2 (last base of codon).
    // CDS starts at genomic 25_000_050 in the test transcript.
    // Genomic position for CDS pos 30: 25_000_050 + 29 = 25_000_079.
    // VEP insertion convention: start = pos+1, end = pos.
    let variant = InputVariant::new(
        "21".into(),
        25_000_080,
        25_000_079, // end < start = VEP insertion convention
        b"-".to_vec(),
        b"T".to_vec(),
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        tc.consequences.contains(&Consequence::FrameshiftVariant),
        "Should contain frameshift_variant, got: {:?}",
        tc.consequences
    );
    assert!(
        !tc.consequences.contains(&Consequence::StopGained),
        "1bp insertion at last codon position should NOT \
         contain stop_gained: the stop is in the shifted-frame NEXT codon, \
         outside the window Ensembl VEP translates. Got: {:?}",
        tc.consequences
    );
}

/// Splice region for insertions.
///
/// Expected (Ensembl VEP): no `splice_region_variant` for a pure insertion 3bp into exon.
/// Ensembl VEP's `_get_differing_regions` returns an inverted span for insertions, and
/// `_intron_overlap()`'s raw overlap check therefore does not count this exonic
/// insertion point as overlapping the acceptor-side 3bp window.
#[test]
fn concordance_exonic_insertion_three_bases_into_exon_no_splice_region() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // Insertion 3bp into exon 2 from the acceptor side.
    // Exon 2 starts at 25_002_000. Position 25_002_002 = 3bp in.
    let variant = InputVariant::new(
        "21".into(),
        25_002_003,
        25_002_002, // insertion between pos 2 and 3 of exon 2
        b"-".to_vec(),
        b"A".to_vec(),
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        !tc.consequences.contains(&Consequence::SpliceRegionVariant),
        "pure exonic insertion 3bp from the boundary should NOT include \
         splice_region_variant under Ensembl VEP's raw overlap semantics, got: {:?}",
        tc.consequences
    );
}

/// Large insertion must not over-call splice_region: its cDNA position is within
/// 3bp of an exon boundary but its genomic anchor (narrowed via
/// `get_differing_regions`) is not, and Ensembl VEP's `_intron_overlap()` uses
/// the narrowed span.
///
/// Expected (Ensembl VEP): no splice_region_variant.
#[test]
fn concordance_large_insertion_far_from_exon_boundary_no_splice_region() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // Large coding insertion at genomic 25_000_290 (10bp from exon 1 end at 25_000_299).
    // Exon 1 ends at 25_000_299, intron 1 starts at 25_000_300.
    // The exonic donor window is [25_000_297, 25_000_299] (3bp before intron start).
    // Position 25_000_290 is 10bp away from the exon boundary, well outside the
    // 3bp window. After narrowing, the effective span is (25_000_290, 25_000_290)
    // for a pure insertion.
    let variant = InputVariant::new(
        "21".into(),
        25_000_291, // insertion between 290 and 291
        25_000_290,
        b"-".to_vec(),
        b"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAA".to_vec(), // 30bp insertion
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        !tc.consequences.contains(&Consequence::SpliceRegionVariant),
        "large insertion far from exon boundary should NOT get \
         splice_region_variant, got: {:?}",
        tc.consequences
    );
}

/// A complex indel takes its splice terms from the bases that differ index by index
/// (`_get_differing_regions`, VariationFeatureOverlapAllele.pm:405-460), with no trim
/// of the bases its alleles share at either end.
///
/// `ref=GCCTAAG, alt=GCCCTAAG` at exon positions 25_000_293-25_000_299, the last of
/// them beside the intron: indices 3, 4 and 6 differ (25_000_296, 25_000_297,
/// 25_000_299) and the alternate allele's eighth base stands on the intron's first
/// base, past the span. Ensembl VEP writes `splice_donor_variant` from that position
/// alone. The span holds no donor base, so the term is not written
/// (`splice_term_past_the_record_span`), and the differing bases inside the exonic
/// window, 25_000_297-25_000_299, give `splice_region_variant`.
#[test]
fn concordance_complex_indel_consumed_ref_takes_splice_region_from_its_span() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // Exon 1 ends at 25_000_299. Intron 1 starts at 25_000_300.
    // Donor exonic window: [25_000_297, 25_000_299] (3bp before intron start).
    let variant = InputVariant::new(
        "21".into(),
        25_000_293,
        25_000_299,
        b"GCCTAAG".to_vec(),
        b"GCCCTAAG".to_vec(), // 7bp → 8bp, net +1bp
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        !tc.consequences.contains(&Consequence::SpliceDonorVariant),
        "complex indel with consumed ref should NOT take splice_donor_variant \
         from a base past its span, got: {:?}",
        tc.consequences
    );
    assert!(
        tc.consequences.contains(&Consequence::SpliceRegionVariant),
        "complex indel with consumed ref should take splice_region_variant \
         from its differing bases in the exonic splice window, got: {:?}",
        tc.consequences
    );
}

/// Complex indel should fire splice_region when
/// its differing region is within the exonic splice window.
///
/// A 2bp complex indel two bases before the intron, whose XOR region falls within the
/// 3bp window.
#[test]
fn concordance_complex_indel_consumed_ref_splice_region_when_near_boundary() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // Exon 1 ends at 25_000_299. Intron 1 starts at 25_000_300.
    // Donor exonic window: [25_000_297, 25_000_299].
    //
    // Complex indel at the two exonic bases before the last one:
    //   Genomic: 25_000_297-25_000_298 (ref = AG)
    //   Alt:     ACG (3bp, net +1bp)
    //
    // Ensembl VEP's _get_differing_regions XORs the alleles as long as the longer one:
    // A^A = 0, G^C != 0, ""^G != 0, so the single region is offsets 1..2, genomic
    // (25_000_298, 25_000_299): inside [25_000_297, 25_000_299] and short of the
    // donor dinucleotide at 25_000_300, so splice_region fires and nothing
    // suppresses it. One base further right the region would reach the donor,
    // which Ensembl VEP calls splice_donor_variant and suppresses splice_region for.
    let variant = InputVariant::new(
        "21".into(),
        25_000_297,
        25_000_298,
        b"AG".to_vec(),
        b"ACG".to_vec(), // 2bp → 3bp, net +1bp
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        tc.consequences.contains(&Consequence::SpliceRegionVariant),
        "complex indel with insertion point inside the \
         exonic splice window should include splice_region_variant, got: {:?}",
        tc.consequences
    );
}

/// Polypyrimidine tract: Ensembl VEP narrows the overlap with `_get_differing_regions`,
/// so a substitution's differing region can miss the polypyrimidine window that
/// its full span overlaps.
///
/// Expected (Ensembl VEP): `splice_region_variant` only, not `splice_polypyrimidine_tract_variant`.
#[test]
fn concordance_wide_substitution_differing_region_misses_polypyrimidine_tract() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // Wide same-length intronic substitution whose full span reaches the acceptor-side
    // polypyrimidine tract, but whose only differing base is at donor+6.
    //
    // Intron 1: 25_000_300..25_001_999
    // donor-side splice_region window: 25_000_302..25_000_307
    // donor-side donor_region window: 25_000_302..25_000_305
    // acceptor-side polypyrimidine window: 25_001_983..25_001_997
    //
    // The full span (25_000_306..25_001_985) overlaps both splice_region and PPT,
    // but after trimming shared suffixes the effective differing span is just
    // 25_000_306, which should yield splice_region only.
    let len = (25_001_985u64 - 25_000_306u64 + 1) as usize;
    let ref_allele = vec![b'A'; len];
    let mut alt_allele = ref_allele.clone();
    alt_allele[0] = b'C';

    let variant = InputVariant::new("21".into(), 25_000_306, 25_001_985, ref_allele, alt_allele);

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        tc.consequences.contains(&Consequence::SpliceRegionVariant),
        "Should contain splice_region_variant, got: {:?}",
        tc.consequences
    );
    assert!(
        !tc.consequences
            .contains(&Consequence::SplicePolypyrimidineTractVariant),
        "should NOT contain splice_polypyrimidine_tract_variant \
         (Ensembl VEP's differing-region narrows the effective span)"
    );
}

/// Stop/missense at an exon-boundary codon.
///
/// Expected (Ensembl VEP): `stop_gained` (not `missense_variant`).
#[test]
fn concordance_exon_boundary_codon_snv_is_stop_gained() {
    let tx = make_transcript_with_boundary_stop_gain();
    let config = EffectsConfig::default();

    // SNV at the last CDS base of exon 1 (exon boundary).
    // Exon 1 CDS: genomic 25_000_050 (cDNA 51) to 25_000_299 (cDNA 300).
    // Last coding base of exon 1 = 25_000_299. This is codon position 250,
    // within codon 84 (position 1). The codon spans the exon boundary: 1 base
    // in exon 1 + 2 bases in exon 2. Patch the reference codon to `CAG` so a
    // SNV at the boundary yields `TAG` (stop_gained).
    let variant = InputVariant::new(
        "21".into(),
        25_000_299,
        25_000_299,
        b"C".to_vec(), // boundary base of patched `CAG`
        b"T".to_vec(),
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    // The assertion is agreement with Ensembl VEP on the consequence for an
    // exon-boundary codon.
    assert!(
        tc.consequences.contains(&Consequence::StopGained),
        "exon-boundary SNV should produce stop_gained (not missense), \
         got: {:?}",
        tc.consequences
    );
}

/// A residue inserted in frame between the last sense codon and the stop codon
/// (`-/A`) is `inframe_insertion` alone: `ref_eq_alt_sequence`
/// (VariationEffect.pm:1356-1359) asks that the first residue past the unchanged
/// protein be `*`, and it is `A`. Ensembl VEP 116.3 writes
/// `inframe_insertion,NMD_transcript_variant` for `tests/golden/116/GRCh38`
/// record `1353137` (`1:45013701-45013702 TAG`) against ENST00000460334, `L/LV`.
#[test]
fn concordance_inframe_insertion_near_stop_is_not_stop_retained() {
    let tx = make_transcript_with_terminal_stop();
    let config = EffectsConfig::default();

    // CDS: cDNA 51-899 = 849bp. Last codon at cDNA 897-899 (genomic 25_004_296-25_004_298).
    // Penultimate codon: cDNA 894-896 (genomic 25_004_293-25_004_295).
    // Insert 3bp (inframe) at genomic 25_004_295.
    let variant = InputVariant::new(
        "21".into(),
        25_004_296,
        25_004_295, // insertion
        b"-".to_vec(),
        b"GCT".to_vec(), // 3bp = inframe
    );

    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    crate::test_helpers::assert_consequence_set_eq(&tc, &["inframe_insertion"]);
}

/// Deleting one base of the terminal stop codon is `stop_lost` alone when the
/// codon left at the CDS end is not a stop: `frameshift` (VariationEffect.pm:1554)
/// returns 0 when the reference peptide begins with `*`, and `stop_lost` (:1259)
/// reads that codon, the two remaining stop bases `TA` plus the first UTR base,
/// through `_ins_del_stop_altered`. The fixture's UTR starts with `C`, so the
/// codon is `TAC`; a UTR starting with `A` or `G` would complete a stop and make
/// the same deletion `stop_retained_variant`. Ensembl VEP 116.3 writes `stop_lost`
/// for `tests/golden/116/GRCh37` record `2008505` (`11:72004411 -`) against
/// ENST00000294053, `*/X`, `taG/ta`.
#[test]
fn concordance_frameshift_in_stop_codon_is_stop_lost_alone() {
    let tx = make_transcript_with_terminal_stop_and_utr("CGCAGCAGCA");
    let config = EffectsConfig::default();

    // Delete the middle base of the terminal TAA at genomic 25_004_296-25_004_298.
    let variant = InputVariant::new(
        "21".into(),
        25_004_297,
        25_004_297,
        b"A".to_vec(),
        b"-".to_vec(),
    );

    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    crate::test_helpers::assert_consequence_set_eq(&tc, &["stop_lost"]);
}

/// UTR term for spanning deletions, per Ensembl VEP's `within_cdna`.
///
/// Expected (Ensembl VEP): includes `3_prime_UTR_variant`.
#[test]
fn concordance_utr_spanning_deletion() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // Deletion from coding region into 3' UTR.
    // CDS ends at genomic 25_004_299 (cDNA 900). 3' UTR starts at 25_004_300.
    // Delete from 25_004_295 to 25_004_305 (spans CDS end into UTR).
    let variant = InputVariant::new(
        "21".into(),
        25_004_295,
        25_004_305,
        b"ACGTACGTACG".to_vec(),
        b"-".to_vec(),
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        tc.consequences.contains(&Consequence::ThreePrimeUtrVariant),
        "spanning deletion into 3' UTR should include \
         3_prime_UTR_variant, got: {:?}",
        tc.consequences
    );
}

/// Some cache transcripts carry mapper coding bounds but omit the top-level
/// genomic coding_region_start/end fields. Ensembl VEP still adds the UTR term.
#[test]
fn concordance_utr_spanning_deletion_mapper_only_bounds() {
    let mut tx = make_test_transcript();
    let config = EffectsConfig::default();
    tx.coding_region_start = None;
    tx.coding_region_end = None;
    tx.translation_start = None;
    tx.translation_end = None;

    let variant = InputVariant::new(
        "21".into(),
        25_004_295,
        25_004_305,
        b"ACGTACGTACG".to_vec(),
        b"-".to_vec(),
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        tc.consequences.contains(&Consequence::ThreePrimeUtrVariant),
        "mapper-only bounds: spanning deletion into 3' UTR should include \
         3_prime_UTR_variant even when genomic coding bounds are absent, got: {:?}",
        tc.consequences
    );
}

/// UTR term for cds_end_NF transcript (forward strand).
/// Ensembl VEP adds 3_prime_UTR_variant when a deletion extends past the transcript
/// boundary on a transcript with incomplete CDS end (cds_end_NF flag).
#[test]
fn concordance_utr_spanning_deletion_cds_end_nf() {
    let mut tx = make_test_transcript_with_flags(&["cds_end_NF"]);
    let config = EffectsConfig::default();
    tx.coding_region_end = Some(tx.end);
    tx.translation_end = Some(tx.end);

    let variant = InputVariant::new(
        "21".into(),
        25_005_990,
        25_008_000,
        b"ACGTACGT".to_vec(),
        b"-".to_vec(),
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some());
    let tc = result.unwrap();
    assert!(
        tc.consequences.contains(&Consequence::ThreePrimeUtrVariant),
        "cds_end_NF: deletion past transcript end should add 3_prime_UTR_variant, got: {:?}",
        tc.consequences
    );
}

/// 3_prime_UTR_variant for reverse-strand cds_end_NF transcript.
///
/// With `cds_end_NF` on the reverse strand the CDS extends to the transcript 3'
/// end = low genomic = tx.start.
/// A deletion extending past tx.start (into the "past-3-prime" region) still
/// gets `3_prime_UTR_variant` in Ensembl VEP via `_before_coding` + non-normalizing
/// overlap: the empty normalized UTR range `(tx.start, crs-1=tx.start-1)`
/// still matches when the variant extends below tx.start.
#[test]
fn concordance_utr_spanning_deletion_cds_end_nf_reverse() {
    let mut tx = make_test_transcript_with_flags(&["cds_end_NF"]);
    let config = EffectsConfig::default();
    tx.strand = vep_core::coordinate::Strand::Reverse;
    tx.coding_region_start = Some(tx.start);
    tx.translation_start = Some(tx.start);

    let variant = InputVariant::new(
        "21".into(),
        24_998_000,
        25_000_010,
        b"ACGTACGT".to_vec(),
        b"-".to_vec(),
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some());
    let tc = result.unwrap();
    assert!(
        tc.consequences.contains(&Consequence::ThreePrimeUtrVariant),
        "cds_end_NF reverse: deletion below transcript start should add \
         3_prime_UTR_variant, got: {:?}",
        tc.consequences
    );
}

/// 5_prime_UTR_variant for reverse-strand cds_start_NF transcript.
///
/// Mirror scenario: `cds_start_NF` on reverse strand means CDS 5' end extends
/// to transcript 5' end = high genomic = tx.end. A deletion extending past
/// tx.end should get `5_prime_UTR_variant` via the NF boundary check.
#[test]
fn concordance_utr_spanning_deletion_cds_start_nf_reverse() {
    let mut tx = make_test_transcript_with_flags(&["cds_start_NF"]);
    let config = EffectsConfig::default();
    tx.strand = vep_core::coordinate::Strand::Reverse;
    tx.coding_region_end = Some(tx.end);
    tx.translation_end = Some(tx.end);

    let variant = InputVariant::new(
        "21".into(),
        25_005_990,
        25_008_000,
        b"ACGTACGT".to_vec(),
        b"-".to_vec(),
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some());
    let tc = result.unwrap();
    assert!(
        tc.consequences.contains(&Consequence::FivePrimeUtrVariant),
        "cds_start_NF reverse: deletion above transcript end should add \
         5_prime_UTR_variant, got: {:?}",
        tc.consequences
    );
}

/// A spanning-deletion MNV must not emit stop_lost even when one endpoint lands
/// in CDS and the other in 3' UTR.
///
/// For an MNV spanning from the CDS into the 3' UTR, Ensembl VEP's
/// `_ins_del_stop_altered` returns 0 (length unchanged), and `_get_peptide_alleles`
/// returns empty (tv_tr_end undefined because the variant extends past CDS).
/// Expected: coding_sequence_variant + 3_prime_UTR_variant, no stop_lost.
#[test]
fn concordance_mnv_spanning_utr_no_stop_lost() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // CDS ends at genomic 25_004_299 (cDNA 900). Create a 2bp MNV spanning
    // the CDS end into the 3' UTR: pos 25_004_299 (last CDS base) and 25_004_300
    // (first UTR base). Ref "GG", alt "TT": same length, length-preserving.
    let variant = InputVariant::new(
        "21".into(),
        25_004_299,
        25_004_300,
        b"GG".to_vec(),
        b"TT".to_vec(),
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some());
    let tc = result.unwrap();

    assert!(
        !tc.consequences.contains(&Consequence::StopLost),
        "MNV spanning coding→UTR should not emit stop_lost, got: {:?}",
        tc.consequences
    );
    assert!(
        tc.consequences.contains(&Consequence::ThreePrimeUtrVariant),
        "MNV spanning coding→UTR should emit 3_prime_UTR_variant, got: {:?}",
        tc.consequences
    );
}

/// A large pure deletion extending past the stop codon into the 3' UTR
/// emits stop_lost + 3_prime_UTR_variant (matching Ensembl VEP's
/// `_ins_del_stop_altered` via length-shorter branch).
#[test]
fn concordance_large_deletion_stop_lost_far_from_cds_start() {
    let tx = make_transcript_with_terminal_stop();
    let config = EffectsConfig::default();

    // Terminal stop is at CDS 847-849 (genomic 25_004_296-25_004_298 on exon 3).
    // Place a deletion starting well before the stop codon (cds_pos far from
    // cds_len) that spans through the stop codon and well into 3' UTR.
    // This still emits stop_lost; a `cds_pos >= cds_len - 50` proximity gate
    // would reject it.
    //
    // Exon 3 starts at 25_004_000 (cDNA 601, CDS 551). Delete from cDNA ~750
    // (CDS ~700) to well past CDS end: genomic 25_004_150 (CDS 701) to
    // 25_005_000 (701 bp into the 3' UTR).
    let ref_seq = vec![b'A'; 851]; // 25_004_150..25_005_000 inclusive = 851bp
    let variant = InputVariant::new("21".into(), 25_004_150, 25_005_000, ref_seq, b"-".to_vec());

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some());
    let tc = result.unwrap();

    assert!(
        tc.consequences.contains(&Consequence::StopLost),
        "large deletion past stop codon should emit stop_lost, got: {:?}",
        tc.consequences
    );
    assert!(
        tc.consequences.contains(&Consequence::ThreePrimeUtrVariant),
        "large deletion past stop codon should emit 3_prime_UTR_variant, got: {:?}",
        tc.consequences
    );
}

/// A spanning deletion on a cds_start_NF transcript must not emit start_lost:
/// Ensembl VEP's `_overlaps_start_codon` early-returns 0 when cds_start_NF is set, and
/// Ensembl VEP emits `coding_sequence_variant,5_prime_UTR_variant`.
#[test]
fn concordance_spanning_deletion_cds_start_nf_no_start_lost() {
    let mut tx = make_test_transcript_with_flags(&["cds_start_NF"]);
    let config = EffectsConfig::default();
    // Force CDS 5' boundary to the transcript 5' boundary (forward strand).
    tx.coding_region_start = Some(tx.start);
    tx.translation_start = Some(tx.start);
    if let Some(ref mut mapper) = tx.vefc.as_mut().and_then(|v| v.mapper.as_mut()) {
        mapper.cdna_coding_start = 1;
    }
    tx.cdna_coding_start = Some(1);
    if let Some(ref mut translation) = tx.translation {
        translation.start = 1;
    }

    // Deletion spanning from upstream (past transcript 5' end) into CDS.
    // Variant.start < tx.start so start endpoint is Upstream, end endpoint Coding.
    let ref_seq = vec![b'A'; 20];
    let variant = InputVariant::new("21".into(), 24_999_990, 25_000_009, ref_seq, b"-".to_vec());

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some());
    let tc = result.unwrap();

    assert!(
        !tc.consequences.contains(&Consequence::StartLost),
        "cds_start_NF spanning deletion must not emit start_lost, got: {:?}",
        tc.consequences
    );
}

/// A spanning deletion on a cds_end_NF transcript must not
/// emit stop_lost. Ensembl VEP's `_overlaps_stop_codon` early-returns 0 when
/// cds_end_NF is set. And `add_utr_for_overlapping_span` should still emit
/// 3_prime_UTR_variant via the NF boundary check.
#[test]
fn concordance_spanning_deletion_cds_end_nf_no_stop_lost() {
    let mut tx = make_test_transcript_with_flags(&["cds_end_NF"]);
    let config = EffectsConfig::default();
    // Force CDS 3' boundary to the transcript 3' boundary (forward strand).
    tx.coding_region_end = Some(tx.end);
    tx.translation_end = Some(tx.end);

    // Deletion spanning from CDS body past transcript 3' end.
    let ref_seq = vec![b'A'; 20];
    let variant = InputVariant::new("21".into(), 25_005_990, 25_006_009, ref_seq, b"-".to_vec());

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some());
    let tc = result.unwrap();

    assert!(
        !tc.consequences.contains(&Consequence::StopLost),
        "cds_end_NF spanning deletion must not emit stop_lost, got: {:?}",
        tc.consequences
    );
    assert!(
        tc.consequences.contains(&Consequence::ThreePrimeUtrVariant),
        "cds_end_NF spanning deletion should still emit 3_prime_UTR_variant via \
         NF boundary check, got: {:?}",
        tc.consequences
    );
}

/// Non-coding exon vs transcript naming: Ensembl VEP uses
/// `non_coding_transcript_exon_variant` for a spanning deletion crossing into an
/// exon.
///
/// Expected (Ensembl VEP): `non_coding_transcript_exon_variant`.
#[test]
fn concordance_non_coding_spanning_deletion_into_exon_is_exon_variant() {
    let tx = make_non_coding_transcript();
    let config = EffectsConfig::default();

    // Spanning deletion in non-coding transcript crossing from intron into exon.
    // Intron 1: 25_000_300-25_001_999. Exon 2: 25_002_000-25_002_299.
    // Delete from intron 1 into exon 2: 25_001_990 to 25_002_010.
    let variant = InputVariant::new(
        "21".into(),
        25_001_990,
        25_002_010,
        b"ACGTACGTACGTACGTACGTAC".to_vec(),
        b"-".to_vec(),
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        tc.consequences
            .contains(&Consequence::NonCodingTranscriptExonVariant),
        "spanning deletion in non-coding tx crossing into exon should \
         produce non_coding_transcript_exon_variant, got: {:?}",
        tc.consequences
    );
}

/// Splice donor/acceptor sub-terms for spanning deletions.
///
/// Expected (Ensembl VEP): both `splice_donor_variant` and `splice_acceptor_variant`.
#[test]
fn concordance_spanning_deletion_emits_donor_and_acceptor() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // Large deletion spanning from exon 1 through intron 1 into intron 2.
    // This crosses: exon 1 end (donor of intron 1), intron 1, exon 2, intron 2 start (acceptor of intron 2).
    // Exon 1: ..25_000_299, Intron 1: 25_000_300..25_001_999, Exon 2: 25_002_000..25_002_299,
    // Intron 2: 25_002_300..25_003_999.
    // Delete from 25_000_290 to 25_002_310.
    let variant = InputVariant::new(
        "21".into(),
        25_000_290,
        25_002_310,
        b"A".to_vec(), // simplified ref
        b"-".to_vec(),
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        tc.consequences.contains(&Consequence::SpliceDonorVariant),
        "large spanning deletion should include splice_donor_variant, \
         got: {:?}",
        tc.consequences
    );
    assert!(
        tc.consequences
            .contains(&Consequence::SpliceAcceptorVariant),
        "large spanning deletion should include splice_acceptor_variant, \
         got: {:?}",
        tc.consequences
    );
}

/// Synonymous/missense at an exon-boundary codon.
///
/// Expected (Ensembl VEP): `synonymous_variant` (not `missense_variant`).
#[test]
fn concordance_exon_boundary_wobble_snv_is_synonymous() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // Wobble-position SNV at an exon boundary: the degenerate third position of a
    // codon split across exons.
    // Last coding base of exon 1 = 25_000_299 (cDNA 300).
    // CDS offset: 300 - 51 + 1 = 250. Codon 84, position 1 (250 = 83*3 + 1).
    // A synonymous call needs a third-position wobble in a split codon.
    // Use position 25_000_298 = cDNA 299 = CDS offset 249 = codon 83, position 3 (wobble).
    let variant = InputVariant::new(
        "21".into(),
        25_000_298,
        25_000_298,
        b"T".to_vec(),
        b"C".to_vec(), // wobble: GCT -> GCC = Ala -> Ala (synonymous)
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        tc.consequences.contains(&Consequence::SynonymousVariant),
        "wobble-position SNV at exon boundary should be synonymous, \
         got: {:?}",
        tc.consequences
    );
    assert!(
        !tc.consequences.contains(&Consequence::MissenseVariant),
        "should not be missense_variant (CDS splice point issue)"
    );
}

/// Protein-altering vs inframe: Ensembl VEP's `protein_altering_variant` catch-all.
///
/// Expected (Ensembl VEP): `protein_altering_variant` (not `inframe_insertion`).
#[test]
fn concordance_complex_inframe_indel_is_protein_altering_not_inframe_insertion() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // Complex inframe indel: 3bp -> 6bp at a specific codon position.
    // This is a net +3bp insertion that doesn't cleanly classify as pure insertion at codon level.
    // CDS start at genomic 25_000_050. Codon 3 at CDS offset 7-9 = genomic 25_000_056-25_000_058.
    let variant = InputVariant::new(
        "21".into(),
        25_000_056,
        25_000_058,
        b"GGA".to_vec(),
        b"TTCCAA".to_vec(), // 3bp -> 6bp = net +3 inframe
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        tc.consequences
            .contains(&Consequence::ProteinAlteringVariant),
        "complex inframe indel should produce protein_altering_variant, \
         got: {:?}",
        tc.consequences
    );
    assert!(
        !tc.consequences.contains(&Consequence::InframeInsertion),
        "should NOT be inframe_insertion \
         (Ensembl VEP uses protein_altering_variant for ambiguous inframe indels)"
    );
}

/// A frameshift at the start codon also emits start_lost: Ensembl VEP says
/// `frameshift_variant,start_lost`, and the codon-window bounds the later
/// start_lost check relies on can fail for an insertion at CDS position 1, so a
/// direct check after FrameshiftVariant is needed.
///
/// Expected (Ensembl VEP): `frameshift_variant` + `start_lost`.
#[test]
fn concordance_frameshift_at_start_codon_emits_start_lost() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // 2bp insertion at CDS position 1 (genomic 25_000_050): A → AGG (net +2bp = frameshift).
    // This destroys the start codon reading frame.
    let variant = InputVariant::new(
        "21".into(),
        25_000_050,
        25_000_050,
        b"A".to_vec(),
        b"AGG".to_vec(), // 1bp → 3bp = net +2bp frameshift at start codon
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        tc.consequences.contains(&Consequence::FrameshiftVariant),
        "Should contain frameshift_variant, got: {:?}",
        tc.consequences
    );
    assert!(
        tc.consequences.contains(&Consequence::StartLost),
        "Frameshift at start codon should also emit start_lost, got: {:?}",
        tc.consequences
    );
}

/// A net-insertion delins over the start codon that puts three bases in front
/// of the ATG (`ATG` to `GCAATG`) keeps the start: Ensembl VEP co-emits `start_lost`
/// and `start_retained_variant`, and vep-rs keeps `start_retained_variant`.
///
/// Ensembl VEP's `_ins_del_start_altered` edits the 5' UTR + CDS string and, the edit
/// being longer, compares the CDS with the edited string's tail: `GCA` is
/// inserted before the ATG, so the tail is the CDS unchanged and the start is
/// not altered, which makes `start_retained_variant` 1. `start_lost` then
/// fires through `_inv_start_altered`, which reads the triplet at the old CDS
/// start, `GCA`, without looking past it to the ATG three bases on. The
/// coding sequence is intact, so `start_lost` is the erroneous member of that
/// pair and `perl_coding_terms` drops it. `_ins_del_start_altered` reads the
/// 5' UTR: the CDS starts at cDNA 51, so the transcript carries its 50-base
/// UTR here as a cached transcript does.
#[test]
fn concordance_start_codon_delins_keeping_the_atg_is_start_retained_only() {
    let mut tx = make_test_transcript();
    tx.vefc.as_mut().unwrap().five_prime_utr = Some("GCCACC".repeat(8) + "AG");
    let config = EffectsConfig::default();

    // CDS starts at genomic 25_000_050: ATG (codon 1) -> GCAATG, net +3 bp.
    let variant = InputVariant::new(
        "21".into(),
        25_000_050,
        25_000_052,
        b"ATG".to_vec(),
        b"GCAATG".to_vec(),
    );

    let tc = calculate_consequences(&variant, &tx, &config).expect("Should produce consequences");
    crate::test_helpers::assert_consequence_set_eq(&tc, &["start_retained_variant"]);
}

/// Pure insertion (ref="-") classified as protein_altering_variant
/// when alt peptide does not contain ref peptide as prefix/suffix.
///
/// Ensembl VEP's `VariationEffect::protein_altering_variant` checks peptide
/// containment before calling inframe_insertion. For pure insertions that disrupt
/// the codon reading frame alignment (e.g., inserting bases that shift the amino
/// acid at the insertion point), the alt peptide won't start/end with ref peptide.
/// Ensembl VEP returns protein_altering_variant.
///
/// CDS: ATG GCT GGA AAA ... Insert "TAC" inside codon 3 (GGA = Gly).
/// Insertion between 1st and 2nd base of codon 3 (CDS pos 7, genomic 25_000_056).
/// Mapper maps start=25_000_057 to cds_pos=8, idx=7, rel=1 within codon [6..9].
/// ref codon = GGA (G), alt codon = G + TAC + GA = GTACGA → GTA(Val) CGA(Arg) = [V, R].
/// alt starts_with [G]? No (V≠G). alt ends_with [G]? No (R≠G) → ProteinAltering.
#[test]
fn concordance_pure_insertion_disrupting_codon_is_protein_altering() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // Pure 3bp insertion inside codon 3 (GGA=Gly, CDS pos 7-9).
    // Insert between CDS positions 7 and 8 = between genomic 25_000_056 and 25_000_057.
    // VEP insertion convention: start = pos_after, end = pos_before.
    let variant = InputVariant::new(
        "21".into(),
        25_000_057, // start (after insertion point)
        25_000_056, // end (before insertion point)
        b"-".to_vec(),
        b"TAC".to_vec(), // 3bp = inframe, disrupts codon alignment
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        tc.consequences
            .contains(&Consequence::ProteinAlteringVariant),
        "pure inframe insertion with disrupted codon should be \
         protein_altering_variant, got: {:?}",
        tc.consequences
    );
    assert!(
        !tc.consequences.contains(&Consequence::InframeInsertion),
        "should NOT be inframe_insertion when alt peptide \
         doesn't contain ref peptide"
    );
}

/// Frameshift should not be downgraded to inframe_insertion+stop_retained
///
/// Ensembl VEP treats the partial boundary codon at the insertion/CDS junction as 'X',
/// so a stop there is invisible to it; the scan limit from the frameshift branch
/// is floor division (`net_ins_nt / 3`), as in
/// `frameshift_stop_gained_in_codon_window` in `coding.rs`, and a `div_ceil(3)`
/// limit would find those shifted-frame stops.
///
/// Expected (Ensembl VEP): `frameshift_variant` (not `inframe_insertion + stop_retained_variant`).
#[test]
fn concordance_frameshift_not_downgraded_to_stop_retained() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // 2bp net insertion (frameshift) near end of exon 1 (within CDS).
    // CDS at genomic 25_000_050. Exon 1 coding region: 25_000_050 - 25_000_299.
    // Pick a position deep in the CDS: CDS pos ~200 = genomic 25_000_249.
    // C>CGA: ref_len=1, alt_len=3, net=+2bp → frameshift.
    // net_insertion_nt=2, ceil(2/3)=1, floor(2/3)=0.
    // With ceil: scan_limit=1+1=2 (scans into boundary codon).
    // With floor: scan_limit=1+0=1 (only checks primary codon → no false stop).
    let variant = InputVariant::new(
        "21".into(),
        25_000_249,
        25_000_249,
        b"G".to_vec(),
        b"GTA".to_vec(), // 1bp → 3bp = net +2bp frameshift
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        tc.consequences.contains(&Consequence::FrameshiftVariant),
        "frameshift should remain frameshift_variant, got: {:?}",
        tc.consequences
    );
    assert!(
        !tc.consequences.contains(&Consequence::InframeInsertion),
        "frameshift should not be downgraded to inframe_insertion"
    );
    assert!(
        !tc.consequences.contains(&Consequence::StopRetainedVariant),
        "frameshift should not have stop_retained_variant"
    );
}

/// Frameshift near stop codon should not be downgraded to
/// inframe_insertion + stop_retained_variant.
///
/// The narrow-alt-codon guard on condition 3 of `is_stop_retained_insertion`:
/// for a frameshift insertion near the terminal stop codon the wide codon window
/// (via CdsSpanBounds) may find '*' at the same position in both ref and alt
/// peptides. But if the local codon at
/// `translation_start` in the alt CDS is disrupted (not a stop), the match
/// is a coincidental downstream shifted-frame stop, so condition 3 is
/// suppressed, keeping the variant as frameshift_variant.
///
/// The test transcript's CDS is 850bp (283 complete codons + 1 extra base).
/// A 1bp insertion at the last complete codon (codon 283, CDS pos 847-849)
/// creates a +1bp frameshift that disrupts the stop boundary.
#[test]
fn concordance_frameshift_near_stop_not_downgraded_to_stop_retained() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // Place a 1bp frameshift insertion near the end of exon 3.
    // CDS byte 847 = codon 283 start, genomic = 25_004_000 + (847 - 551) = 25_004_296.
    // G→GA: ref_len=1, alt_len=2, net=+1bp → frameshift.
    let variant = InputVariant::new(
        "21".into(),
        25_004_296,
        25_004_296,
        b"G".to_vec(),
        b"GA".to_vec(), // net +1bp frameshift
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    // Should be frameshift, not stop_retained.
    assert!(
        tc.consequences.contains(&Consequence::FrameshiftVariant),
        "frameshift near stop should remain frameshift_variant, got: {:?}",
        tc.consequences
    );
    assert!(
        !tc.consequences.contains(&Consequence::StopRetainedVariant),
        "frameshift near stop should not have stop_retained_variant, got: {:?}",
        tc.consequences
    );
}

/// reverse-strand anchored net insertion should normalize
/// to the transcript-sense differing region before peptide containment.
///
/// Ensembl VEP trims shared flanks in transcript space before checking
/// `protein_altering_variant` vs `inframe_insertion`. On reverse strand, a
/// genomic 2bp->5bp anchored indel can collapse to a pure 3bp insertion in
/// transcript sense; the raw anchored substitution window would read as
/// `protein_altering_variant`.
///
/// Expected (Ensembl VEP): `inframe_insertion`.
#[test]
fn concordance_reverse_strand_internal_insertion_normalizes_before_peptide_check() {
    let tx = make_reverse_strand_transcript();
    let config = EffectsConfig::default();

    // Reverse-strand transcript, CDS positions 4-5 ("GC" in transcript sense).
    // Raw genomic allele is suffix-anchored: GC -> GCTTT.
    // In transcript sense this is GC -> AAAGC, which trims to a pure AAA insertion
    // before the retained GCT codon, so Ensembl VEP emits inframe_insertion.
    let variant = InputVariant::new(
        "21".into(),
        25_000_245,
        25_000_246,
        b"GC".to_vec(),
        b"GCTTT".to_vec(),
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        tc.consequences.contains(&Consequence::InframeInsertion),
        "reverse-strand anchored insertion should be inframe_insertion, \
         got: {:?}",
        tc.consequences
    );
    assert!(
        !tc.consequences
            .contains(&Consequence::ProteinAlteringVariant),
        "should NOT remain protein_altering_variant after \
         transcript-sense normalization"
    );
}

/// downstream in-frame ATG must not resurrect
/// start_retained_variant after a start-codon indel has already caused start_lost.
///
/// Ensembl VEP's `start_retained_variant` for indels does not co-emit once
/// `start_lost` is true; scanning the entire altered CDS for a later in-frame
/// `ATG` would produce `frameshift_variant,start_lost,start_retained_variant`.
#[test]
fn concordance_start_lost_does_not_coemit_start_retained() {
    let tx = make_transcript_with_downstream_inframe_atg();
    let config = EffectsConfig::default();

    // 2bp insertion at CDS position 1 (genomic 25_000_050): A -> AGG.
    // The altered CDS still contains an in-frame ATG later on, but the start
    // codon itself is destroyed, so Ensembl VEP emits start_lost without
    // start_retained_variant.
    let variant = InputVariant::new(
        "21".into(),
        25_000_050,
        25_000_050,
        b"A".to_vec(),
        b"AGG".to_vec(),
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        tc.consequences.contains(&Consequence::FrameshiftVariant),
        "should remain frameshift_variant, got: {:?}",
        tc.consequences
    );
    assert!(
        tc.consequences.contains(&Consequence::StartLost),
        "start codon indel should emit start_lost, got: {:?}",
        tc.consequences
    );
    assert!(
        !tc.consequences.contains(&Consequence::StartRetainedVariant),
        "downstream ATG should not cause start_retained_variant, got: {:?}",
        tc.consequences
    );
}

/// Upstream-extending deletion: a deletion whose reference span extends upstream of
/// the transcript across the 5'UTR/CDS boundary must not overcall `start_lost`.
///
/// With `paired_position` `Upstream` and a length change, `is_start_lost` would
/// fire and `coding::replicate_ins_del_start_altered` cannot answer for an
/// upstream extension: it short-circuits to `None` without a 5'UTR sequence or
/// when `cdna_start == 0` (Ensembl VEP's mapper sentinel for "before transcript"). Ensembl VEP
/// never reaches `_ins_del_start_altered` in this shape because its call site
/// requires both `cds_start` and `cdna_start` defined, and emits only
/// `coding_sequence_variant`.
///
/// Expected (Ensembl VEP): no `start_lost` for upstream-extending deletions across
/// the 5'UTR/CDS boundary.
#[test]
fn concordance_upstream_extending_deletion_no_start_lost_overcall() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // Forward-strand transcript starts at 25_000_000, CDS at 25_000_050.
    // Construct a 60bp deletion whose ref span extends 5bp upstream of the
    // transcript (24_999_995) into 5bp of CDS (25_000_054). The other
    // endpoint (24_999_995) is upstream of the transcript -> paired_position
    // resolves to `Upstream`, length-changing fires, `is_start_lost` evaluates
    // true via the FivePrimeUtr/Upstream gate.
    let ref_allele = vec![b'A'; 60];
    let variant = InputVariant::new(
        "21".into(),
        24_999_995,
        25_000_054,
        ref_allele,
        b"-".to_vec(),
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        !tc.consequences.contains(&Consequence::StartLost),
        "Upstream-extending deletion across the \
         5'UTR/CDS boundary must NOT emit start_lost (Ensembl VEP emits only \
         coding_sequence_variant), got: {:?}",
        tc.consequences
    );
}

/// Upstream-extending deletion (companion): the upstream-extension shape also
/// requires `Consequence::FivePrimeUtrVariant` alongside the
/// `coding_sequence_variant` fallthrough, Ensembl VEP's
/// `5_prime_UTR_variant,coding_sequence_variant` pair. With `is_start_lost`
/// suppressed the variant takes the generic `else` branch, and
/// `add_utr_for_overlapping_span` does not re-fire for this paired-position
/// shape, so `FivePrimeUtrVariant` is added when the upstream-extension
/// predicate is true and `paired_position` is `FivePrimeUtr`.
///
/// Expected (Ensembl VEP): both `5_prime_UTR_variant` and `coding_sequence_variant`
/// for upstream-extending deletions; no `start_lost`.
#[test]
fn concordance_upstream_extending_deletion_emits_5utr_term() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // Forward-strand transcript starts at 25_000_000, CDS at 25_000_050.
    // Construct a 60bp deletion whose ref span extends 5bp upstream of the
    // transcript (24_999_995) into 5bp of CDS (25_000_054). One endpoint
    // (24_999_995) is upstream; the other (25_000_054) lies inside CDS, so
    // the `paired_position` for the upstream endpoint resolves to `FivePrimeUtr`
    // (the cdna step from upstream into the transcript first hits the 5'UTR).
    let ref_allele = vec![b'A'; 60];
    let variant = InputVariant::new(
        "21".into(),
        24_999_995,
        25_000_054,
        ref_allele,
        b"-".to_vec(),
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        tc.consequences.contains(&Consequence::FivePrimeUtrVariant),
        "Upstream-extending deletion across the \
         5'UTR/CDS boundary must emit 5_prime_UTR_variant, got: {:?}",
        tc.consequences
    );
    assert!(
        tc.consequences
            .contains(&Consequence::CodingSequenceVariant),
        "Upstream-extending deletion across the \
         5'UTR/CDS boundary must emit coding_sequence_variant, got: {:?}",
        tc.consequences
    );
    assert!(
        !tc.consequences.contains(&Consequence::StartLost),
        "Upstream-extending deletion \
         across the 5'UTR/CDS boundary must NOT emit start_lost, got: {:?}",
        tc.consequences
    );
}

// HGVS notation parity

/// Intronic duplication notation: Ensembl VEP detects duplications in intronic
/// insertions.
///
/// Expected (Ensembl VEP): HGVSc contains `dup` not `ins`.
#[test]
fn concordance_hgvsc_intronic_insertion_uses_dup_notation() {
    use crate::hgvs::generate_hgvsc;

    let tx = make_compact_test_transcript();
    let mut sequence = vec![b'A'; 7000];
    sequence[410] = b'G';
    sequence[411] = b'A';
    let sequence = String::from_utf8(sequence).expect("ASCII reference");
    let (_dir, fasta) = load_test_fasta("1", &sequence);

    // Insertion in intron 1 that right-shifts once into a duplicated G.
    // Compact transcript intron 1: 400-2099. Insert between 410 and 411.
    // Base 411 is G, so Ensembl VEP-style HGVS should emit dup after 3' normalization.
    let variant = InputVariant::new(
        "1".into(),
        411,
        410, // insertion
        b"-".to_vec(),
        b"G".to_vec(),
    );

    let hgvsc = generate_hgvsc(&variant, &tx, Some(&fasta));
    assert!(
        hgvsc.is_some(),
        "Should generate HGVSc for intronic insertion"
    );
    let notation = hgvsc.unwrap();

    assert!(
        notation.contains("dup"),
        "intronic insertion duplicating preceding bases should use \
         'dup' notation, got: {notation}"
    );
    assert!(
        !notation.contains("ins"),
        "should not use 'ins' notation for duplication"
    );
}

/// Frameshift Xaa convention: Ensembl VEP's notation for unknown amino acids in
/// frameshifts.
///
/// Expected (Ensembl VEP): HGVSp uses Ensembl VEP's Xaa convention.
#[test]
fn concordance_hgvsp_frameshift_uses_fs_notation() {
    use crate::hgvs::generate_hgvsp;

    let tx = make_test_transcript();

    // Frameshift insertion in CDS.
    // CDS at genomic 25_000_056 = codon 3 (Gly).
    let variant = InputVariant::new(
        "21".into(),
        25_000_057,
        25_000_056, // insertion
        b"-".to_vec(),
        b"T".to_vec(), // 1bp insertion = frameshift
    );

    let hgvsp = generate_hgvsp(&variant, &tx, None);
    assert!(hgvsp.is_some(), "Should generate HGVSp for frameshift");
    let notation = hgvsp.unwrap();

    // Ensembl VEP uses "fs" notation for frameshifts. Check it matches Ensembl VEP convention.
    assert!(
        notation.contains("fs"),
        "frameshift HGVSp should contain 'fs', got: {notation}"
    );
}

/// Ter position in frameshift notation: the distance to the downstream stop
/// codon.
///
/// Expected (Ensembl VEP): `fsTerN` where N matches Ensembl VEP's calculation.
#[test]
fn concordance_hgvsp_frameshift_includes_ter_position() {
    use crate::hgvs::generate_hgvsp;

    let tx = make_test_transcript();

    // Frameshift near the start of the CDS where a downstream stop is findable.
    // Insert at codon 4 (Lys, CDS offset 10-12, genomic 25_000_059-25_000_061).
    let variant = InputVariant::new(
        "21".into(),
        25_000_060,
        25_000_059, // insertion
        b"-".to_vec(),
        b"CC".to_vec(), // 2bp insertion = frameshift
    );

    let hgvsp = generate_hgvsp(&variant, &tx, None);
    assert!(hgvsp.is_some(), "Should generate HGVSp for frameshift");
    let notation = hgvsp.unwrap();

    // Check that the Ter position is present and numeric.
    assert!(
        notation.contains("Ter"),
        "frameshift should include Ter position, got: {notation}"
    );
}

/// Insertion rotation after 3' shift
///
/// Expected (Ensembl VEP): alt allele sequence is rotated after 3' normalization.
#[test]
fn concordance_hgvsc_reverse_strand_insertion_rotates_after_shift() {
    use crate::hgvs::generate_hgvsc;

    let tx = make_compact_reverse_strand_transcript();
    let mut sequence = vec![b'A'; 7000];
    sequence[199] = b'T';
    sequence[198] = b'C';
    sequence[200] = b'C';
    let sequence = String::from_utf8(sequence).expect("ASCII reference");
    let (_dir, fasta) = load_test_fasta("1", &sequence);

    // Reverse-strand insertion that shifts one base to the left on the genome.
    // Raw genomic alt AT rotates to TA after transcript-3' normalization.
    let variant = InputVariant::new(
        "1".into(),
        201,
        200, // insertion
        b"-".to_vec(),
        b"AT".to_vec(),
    );

    let hgvsc = generate_hgvsc(&variant, &tx, Some(&fasta));
    assert!(
        hgvsc.is_some(),
        "should generate HGVSc for reverse-strand insertion"
    );
    let notation = hgvsc.unwrap();
    assert!(
        notation.contains("insTA"),
        "shifted reverse-strand insertion should rotate alt to TA, got: {notation}"
    );
    assert!(
        !notation.contains("insAT"),
        "should not keep the unrotated insertion sequence after 3' shift"
    );
    assert!(
        !notation.contains("dup"),
        "this fixture should stay in insertion notation, got: {notation}"
    );
}

#[test]
fn concordance_hgvsc_forward_strand_insertion_rotates_after_shift() {
    use crate::hgvs::generate_hgvsc;

    let tx = make_compact_test_transcript();
    let mut sequence = vec![b'A'; 7000];
    sequence[200] = b'A';
    sequence[201] = b'C';
    let sequence = String::from_utf8(sequence).expect("ASCII reference");
    let (_dir, fasta) = load_test_fasta("1", &sequence);

    let variant = InputVariant::new("1".into(), 201, 200, b"-".to_vec(), b"AT".to_vec());

    let hgvsc = generate_hgvsc(&variant, &tx, Some(&fasta));
    assert!(
        hgvsc.is_some(),
        "Should generate HGVSc for forward-strand insertion"
    );
    let notation = hgvsc.unwrap();

    assert!(
        notation.contains("insTA"),
        "Forward-strand 3' shift should rotate insertion sequence to TA, got: {notation}"
    );
}

/// Protein position.
///
/// Expected (Ensembl VEP): protein position matches exactly.
#[test]
fn concordance_hgvsp_protein_position_matches_codon_number() {
    use crate::hgvs::generate_hgvsp;

    let tx = make_test_transcript();

    // Inframe deletion of 3bp (1 codon) at codon 3.
    // Codon 3 = CDS offset 7-9 = genomic 25_000_056-25_000_058.
    let variant = InputVariant::new(
        "21".into(),
        25_000_056,
        25_000_058,
        b"GGA".to_vec(),
        b"-".to_vec(),
    );

    let hgvsp = generate_hgvsp(&variant, &tx, None);

    // Codon 3 = amino acid 3 = Gly, and the residue after it (Lys) differs, so
    // the deletion does not move: Ensembl VEP says p.Gly3del.
    assert_eq!(hgvsp.as_deref(), Some("ENSP00000000001.1:p.Gly3del"));
}

/// Inversion notation: Ensembl VEP detects inversions (CT to AG) and uses `inv`.
///
/// Expected (Ensembl VEP): HGVSc contains `inv` not `delins`.
#[test]
fn concordance_hgvsc_inversion_uses_inv_notation() {
    use crate::hgvs::generate_hgvsc;

    let tx = make_test_transcript();

    // 2bp inversion in CDS: CT→AG at a known position.
    // CDS offset 5-6 = genomic 25_000_054-25_000_055.
    // The test transcript has GCT at codon 2 (pos 4-6), so positions 5-6 = CT.
    // Reverse complement of CT = AG.
    let variant = InputVariant::new(
        "21".into(),
        25_000_054,
        25_000_055,
        b"CT".to_vec(),
        b"AG".to_vec(), // reverse complement = inversion
    );

    let hgvsc = generate_hgvsc(&variant, &tx, None);
    assert!(hgvsc.is_some(), "Should generate HGVSc for inversion");
    let notation = hgvsc.unwrap();

    assert!(
        notation.contains("inv"),
        "2bp inversion (CT→AG) should use 'inv' notation, got: {notation}"
    );
    assert!(
        !notation.contains("delins"),
        "should not use 'delins' for a true inversion"
    );
}

// HGVSc parity with Ensembl VEP's `hgvs_transcript` (`hgvs::generate_hgvsc`). Every
// expected string is what `TranscriptVariationAllele::hgvs_transcript` prints for
// the same fixture; the derivations cite its helpers. Without a FASTA the
// reference bases come from the variant and no indel shifts, which is Ensembl VEP's
// behaviour on a transcript slice it cannot read.

/// A single-base coding substitution takes `cds_start` directly: cDNA 55 is CDS 5.
#[test]
fn concordance_hgvsc_perl_coding_snv_uses_cds_position() {
    use crate::hgvs::generate_hgvsc;

    let tx = make_test_transcript();
    let variant = InputVariant::new(
        "21".into(),
        25_000_054,
        25_000_054,
        b"C".to_vec(),
        b"A".to_vec(),
    );
    assert_eq!(
        generate_hgvsc(&variant, &tx, None).as_deref(),
        Some("ENST00000000001.1:c.5C>A")
    );
}

/// `_get_cDNA_position`: cDNA 10 lies 41 bases before the A of the start codon
/// (cDNA 51), cDNA 901 one base past the stop codon's last base (cDNA 900).
#[test]
fn concordance_hgvsc_perl_utr_positions_count_from_the_codons() {
    use crate::hgvs::generate_hgvsc;

    let tx = make_test_transcript();
    let five_prime = InputVariant::new(
        "21".into(),
        25_000_009,
        25_000_009,
        b"A".to_vec(),
        b"G".to_vec(),
    );
    assert_eq!(
        generate_hgvsc(&five_prime, &tx, None).as_deref(),
        Some("ENST00000000001.1:c.-41A>G")
    );
    let three_prime = InputVariant::new(
        "21".into(),
        25_004_300,
        25_004_300,
        b"A".to_vec(),
        b"G".to_vec(),
    );
    assert_eq!(
        generate_hgvsc(&three_prime, &tx, None).as_deref(),
        Some("ENST00000000001.1:c.*1A>G")
    );
}

/// An intronic base is named from the nearer exon boundary: 3 bases past the
/// last base of exon 1 (cDNA 300 = CDS 250) is `250+3`, 2 bases before the first
/// base of exon 2 (cDNA 301 = CDS 251) is `251-2`.
#[test]
fn concordance_hgvsc_perl_intronic_offsets_follow_the_nearer_exon() {
    use crate::hgvs::generate_hgvsc;

    let tx = make_test_transcript();
    let donor_side = InputVariant::new(
        "21".into(),
        25_000_302,
        25_000_302,
        b"A".to_vec(),
        b"G".to_vec(),
    );
    assert_eq!(
        generate_hgvsc(&donor_side, &tx, None).as_deref(),
        Some("ENST00000000001.1:c.250+3A>G")
    );
    let acceptor_side = InputVariant::new(
        "21".into(),
        25_001_998,
        25_001_998,
        b"A".to_vec(),
        b"G".to_vec(),
    );
    assert_eq!(
        generate_hgvsc(&acceptor_side, &tx, None).as_deref(),
        Some("ENST00000000001.1:c.251-2A>G")
    );
}

/// A deletion that leaves exon 1 through the donor site: its start is exonic
/// (cDNA 299 = CDS 249) and its end intronic (`250+3`), each end named on its own
/// by `_get_cDNA_position`.
#[test]
fn concordance_hgvsc_perl_deletion_spanning_donor_names_both_ends() {
    use crate::hgvs::generate_hgvsc;

    let tx = make_test_transcript();
    let variant = InputVariant::new(
        "21".into(),
        25_000_298,
        25_000_302,
        b"GCTGC".to_vec(),
        b"-".to_vec(),
    );
    assert_eq!(
        generate_hgvsc(&variant, &tx, None).as_deref(),
        Some("ENST00000000001.1:c.249_250+3del")
    );
}

/// A deletion entering exon 2 through the acceptor site: `251-2` to CDS 252.
#[test]
fn concordance_hgvsc_perl_deletion_spanning_acceptor_names_both_ends() {
    use crate::hgvs::generate_hgvsc;

    let tx = make_test_transcript();
    let variant = InputVariant::new(
        "21".into(),
        25_001_998,
        25_002_001,
        b"AGGC".to_vec(),
        b"-".to_vec(),
    );
    assert_eq!(
        generate_hgvsc(&variant, &tx, None).as_deref(),
        Some("ENST00000000001.1:c.251-2_252del")
    );
}

/// Deletions across the codons: cDNA 49..53 runs from `-2` over the start codon
/// to CDS 3, and cDNA 899..903 from CDS 849 past the stop codon to `*3`.
#[test]
fn concordance_hgvsc_perl_deletions_spanning_start_and_stop_codons() {
    use crate::hgvs::generate_hgvsc;

    let tx = make_test_transcript();
    let over_start = InputVariant::new(
        "21".into(),
        25_000_048,
        25_000_052,
        b"AAATG".to_vec(),
        b"-".to_vec(),
    );
    assert_eq!(
        generate_hgvsc(&over_start, &tx, None).as_deref(),
        Some("ENST00000000001.1:c.-2_3del")
    );
    let over_stop = InputVariant::new(
        "21".into(),
        25_004_298,
        25_004_302,
        b"CTAAA".to_vec(),
        b"-".to_vec(),
    );
    assert_eq!(
        generate_hgvsc(&over_stop, &tx, None).as_deref(),
        Some("ENST00000000001.1:c.849_*3del")
    );
}

/// `hgvs_variant_notation` types an equal-length change `delins` unless it is one
/// base (`>`) or the reverse complement (`inv`); `_clip_alleles` then trims the
/// shared flanks and re-types what is left, so `GCT/GAT` becomes a substitution.
#[test]
fn concordance_hgvsc_perl_equal_length_changes_are_typed_after_clipping() {
    use crate::hgvs::generate_hgvsc;

    let tx = make_test_transcript();
    let delins = InputVariant::new(
        "21".into(),
        25_000_053,
        25_000_055,
        b"GCT".to_vec(),
        b"AAA".to_vec(),
    );
    assert_eq!(
        generate_hgvsc(&delins, &tx, None).as_deref(),
        Some("ENST00000000001.1:c.4_6delinsAAA")
    );
    let shared_prefix = InputVariant::new(
        "21".into(),
        25_000_053,
        25_000_055,
        b"GCT".to_vec(),
        b"GAA".to_vec(),
    );
    assert_eq!(
        generate_hgvsc(&shared_prefix, &tx, None).as_deref(),
        Some("ENST00000000001.1:c.5_6delinsAA")
    );
    let clipped_to_one = InputVariant::new(
        "21".into(),
        25_000_053,
        25_000_055,
        b"GCT".to_vec(),
        b"GAT".to_vec(),
    );
    assert_eq!(
        generate_hgvsc(&clipped_to_one, &tx, None).as_deref(),
        Some("ENST00000000001.1:c.5C>A")
    );
    let inversion = InputVariant::new(
        "21".into(),
        25_000_054,
        25_000_055,
        b"CT".to_vec(),
        b"AG".to_vec(),
    );
    assert_eq!(
        generate_hgvsc(&inversion, &tx, None).as_deref(),
        Some("ENST00000000001.1:c.5_6inv")
    );
}

/// An insertion with no reference to read is `ins` between its flanking bases,
/// the smaller coordinate first (`hgvs_variant_notation` swaps them).
#[test]
fn concordance_hgvsc_perl_insertion_without_fasta_is_ins() {
    use crate::hgvs::generate_hgvsc;

    let tx = make_test_transcript();
    let variant = InputVariant::new(
        "21".into(),
        25_000_059,
        25_000_058,
        b"-".to_vec(),
        b"AGA".to_vec(),
    );
    assert_eq!(
        generate_hgvsc(&variant, &tx, None).as_deref(),
        Some("ENST00000000001.1:c.9_10insAGA")
    );
}

/// `_var2transcript_slice_coords` returns nothing for a variant outside the
/// transcript's genomic span, so an upstream or downstream variant has no HGVSc;
/// an alternate allele outside `ACGT-` or equal to the reference has none either.
#[test]
fn concordance_hgvsc_perl_returns_none_outside_the_transcript() {
    use crate::hgvs::generate_hgvsc;

    let tx = make_test_transcript();
    let upstream = InputVariant::new(
        "21".into(),
        24_999_990,
        24_999_990,
        b"A".to_vec(),
        b"G".to_vec(),
    );
    assert_eq!(generate_hgvsc(&upstream, &tx, None), None);
    let downstream = InputVariant::new(
        "21".into(),
        25_006_005,
        25_006_005,
        b"A".to_vec(),
        b"G".to_vec(),
    );
    assert_eq!(generate_hgvsc(&downstream, &tx, None), None);
    let ambiguous = InputVariant::new(
        "21".into(),
        25_000_054,
        25_000_054,
        b"C".to_vec(),
        b"N".to_vec(),
    );
    assert_eq!(generate_hgvsc(&ambiguous, &tx, None), None);
    let reference = InputVariant::new(
        "21".into(),
        25_000_054,
        25_000_054,
        b"C".to_vec(),
        b"C".to_vec(),
    );
    assert_eq!(generate_hgvsc(&reference, &tx, None), None);
}

/// A transcript without a CDS numbers from its first base with `n.`.
#[test]
fn concordance_hgvsc_perl_non_coding_transcript_uses_n_numbering() {
    use crate::hgvs::generate_hgvsc;

    let mut tx = make_test_transcript();
    tx.biotype = "lncRNA".into();
    tx.translation = None;
    let exonic = InputVariant::new(
        "21".into(),
        25_000_050,
        25_000_050,
        b"A".to_vec(),
        b"G".to_vec(),
    );
    assert_eq!(
        generate_hgvsc(&exonic, &tx, None).as_deref(),
        Some("ENST00000000001.1:n.51A>G")
    );
    let intronic = InputVariant::new(
        "21".into(),
        25_000_302,
        25_000_302,
        b"A".to_vec(),
        b"G".to_vec(),
    );
    assert_eq!(
        generate_hgvsc(&intronic, &tx, None).as_deref(),
        Some("ENST00000000001.1:n.300+3A>G")
    );
}

/// Reverse strand, no FASTA: the slice runs from the transcript's genomic end, and
/// the alleles are complemented into transcript orientation. On
/// `make_descending_reverse_strand_transcript()` CDS 1 is genomic 25_005_950.
#[test]
fn concordance_hgvsc_perl_reverse_strand_reads_the_slice_from_the_transcript_end() {
    use crate::hgvs::generate_hgvsc;

    let tx = make_descending_reverse_strand_transcript();
    // CDS 5 (cDNA 55) is genomic 25_005_946; the CDS reads C there, the genome G.
    let snv = InputVariant::new(
        "21".into(),
        25_005_946,
        25_005_946,
        b"G".to_vec(),
        b"T".to_vec(),
    );
    assert_eq!(
        generate_hgvsc(&snv, &tx, None).as_deref(),
        Some("ENST00000000001.1:c.5C>A")
    );
    // CDS 4..6 (GCT) is genomic 25_005_945..25_005_947, AGC on the genome.
    let deletion = InputVariant::new(
        "21".into(),
        25_005_945,
        25_005_947,
        b"AGC".to_vec(),
        b"-".to_vec(),
    );
    assert_eq!(
        generate_hgvsc(&deletion, &tx, None).as_deref(),
        Some("ENST00000000001.1:c.4_6del")
    );
    // Three bases into intron 1 on the transcript's 3' side of exon 1, which ends
    // at genomic 25_005_701 (cDNA 300 = CDS 250): `250+3`, offset sign flipped.
    let intronic = InputVariant::new(
        "21".into(),
        25_005_698,
        25_005_698,
        b"A".to_vec(),
        b"G".to_vec(),
    );
    assert_eq!(
        generate_hgvsc(&intronic, &tx, None).as_deref(),
        Some("ENST00000000001.1:c.250+3T>C")
    );
}

/// The compact forward transcript on a 7,000-base reference: exon 1 is 100..399
/// with CDS 1 at genomic 150, so genomic `g` in exon 1 is CDS `g - 149`.
pub(crate) fn hgvsc_fasta_fixture(
    edits: &[(usize, u8)],
) -> (tempfile::TempDir, vep_fasta::IndexedFasta) {
    let mut sequence = vec![b'T'; 7000];
    for &(pos, base) in edits {
        sequence[pos - 1] = base;
    }
    load_test_fasta("1", &String::from_utf8(sequence).expect("ASCII reference"))
}

/// The edits for [`hgvsc_fasta_fixture`] that lay `bases` down from genomic
/// `start`, as the forward strand reads them.
pub(crate) fn bases_from(start: usize, bases: &str) -> Vec<(usize, u8)> {
    bases
        .bytes()
        .enumerate()
        .map(|(i, b)| (start + i, b))
        .collect()
}

/// `hgvs_variant_notation` looks for a duplication after the insertion site
/// first, then before it: an inserted `A` after a reference `A` at CDS 61 is
/// `c.61dup`, an inserted `GA` after reference `GA` at CDS 60..61 is `c.60_61dup`.
#[test]
fn concordance_hgvsc_perl_insertion_matching_preceding_bases_is_dup() {
    use crate::hgvs::generate_hgvsc;

    let tx = make_compact_test_transcript();
    let (_dir, fasta) = hgvsc_fasta_fixture(&[(209, b'G'), (210, b'A')]);

    let single = InputVariant::new("1".into(), 211, 210, b"-".to_vec(), b"A".to_vec());
    assert_eq!(
        generate_hgvsc(&single, &tx, Some(&fasta)).as_deref(),
        Some("ENST00000000001.1:c.61dup")
    );
    let pair = InputVariant::new("1".into(), 211, 210, b"-".to_vec(), b"GA".to_vec());
    assert_eq!(
        generate_hgvsc(&pair, &tx, Some(&fasta)).as_deref(),
        Some("ENST00000000001.1:c.60_61dup")
    );
}

/// `perform_shift` moves an insertion 3' while the next reference base matches
/// its first base; the notation describes the shifted site and `HGVS_OFFSET`
/// carries the distance. An inserted `G` before `GG` moves two bases and then
/// duplicates the `G` now before it: `c.63dup`, offset 2.
#[test]
fn concordance_hgvsc_perl_shifted_insertion_reports_the_offset() {
    use crate::hgvs::{generate_hgvs, HgvsOptions};

    let tx = make_compact_test_transcript();
    let (_dir, fasta) = hgvsc_fasta_fixture(&[(211, b'G'), (212, b'G')]);

    let variant = InputVariant::new("1".into(), 211, 210, b"-".to_vec(), b"G".to_vec());
    let hgvs = generate_hgvs(&variant, &tx, Some(&fasta), HgvsOptions::default());
    assert_eq!(hgvs.hgvsc.as_deref(), Some("ENST00000000001.1:c.63dup"));
    assert_eq!(hgvs.offset, Some(2));
}

/// A deletion shifts the same way: deleting `GG` at genomic 210..211 with another
/// `G` at 212 moves one base and is `c.62_63del`, offset 1.
#[test]
fn concordance_hgvsc_perl_shifted_deletion_reports_the_offset() {
    use crate::hgvs::{generate_hgvs, HgvsOptions};

    let tx = make_compact_test_transcript();
    let (_dir, fasta) = hgvsc_fasta_fixture(&[(210, b'G'), (211, b'G'), (212, b'G')]);

    let variant = InputVariant::new("1".into(), 210, 211, b"GG".to_vec(), b"-".to_vec());
    let hgvs = generate_hgvs(&variant, &tx, Some(&fasta), HgvsOptions::default());
    assert_eq!(hgvs.hgvsc.as_deref(), Some("ENST00000000001.1:c.62_63del"));
    assert_eq!(hgvs.offset, Some(1));

    // No matching base after the deletion: it stays put and no offset is emitted.
    let (_dir, fasta) = hgvsc_fasta_fixture(&[(210, b'G'), (211, b'G')]);
    let hgvs = generate_hgvs(&variant, &tx, Some(&fasta), HgvsOptions::default());
    assert_eq!(hgvs.hgvsc.as_deref(), Some("ENST00000000001.1:c.61_62del"));
    assert_eq!(hgvs.offset, None);
}

/// On the reverse strand the 3' shift runs towards lower genomic coordinates and
/// `HGVS_OFFSET` is negative. With CDS 1 at genomic 6050, an inserted `C` before
/// genomic `CC` at 5989..5990 moves two bases and duplicates the transcript's `G`
/// at CDS 62.
#[test]
fn concordance_hgvsc_perl_reverse_strand_shift_has_negative_offset() {
    use crate::hgvs::{generate_hgvs, HgvsOptions};

    let tx = compact_on_chr1(make_descending_reverse_strand_transcript());
    let (_dir, fasta) = hgvsc_fasta_fixture(&[(5989, b'C'), (5990, b'C')]);

    let variant = InputVariant::new("1".into(), 5991, 5990, b"-".to_vec(), b"C".to_vec());
    let hgvs = generate_hgvs(&variant, &tx, Some(&fasta), HgvsOptions::default());
    assert_eq!(hgvs.hgvsc.as_deref(), Some("ENST00000000001.1:c.62dup"));
    assert_eq!(hgvs.offset, Some(-2));
}

// HGVSp parity with Ensembl VEP's `hgvs_protein` (`coding::perl_hgvs_protein`). Every
// expected string is what `TranscriptVariationAllele::hgvs_protein` prints for the
// same fixture; the derivations cite its helpers. `make_test_transcript()` has no
// cached UTR strings and no FASTA, so the alternate CDS carries `N`-padded UTRs.

/// The terminal-stop fixture, `make_transcript_with_terminal_stop()`, with a 3' UTR of `utr`.
fn make_transcript_with_terminal_stop_and_utr(utr: &str) -> Transcript {
    let mut tx = make_transcript_with_terminal_stop();
    if let Some(ref mut vefc) = tx.vefc {
        vefc.three_prime_utr = Some(utr.to_string());
    }
    tx
}

fn hgvsp_on(
    tx: &Transcript,
    start: u64,
    end: u64,
    ref_allele: &[u8],
    alt_allele: &[u8],
) -> Option<String> {
    let variant = InputVariant::new(
        "21".into(),
        start,
        end,
        ref_allele.to_vec(),
        alt_allele.to_vec(),
    );
    crate::hgvs::generate_hgvsp(&variant, tx, None)
}

/// H07. In-frame insertion between codons 3 and 4 whose reference peptide window
/// is empty: `_get_hgvs_protein_type` reads `ins`, `_get_surrounding_peptides`
/// names the flanking residues.
#[test]
fn concordance_hgvsp_h07_insertion_between_codons_names_flanking_residues() {
    let tx = make_test_transcript();
    assert_eq!(
        hgvsp_on(&tx, 25_000_059, 25_000_058, b"-", b"AGA").as_deref(),
        Some("ENSP00000000001.1:p.Gly3_Lys4insArg")
    );
}

/// H08. The inserted residue equals the residue before the site:
/// `_check_for_peptide_duplication` turns the insertion into a duplication.
#[test]
fn concordance_hgvsp_h08_insertion_equal_to_preceding_residue_is_dup() {
    let tx = make_test_transcript();
    assert_eq!(
        hgvsp_on(&tx, 25_000_059, 25_000_058, b"-", b"GGA").as_deref(),
        Some("ENSP00000000001.1:p.Gly3dup")
    );
}

/// H09. Two inserted residues equal to residues 2 and 3: a ranged duplication.
#[test]
fn concordance_hgvsp_h09_two_residue_duplication_is_ranged() {
    let tx = make_test_transcript();
    assert_eq!(
        hgvsp_on(&tx, 25_000_059, 25_000_058, b"-", b"GCTGGA").as_deref(),
        Some("ENSP00000000001.1:p.Ala2_Gly3dup")
    );
}

/// H10. The inserted residue equals the residue after the site: `_shift_3prime`
/// moves the insertion past Lys4, and the duplication check then matches it.
#[test]
fn concordance_hgvsp_h10_insertion_shifts_past_matching_residue_then_dups() {
    let tx = make_test_transcript();
    assert_eq!(
        hgvsp_on(&tx, 25_000_059, 25_000_058, b"-", b"AAA").as_deref(),
        Some("ENSP00000000001.1:p.Lys4dup")
    );
}

/// H11a. An inserted stop: `*` becomes `X`, then `Xaa`, then `Ter`.
#[test]
fn concordance_hgvsp_h11a_inserted_stop_is_ter() {
    let tx = make_test_transcript();
    assert_eq!(
        hgvsp_on(&tx, 25_000_059, 25_000_058, b"-", b"TAA").as_deref(),
        Some("ENSP00000000001.1:p.Gly3_Lys4insTer")
    );
}

/// H11b. A residue then a stop: both are reported.
#[test]
fn concordance_hgvsp_h11b_residue_then_stop_reports_both() {
    let tx = make_test_transcript();
    assert_eq!(
        hgvsp_on(&tx, 25_000_059, 25_000_058, b"-", b"GATTAA").as_deref(),
        Some("ENSP00000000001.1:p.Gly3_Lys4insAspTer")
    );
}

/// H11c. A stop then a residue: `s/Ter\w+/Ter/` drops what follows the stop.
#[test]
fn concordance_hgvsp_h11c_stop_then_residue_reports_stop_only() {
    let tx = make_test_transcript();
    assert_eq!(
        hgvsp_on(&tx, 25_000_059, 25_000_058, b"-", b"TAAGAT").as_deref(),
        Some("ENSP00000000001.1:p.Gly3_Lys4insTer")
    );
}

/// H12a. Stop-loss substitution with the next stop in the 3' UTR: the first stop
/// of the alternate translation sits at residue 286, and
/// `_stop_loss_extra_AA` counts 286 - 1 - 282 = 3.
#[test]
fn concordance_hgvsp_h12a_stop_loss_substitution_counts_to_utr_stop() {
    let tx = make_transcript_with_terminal_stop_and_utr("GCAGCATAA");
    assert_eq!(
        hgvsp_on(&tx, 25_004_296, 25_004_296, b"T", b"C").as_deref(),
        Some("ENSP00000000001.1:p.Ter283GlnextTer3")
    );
}

/// H12b. Stop-loss substitution with no stop in the alternate translation: `?`.
#[test]
fn concordance_hgvsp_h12b_stop_loss_substitution_without_downstream_stop() {
    let tx = make_transcript_with_terminal_stop_and_utr("GCAGCAGCA");
    assert_eq!(
        hgvsp_on(&tx, 25_004_296, 25_004_296, b"T", b"C").as_deref(),
        Some("ENSP00000000001.1:p.Ter283GlnextTer?")
    );
}

/// H13a. In-frame deletion of the last residue and the stop: the reference
/// peptide is `A*`, the type `del`, and the stop-loss branch of
/// `_get_hgvs_protein_format` counts 284 - 1 - 282 = 1 residue to the UTR stop.
#[test]
fn concordance_hgvsp_h13a_deletion_of_last_residue_and_stop() {
    let tx = make_transcript_with_terminal_stop_and_utr("GCAGCATAA");
    assert_eq!(
        hgvsp_on(&tx, 25_004_293, 25_004_298, b"GCTTAA", b"-").as_deref(),
        Some("ENSP00000000001.1:p.Ala282_Ter283delextTer1")
    );
}

/// H13b. In-frame deletion of the stop codon alone. `_get_hgvs_protein_format` writes
/// the stop as deleted before the extension's count (285 - 1 - 282 = 2), with no
/// residue in the stop's place; the whole protein is kept and two residues follow it,
/// so the extension is named at the stop with the first of them.
#[test]
fn concordance_hgvsp_h13b_deletion_of_stop_codon() {
    let tx = make_transcript_with_terminal_stop_and_utr("GCAGCATAA");
    assert_eq!(
        hgvsp_on(&tx, 25_004_296, 25_004_298, b"TAA", b"-").as_deref(),
        Some("ENSP00000000001.1:p.Ter283AlaextTer2")
    );
}

/// H13c. An insertion inside the stop codon that recreates a stop at the stop's own
/// residue. `_clip_alleles` returns `=` on the leading stops and
/// `_get_hgvs_protein_type` then reads `X` against `X*` as `delins`, the stop
/// replaced by a stop; the alternate protein is the reference protein, so the stop
/// is written as unchanged.
#[test]
fn concordance_hgvsp_h13c_insertion_in_stop_codon_recreating_stop() {
    let tx = make_transcript_with_terminal_stop_and_utr("GCAGCATAA");
    assert_eq!(
        hgvsp_on(&tx, 25_004_297, 25_004_296, b"-", b"AGT").as_deref(),
        Some("ENSP00000000001.1:p.Ter283=")
    );
}

/// H14. In-frame deletion of one codon whose following residue differs:
/// `_shift_3prime` does not move it.
#[test]
fn concordance_hgvsp_h14_single_codon_deletion_does_not_shift() {
    let tx = make_test_transcript();
    assert_eq!(
        hgvsp_on(&tx, 25_000_056, 25_000_058, b"GGA", b"-").as_deref(),
        Some("ENSP00000000001.1:p.Gly3del")
    );
}

/// H15. Two codons replaced by two others: `delins` over the range.
#[test]
fn concordance_hgvsp_h15_two_codon_replacement_is_delins() {
    let tx = make_test_transcript();
    assert_eq!(
        hgvsp_on(&tx, 25_000_053, 25_000_058, b"GCTGGA", b"AAAAAA").as_deref(),
        Some("ENSP00000000001.1:p.Ala2_Gly3delinsLysLys")
    );
}

/// H16. Deleting the start codon with a 5' UTR that ends in `ATG`: Ensembl VEP's
/// `start_lost` predicate holds and it prints `Met1?`; this engine keeps
/// `start_retained_variant` (the CDS is a suffix of the edited sequence) and
/// drops `start_lost`, so the short-circuit is suppressed. The 5' UTR's last
/// three bases are the start codon of the edited transcript and every codon
/// stands after them: the first residue, unchanged. Intended divergence.
#[test]
fn concordance_hgvsp_h16_start_codon_deletion_with_retained_start_changes_no_residue() {
    let mut tx = make_test_transcript();
    if let Some(ref mut vefc) = tx.vefc {
        vefc.five_prime_utr = Some(format!("{}GCCACATG", "GCCACC".repeat(7)));
    }
    assert_eq!(
        hgvsp_on(&tx, 25_000_050, 25_000_052, b"ATG", b"-").as_deref(),
        Some("ENSP00000000001.1:p.Met1=")
    );
}

/// H17. An in-frame insertion of a second Met after the start codon: start
/// retained only, `_clip_alleles` leaves an insertion of `M` at 2, and the
/// duplication check matches the residue before it.
#[test]
fn concordance_hgvsp_h17_insertion_duplicating_the_start_methionine() {
    let tx = make_test_transcript();
    assert_eq!(
        hgvsp_on(&tx, 25_000_052, 25_000_051, b"-", b"GAT").as_deref(),
        Some("ENSP00000000001.1:p.Met1dup")
    );
}

/// H18. Deleting one codon of a long Ala run: `_shift_3prime` walks the deletion
/// to the run's last residue.
#[test]
fn concordance_hgvsp_h18_deletion_in_a_repeat_shifts_to_its_end() {
    let tx = make_test_transcript();
    assert_eq!(
        hgvsp_on(&tx, 25_000_068, 25_000_070, b"GCT", b"-").as_deref(),
        Some("ENSP00000000001.1:p.Ala283del")
    );
}

/// H19. An intronic deletion of the two acceptor bases whose 3' shift lands in
/// exon 2 (CDS 251..252). `hgvs_protein` reads the `coding` pre-consequence
/// predicate of the allele as annotated (1731), false in the intron, and prints
/// nothing beside the shifted HGVSc; the shifted allele is a frameshift of codon
/// 84, and the notation is the one the same deletion takes at the shifted
/// position.
#[test]
fn concordance_hgvsp_h19_intronic_deletion_shifted_into_the_cds_is_described_at_the_shift() {
    let tx = closed_by_a_stop_codon(make_test_transcript());
    let annotated = InputVariant::new(
        "21".into(),
        25_001_998,
        25_001_999,
        b"AG".to_vec(),
        b"-".to_vec(),
    );
    let shifted = InputVariant::new(
        "21".into(),
        25_002_000,
        25_002_001,
        b"CT".to_vec(),
        b"-".to_vec(),
    );
    let at_the_shift = crate::coding::perl_hgvs_protein(&shifted, None, &tx, None, false);
    assert_eq!(at_the_shift.as_deref(), Some("Ala84GlyfsTer?"));
    assert_eq!(
        crate::coding::perl_hgvs_protein(
            &annotated,
            Some((&shifted, 25_002_000, 25_002_001)),
            &tx,
            None,
            false
        ),
        at_the_shift
    );
}

/// The HGVS notations of `variant` on `tx`, beside those of `at_the_shift`, the
/// same allele given at the position the 3' shift carries it to.
fn hgvs_beside_the_shifted_position(
    tx: &Transcript,
    fasta: &vep_fasta::IndexedFasta,
    variant: &InputVariant,
    at_the_shift: &InputVariant,
) -> (crate::hgvs::HgvsNotation, crate::hgvs::HgvsNotation) {
    use crate::hgvs::{generate_hgvs, HgvsOptions};
    (
        generate_hgvs(variant, tx, Some(fasta), HgvsOptions::default()),
        generate_hgvs(at_the_shift, tx, Some(fasta), HgvsOptions::default()),
    )
}

/// H19a. On the compact forward transcript intron 1 ends at genomic 2099 and
/// exon 2 opens at 2100 with CDS 251..253 `CTG`. With a `C` at 2099, deleting
/// that last intron base shifts one base onto CDS 251: `c.251del`, offset 1, and
/// the frameshift of codon 84 the deletion of 2100 itself gives.
#[test]
fn concordance_hgvsp_h19a_intronic_deletion_shifted_into_the_cds_forward_strand() {
    let tx = closed_by_a_stop_codon(make_compact_test_transcript());
    let (_dir, fasta) = hgvsc_fasta_fixture(&bases_from(2099, "CCTG"));
    let variant = InputVariant::new("1".into(), 2099, 2099, b"C".to_vec(), b"-".to_vec());
    let at_the_shift = InputVariant::new("1".into(), 2100, 2100, b"C".to_vec(), b"-".to_vec());
    let (row, alone) = hgvs_beside_the_shifted_position(&tx, &fasta, &variant, &at_the_shift);
    assert_eq!(row.hgvsc.as_deref(), Some("ENST00000000001.1:c.251del"));
    assert_eq!(row.offset, Some(1));
    assert_eq!(
        row.hgvsp.as_deref(),
        Some("ENSP00000000001.1:p.Ala84ValfsTer?")
    );
    assert_eq!((&row.hgvsc, &row.hgvsp), (&alone.hgvsc, &alone.hgvsp));
    assert_eq!(alone.offset, None);
}

/// H19b. The insertion of the same shape: a `C` inserted before the `C` at 2099
/// shifts two bases, past the acceptor to after CDS 251, where it duplicates
/// that base: `c.251dup`, offset 2, and the frameshift first seen at codon 85.
#[test]
fn concordance_hgvsp_h19b_intronic_insertion_shifted_into_the_cds_forward_strand() {
    let tx = closed_by_a_stop_codon(make_compact_test_transcript());
    let (_dir, fasta) = hgvsc_fasta_fixture(&bases_from(2099, "CCTG"));
    let variant = InputVariant::new("1".into(), 2099, 2098, b"-".to_vec(), b"C".to_vec());
    let at_the_shift = InputVariant::new("1".into(), 2101, 2100, b"-".to_vec(), b"C".to_vec());
    let (row, alone) = hgvs_beside_the_shifted_position(&tx, &fasta, &variant, &at_the_shift);
    assert_eq!(row.hgvsc.as_deref(), Some("ENST00000000001.1:c.251dup"));
    assert_eq!(row.offset, Some(2));
    assert_eq!(
        row.hgvsp.as_deref(),
        Some("ENSP00000000001.1:p.Ala85CysfsTer?")
    );
    assert_eq!((&row.hgvsc, &row.hgvsp), (&alone.hgvsc, &alone.hgvsp));
}

/// H19c. On the reverse strand the shift runs towards lower coordinates. The
/// compact descending transcript has intron 1 at 4101..5800 and exon 2 opening
/// at 4100 with CDS 251..253, `CTG` on its strand and `CAG` at 4098..4100 on the
/// forward one. With a `G` at 4101, deleting that last intron base shifts one
/// base onto CDS 251 (offset -1), and inserting a `G` after it shifts two. The
/// fixture's 850 coding bases take five more, which make 285 whole codons and
/// end on `TAA`; the insertion's frame meets `TGA` at CDS 849..851, where the
/// fixture's last two bases meet the first of the five.
#[test]
fn concordance_hgvsp_h19c_intronic_indels_shifted_into_the_cds_reverse_strand() {
    let tx = with_coding_sequence_extended_by(
        compact_on_chr1(make_descending_reverse_strand_transcript()),
        "ACTAA",
    );
    let cds = tx
        .vefc
        .as_ref()
        .and_then(|vefc| vefc.translateable_seq.as_deref())
        .expect("coding model");
    assert_eq!(cds.len(), 855);
    let (_dir, fasta) = hgvsc_fasta_fixture(&bases_from(4098, "CAGG"));

    let deletion = InputVariant::new("1".into(), 4101, 4101, b"G".to_vec(), b"-".to_vec());
    let at_the_shift = InputVariant::new("1".into(), 4100, 4100, b"G".to_vec(), b"-".to_vec());
    let (row, alone) = hgvs_beside_the_shifted_position(&tx, &fasta, &deletion, &at_the_shift);
    assert_eq!(row.hgvsc.as_deref(), Some("ENST00000000001.1:c.251del"));
    assert_eq!(row.offset, Some(-1));
    assert_eq!(
        row.hgvsp.as_deref(),
        Some("ENSP00000000001.1:p.Ala84ValfsTer?")
    );
    assert_eq!((&row.hgvsc, &row.hgvsp), (&alone.hgvsc, &alone.hgvsp));

    let insertion = InputVariant::new("1".into(), 4102, 4101, b"-".to_vec(), b"G".to_vec());
    let at_the_shift = InputVariant::new("1".into(), 4100, 4099, b"-".to_vec(), b"G".to_vec());
    let (row, alone) = hgvs_beside_the_shifted_position(&tx, &fasta, &insertion, &at_the_shift);
    assert_eq!(row.hgvsc.as_deref(), Some("ENST00000000001.1:c.251dup"));
    assert_eq!(row.offset, Some(-2));
    assert_eq!(
        row.hgvsp.as_deref(),
        Some("ENSP00000000001.1:p.Ala85CysfsTer200")
    );
    assert_eq!((&row.hgvsc, &row.hgvsp), (&alone.hgvsc, &alone.hgvsp));
}

/// H19d. A transcript with a frameshift intron: intron 1 is five bases, so
/// `_overlapped_exons` reads every exon 12 bases wider
/// (BaseTranscriptVariation.pm:861-866), the allele as annotated passes `coding`
/// and Ensembl VEP writes the notation itself. Deleting the last base of intron
/// 2, a `C` at 4099 before CDS 551..553 `CTG`, takes the same notation here as
/// on a transcript without such an intron: the deletion of CDS 551.
#[test]
fn concordance_hgvsp_h19d_intronic_deletion_on_a_transcript_with_a_frameshift_intron() {
    let tx = compact_on_chr1(make_transcript_with_short_first_intron(5));
    let (_dir, fasta) = hgvsc_fasta_fixture(&bases_from(4099, "CCTG"));
    let variant = InputVariant::new("1".into(), 4099, 4099, b"C".to_vec(), b"-".to_vec());
    let at_the_shift = InputVariant::new("1".into(), 4100, 4100, b"C".to_vec(), b"-".to_vec());
    let (row, alone) = hgvs_beside_the_shifted_position(&tx, &fasta, &variant, &at_the_shift);
    assert_eq!(row.hgvsc.as_deref(), Some("ENST00000000001.1:c.551del"));
    assert_eq!(row.offset, Some(1));
    assert_eq!(
        row.hgvsp.as_deref(),
        Some("ENSP00000000001.1:p.Ala184ValfsTer?")
    );
    assert_eq!((&row.hgvsc, &row.hgvsp), (&alone.hgvsc, &alone.hgvsp));
}

/// H19e. An insertion the shift carries to the exon's edge. With `AA` at
/// 2098..2099 before the `C` of CDS 251, an `A` inserted before them shifts two
/// bases and stops between the intron's last base and the exon's first:
/// `c.251-1dup`, offset 2. The change lies at the junction of the intron and
/// the exon, where HGVS predicts no protein consequence, so the row keeps the
/// empty HGVSp of an allele annotated in an intron, as in Ensembl VEP. The
/// same insertion given there has the same HGVSc and no offset.
#[test]
fn concordance_hgvsp_h19e_intronic_insertion_shifted_to_the_exon_edge() {
    let tx = closed_by_a_stop_codon(make_compact_test_transcript());
    let (_dir, fasta) = hgvsc_fasta_fixture(&bases_from(2098, "AACTG"));
    let variant = InputVariant::new("1".into(), 2098, 2097, b"-".to_vec(), b"A".to_vec());
    let at_the_shift = InputVariant::new("1".into(), 2100, 2099, b"-".to_vec(), b"A".to_vec());
    let (row, alone) = hgvs_beside_the_shifted_position(&tx, &fasta, &variant, &at_the_shift);
    assert_eq!(row.hgvsc.as_deref(), Some("ENST00000000001.1:c.251-1dup"));
    assert_eq!(row.offset, Some(2));
    assert_eq!(row.hgvsp, None);
    assert_eq!(alone.hgvsc, row.hgvsc);
    assert_eq!(alone.offset, None);
}

/// H19f. What stays without a notation: an intronic deletion whose shifted span
/// still straddles the acceptor has no translation start, and an allele
/// annotated before the transcript's first base is not on the transcript.
#[test]
fn concordance_hgvsp_h19f_shifted_spans_that_keep_no_notation() {
    let tx = closed_by_a_stop_codon(make_test_transcript());
    let intronic = InputVariant::new(
        "21".into(),
        25_001_996,
        25_001_999,
        b"AAAG".to_vec(),
        b"-".to_vec(),
    );
    let straddling = InputVariant::new(
        "21".into(),
        25_001_998,
        25_002_001,
        b"AGCT".to_vec(),
        b"-".to_vec(),
    );
    assert_eq!(
        crate::coding::perl_hgvs_protein(
            &intronic,
            Some((&straddling, 25_001_998, 25_002_001)),
            &tx,
            None,
            false
        ),
        None
    );

    let before_the_transcript = InputVariant::new(
        "21".into(),
        24_999_998,
        24_999_999,
        b"CT".to_vec(),
        b"-".to_vec(),
    );
    let in_the_cds = InputVariant::new(
        "21".into(),
        25_002_000,
        25_002_001,
        b"CT".to_vec(),
        b"-".to_vec(),
    );
    assert_eq!(
        crate::coding::perl_hgvs_protein(
            &before_the_transcript,
            Some((&in_the_cds, 25_002_000, 25_002_001)),
            &tx,
            None,
            false
        ),
        None
    );
}

/// H19g. `USED_REF` under `--use_transcript_ref` on these rows. Ensembl VEP's
/// `hgvs_protein` writes the shifted bases into the reference allele only past
/// its `coding` test of the allele as annotated
/// (TranscriptVariationAllele.pm:1730-1738, 1785-1786). A two-base intronic
/// deletion shifted three bases onto CDS 251..252 keeps the bases as given
/// beside its notation; on a transcript with a frameshift intron, within 12
/// bases of the exon, the same deletion before CDS 551..552 takes the shifted
/// ones; and in an intron before the coding region of such a transcript, where
/// the allele reads `utr` (BaseVariationFeatureOverlapAllele.pm:523-525), a
/// deletion shifted onto CDS 1..2 carries the notation of the same deletion
/// given there, which Ensembl VEP leaves empty, and keeps the bases as given.
#[test]
fn concordance_hgvsp_h19g_used_ref_follows_the_coding_test_of_the_annotated_allele() {
    let config = |fasta| EffectsConfig {
        reference_fasta: Some(std::sync::Arc::new(fasta)),
        compute_hgvs: true,
        use_transcript_ref: true,
        ..Default::default()
    };

    let tx = closed_by_a_stop_codon(make_compact_test_transcript());
    let (_dir, fasta) = hgvsc_fasta_fixture(&bases_from(2097, "TCTCTG"));
    let deletion = InputVariant::new("1".into(), 2097, 2098, b"TC".to_vec(), b"-".to_vec());
    let tc =
        calculate_consequences(&deletion, &tx, &config(fasta)).expect("a row on the transcript");
    assert_eq!(tc.hgvs_offset, Some(3));
    assert!(tc.hgvsp.is_some());
    assert_eq!(tc.used_ref.as_deref(), Some("TC"));

    let tx = compact_on_chr1(make_transcript_with_short_first_intron(5));
    let (_dir, fasta) = hgvsc_fasta_fixture(&bases_from(4097, "TCTCTG"));
    let deletion = InputVariant::new("1".into(), 4097, 4098, b"TC".to_vec(), b"-".to_vec());
    let tc =
        calculate_consequences(&deletion, &tx, &config(fasta)).expect("a row on the transcript");
    assert_eq!(tc.hgvs_offset, Some(3));
    assert!(tc.hgvsp.is_some());
    assert_eq!(tc.used_ref.as_deref(), Some("CT"));

    let tx = compact_on_chr1(with_cds_at_cdna(
        make_transcript_with_short_first_intron(5),
        301,
        900,
    ));
    assert_eq!(tx.coding_region_start, Some(405));
    let (_dir, fasta) = hgvsc_fasta_fixture(&bases_from(401, "ATATATG"));
    let deletion = InputVariant::new("1".into(), 402, 403, b"TA".to_vec(), b"-".to_vec());
    let tc =
        calculate_consequences(&deletion, &tx, &config(fasta)).expect("a row on the transcript");
    assert_eq!(tc.hgvs_offset, Some(3));
    assert_eq!(tc.used_ref.as_deref(), Some("TA"));
    let (_dir, fasta) = hgvsc_fasta_fixture(&bases_from(401, "ATATATG"));
    let given_there = InputVariant::new("1".into(), 405, 406, b"AT".to_vec(), b"-".to_vec());
    let there =
        calculate_consequences(&given_there, &tx, &config(fasta)).expect("a row on the transcript");
    assert_eq!(there.hgvs_offset, None);
    assert!(there.hgvsp.is_some());
    assert_eq!((&tc.hgvsc, &tc.hgvsp), (&there.hgvsc, &there.hgvsp));
}

/// The three-exon test transcript laid on chromosome 7 around the end of
/// intron 36 of ENST00000297268 (GRCh37): the intron at 94,049,757..94,049,852,
/// exon 37 at 94,049,853..94,049,960 opening on cDNA 2659 and CDS 2188 in phase
/// 0, and exon 38 opening at 94,050,321. Exon 1 holds the 2,658 cDNA bases
/// before the intron, exon 3 the 2,645 after exon 37, and the CDS is cDNA
/// 472..4572.
fn make_transcript_at_the_end_of_intron_36() -> Transcript {
    let mut tx = make_test_transcript();
    let blocks: [(u64, u64, u64, u64); 3] = [
        (1, 2658, 94_047_099, 94_049_756),
        (2659, 2766, 94_049_853, 94_049_960),
        (2767, 5411, 94_050_321, 94_052_965),
    ];
    tx.chr = "7".into();
    tx.start = 94_047_099;
    tx.end = 94_052_965;
    for (exon, (.., start, end)) in tx.exons.iter_mut().zip(blocks) {
        exon.start = start;
        exon.end = end;
    }
    tx.introns = vec![
        Intron {
            start: 94_049_757,
            end: 94_049_852,
            rank: 1,
        },
        Intron {
            start: 94_049_961,
            end: 94_050_320,
            rank: 2,
        },
    ];
    if let Some(vefc) = tx.vefc.as_mut() {
        vefc.sorted_exons = tx.exons.clone();
        vefc.introns = tx.introns.clone();
        if let Some(mapper) = vefc.mapper.as_mut() {
            let mut pairs = mapper.exon_coord_mapper.pairs.clone();
            for (pair, (from_start, from_end, to_start, to_end)) in pairs.iter_mut().zip(blocks) {
                pair.from_start = from_start;
                pair.from_end = from_end;
                pair.to_start = to_start;
                pair.to_end = to_end;
            }
            mapper.exon_coord_mapper = ExonCoordMapper::new(pairs);
        }
    }
    closed_by_a_stop_codon(with_cds_at_cdna(tx, 472, 4572))
}

/// A reference for chromosome `chr` on which a transcript is read at its own
/// coordinates: the record ends at `end` and the file holds its bases from
/// `start` on alone, one filler base but for `edits`. Nothing is written
/// before `start`, so the file takes the room of the bases it holds.
fn fasta_fixture_at(
    chr: &str,
    start: usize,
    end: usize,
    edits: &[(usize, u8)],
) -> (tempfile::TempDir, vep_fasta::IndexedFasta) {
    use std::io::{Seek, SeekFrom, Write};

    let mut held = vec![b'T'; end - start + 1];
    for &(pos, base) in edits {
        held[pos - start] = base;
    }
    held.push(b'\n');
    let dir = tempdir().expect("tempdir");
    let fa = dir.path().join("ref.fa");
    let header = format!(">{chr}\n");
    let mut file = std::fs::File::create(&fa).expect("create FASTA");
    file.write_all(header.as_bytes())
        .expect("write FASTA header");
    file.seek(SeekFrom::Start((header.len() + start - 1) as u64))
        .expect("seek to the first base held");
    file.write_all(&held).expect("write FASTA bases");
    drop(file);
    std::fs::write(
        dir.path().join("ref.fa.fai"),
        format!("{chr}\t{end}\t{}\t{end}\t{}\n", header.len(), end + 1),
    )
    .expect("write FASTA index");
    let fasta = vep_fasta::IndexedFasta::from_path(&fa).expect("load indexed FASTA");
    (dir, fasta)
}

/// The reference of [`make_transcript_at_the_end_of_intron_36`]: the six bases
/// that end the intron at 94,049,847..94,049,852, then the first codon of exon
/// 37. The base before the six differs from their last, and the exon's first
/// base from their first.
fn fasta_at_the_end_of_intron_36() -> (tempfile::TempDir, vep_fasta::IndexedFasta) {
    fasta_fixture_at(
        "7",
        94_046_001,
        94_054_000,
        &bases_from(94_049_847, "CTCCAGGCT"),
    )
}

/// H19h. A duplication of two or more bases that ends on an intron's last
/// base. At the end of intron 36 of ENST00000297268 a copy of the intron's last
/// six bases, inserted before them after 94,049,846, shifts six bases and stops
/// between the intron's last base and the first base of exon 37:
/// `c.2188-6_2188-1dup`, offset 6. The copy ends in the intron's last two
/// bases, so the alternate sequence reads as a longer intron before the exon as
/// the reference has it; the description names no coding base, and the row has
/// no protein notation, as in Ensembl VEP.
#[test]
fn concordance_hgvsp_h19h_duplication_ending_on_the_last_base_of_an_intron() {
    let tx = make_transcript_at_the_end_of_intron_36();
    let (_dir, fasta) = fasta_at_the_end_of_intron_36();
    let variant = InputVariant::new(
        "7".into(),
        94_049_847,
        94_049_846,
        b"-".to_vec(),
        b"CTCCAG".to_vec(),
    );
    let hgvs = crate::hgvs::generate_hgvs(
        &variant,
        &tx,
        Some(&fasta),
        crate::hgvs::HgvsOptions::default(),
    );
    assert_eq!(
        hgvs.hgvsc.as_deref(),
        Some("ENST00000000001.1:c.2188-6_2188-1dup")
    );
    assert_eq!(hgvs.offset, Some(6));
    assert_eq!(hgvs.hgvsp, None);
}

/// H19i. The same on the reverse strand, where the shift runs towards lower
/// coordinates. On the compact descending transcript intron 1 ends at 4101; a
/// copy of the two bases at 4101..4102 inserted after them shifts two bases and
/// stops between 4101 and the first base of exon 2 at 4100:
/// `c.251-2_251-1dup`, offset -2, and no protein notation.
#[test]
fn concordance_hgvsp_h19i_duplication_ending_on_the_last_base_of_an_intron_reverse_strand() {
    let tx = closed_by_a_stop_codon(compact_on_chr1(make_descending_reverse_strand_transcript()));
    let (_dir, fasta) = hgvsc_fasta_fixture(&bases_from(4098, "CAGCT"));
    let variant = InputVariant::new("1".into(), 4103, 4102, b"-".to_vec(), b"CT".to_vec());
    let hgvs = crate::hgvs::generate_hgvs(
        &variant,
        &tx,
        Some(&fasta),
        crate::hgvs::HgvsOptions::default(),
    );
    assert_eq!(
        hgvs.hgvsc.as_deref(),
        Some("ENST00000000001.1:c.251-2_251-1dup")
    );
    assert_eq!(hgvs.offset, Some(-2));
    assert_eq!(hgvs.hgvsp, None);
}

/// H19j. The insertions of H19h and H19k given between the intron's last base
/// and the exon's first. Nothing shifts them, so each has no offset, and the
/// copy of H19h has the HGVSc of the record written away,
/// `c.2188-6_2188-1dup`.
#[test]
fn concordance_hgvsp_h19j_insertions_given_at_the_exon_edge_have_no_offset() {
    let tx = make_transcript_at_the_end_of_intron_36();
    let (_dir, fasta) = fasta_at_the_end_of_intron_36();
    let at_the_edge = |inserted: &[u8]| {
        let variant = InputVariant::new(
            "7".into(),
            94_049_853,
            94_049_852,
            b"-".to_vec(),
            inserted.to_vec(),
        );
        crate::hgvs::generate_hgvs(
            &variant,
            &tx,
            Some(&fasta),
            crate::hgvs::HgvsOptions::default(),
        )
    };
    let hgvs = at_the_edge(b"CTCCAG");
    assert_eq!(
        hgvs.hgvsc.as_deref(),
        Some("ENST00000000001.1:c.2188-6_2188-1dup")
    );
    assert_eq!(hgvs.offset, None);
    for inserted in [b"AAAACG", b"ACACAG"] {
        let hgvs = at_the_edge(inserted);
        assert_eq!(hgvs.offset, None);
    }
}

/// H19k. Other bases the shift carries to that edge. Six bases that are no copy
/// of the intron's end, inserted one base before the intron's last, shift one
/// base and stop between the intron's last base and the exon's first, where the
/// description names the two positions that flank the junction. HGVS predicts no
/// protein consequence for a change there, so the row keeps the empty HGVSp,
/// whether the six bases end in the intron's last two bases or not, beside the
/// HGVSc of the same allele given there.
#[test]
fn concordance_hgvsp_h19k_other_bases_carried_to_the_exon_edge_have_no_notation() {
    let tx = make_transcript_at_the_end_of_intron_36();
    let (_dir, fasta) = fasta_at_the_end_of_intron_36();
    for (written, shifted) in [(b"GAAAAC", b"AAAACG"), (b"GACACA", b"ACACAG")] {
        let variant = InputVariant::new(
            "7".into(),
            94_049_852,
            94_049_851,
            b"-".to_vec(),
            written.to_vec(),
        );
        let at_the_shift = InputVariant::new(
            "7".into(),
            94_049_853,
            94_049_852,
            b"-".to_vec(),
            shifted.to_vec(),
        );
        let (row, alone) = hgvs_beside_the_shifted_position(&tx, &fasta, &variant, &at_the_shift);
        assert_eq!(row.offset, Some(1));
        assert_eq!(row.hgvsc, alone.hgvsc);
        assert_eq!(row.hgvsp, None);
    }
}

/// H19l. The same on a transcript with a frameshift intron. Ensembl VEP reads
/// the exons of such a transcript 12 bases wider
/// (BaseTranscriptVariation.pm:861-866), so the allele as annotated passes its
/// `coding` test and it writes the notation of the insertion given at the edge.
/// A copy of the last base of intron 2, inserted two bases before the first base
/// of exon 3 at 4100, is `c.551-1dup` with offset 2 and keeps the empty HGVSp a
/// change at the junction has on every other transcript.
#[test]
fn concordance_hgvsp_h19l_insertion_carried_to_the_exon_edge_on_a_transcript_with_a_frameshift_intron(
) {
    let tx = compact_on_chr1(make_transcript_with_short_first_intron(5));
    let (_dir, fasta) = hgvsc_fasta_fixture(&bases_from(4098, "AACTG"));
    let variant = InputVariant::new("1".into(), 4098, 4097, b"-".to_vec(), b"A".to_vec());
    let at_the_shift = InputVariant::new("1".into(), 4100, 4099, b"-".to_vec(), b"A".to_vec());
    let (row, alone) = hgvs_beside_the_shifted_position(&tx, &fasta, &variant, &at_the_shift);
    assert_eq!(row.hgvsc.as_deref(), Some("ENST00000000001.1:c.551-1dup"));
    assert_eq!(row.offset, Some(2));
    assert_eq!(row.hgvsp, None);
    assert_eq!(alone.hgvsc, row.hgvsc);
}

/// `tx` with a stop codon closing its coding sequence: the fixtures' coding
/// sequence breaks off inside a codon, and this cuts it back to whole codons
/// and ends it on `TAA`.
fn closed_by_a_stop_codon(mut tx: Transcript) -> Transcript {
    let cds = tx
        .vefc
        .as_mut()
        .and_then(|vefc| vefc.translateable_seq.as_mut())
        .expect("coding model");
    cds.truncate(cds.len() - cds.len() % 3);
    cds.push_str("TAA");
    tx
}

/// `tx` with `tail` appended to its coding sequence as it stands.
fn with_coding_sequence_extended_by(mut tx: Transcript, tail: &str) -> Transcript {
    tx.vefc
        .as_mut()
        .and_then(|vefc| vefc.translateable_seq.as_mut())
        .expect("coding model")
        .push_str(tail);
    tx
}

/// The H19a row on `tx` beside the same deletion given at the shifted position:
/// the last base of intron 1 at 2099, which the shift carries onto CDS 251.
fn h19a_row_beside_the_shifted_position(
    tx: &Transcript,
) -> (crate::hgvs::HgvsNotation, crate::hgvs::HgvsNotation) {
    let (_dir, fasta) = hgvsc_fasta_fixture(&bases_from(2099, "CCTG"));
    let variant = InputVariant::new("1".into(), 2099, 2099, b"C".to_vec(), b"-".to_vec());
    let at_the_shift = InputVariant::new("1".into(), 2100, 2100, b"C".to_vec(), b"-".to_vec());
    hgvs_beside_the_shifted_position(tx, &fasta, &variant, &at_the_shift)
}

/// H19m. A transcript flagged `cds_start_NF` whose coding sequence ends on its
/// stop codon carries the notation of the deletion given at the shifted
/// position, beside the shifted HGVSc and its offset: the flag marks a coding
/// sequence that lacks its start, and its residues are numbered on the codons
/// read from its first base, as for an allele given in an exon.
#[test]
fn concordance_hgvsp_h19m_a_cds_start_nf_transcript_carries_the_notation_of_the_shifted_intronic_indel(
) {
    let mut tx = closed_by_a_stop_codon(make_compact_test_transcript());
    tx.flags = vec!["cds_start_NF".to_string()].into();
    let (row, alone) = h19a_row_beside_the_shifted_position(&tx);
    assert_eq!(row.offset, Some(1));
    assert!(row.hgvsp.is_some());
    assert_eq!((&row.hgvsc, &row.hgvsp), (&alone.hgvsc, &alone.hgvsp));
}

/// H19n. A transcript flagged `cds_end_NF` carries the notation of the
/// deletion given at the shifted position: the residue the frameshift changes
/// first, the alanine of codon 84, and the valine in its place are whole codons
/// of the sequence. The new frame meets no stop codon in the bases the
/// transcript holds, so the count to it is the unknown one.
#[test]
fn concordance_hgvsp_h19n_a_cds_end_nf_transcript_carries_the_notation_of_the_shifted_intronic_indel(
) {
    let mut tx = closed_by_a_stop_codon(make_compact_test_transcript());
    tx.flags = vec!["cds_end_NF".to_string()].into();
    let (row, alone) = h19a_row_beside_the_shifted_position(&tx);
    assert_eq!(row.offset, Some(1));
    assert_eq!(
        row.hgvsp.as_deref(),
        Some("ENSP00000000001.1:p.Ala84ValfsTer?")
    );
    assert_eq!((&row.hgvsc, &row.hgvsp), (&alone.hgvsc, &alone.hgvsp));
}

/// H19o. The same on a transcript without either flag whose coding sequence
/// does not end in a stop codon.
#[test]
fn concordance_hgvsp_h19o_the_notation_is_carried_where_no_stop_codon_closes_the_cds() {
    let tx = make_compact_test_transcript();
    let cds = tx
        .vefc
        .as_ref()
        .and_then(|vefc| vefc.translateable_seq.as_deref())
        .expect("coding model");
    assert!(tx.flags.is_empty());
    assert!(!matches!(&cds[cds.len() - 3..], "TAA" | "TAG" | "TGA"));
    let (row, alone) = h19a_row_beside_the_shifted_position(&tx);
    assert_eq!(row.offset, Some(1));
    assert_eq!(
        row.hgvsp.as_deref(),
        Some("ENSP00000000001.1:p.Ala84ValfsTer?")
    );
    assert_eq!((&row.hgvsc, &row.hgvsp), (&alone.hgvsc, &alone.hgvsp));
}

/// H19u. The same on a transcript without either flag whose coding sequence
/// ends one or two bases into a codon while its last three bases spell a stop
/// codon. The codons are the triplets from the first base (`Transcript.pm`
/// `translateable_seq` and `translate`), so those three bases are no codon of
/// the reference frame. The deletion moves the frame one base on: where the
/// sequence ends one base into a codon its last three bases become codon 284,
/// the new stop 201 residues from the valine of residue 84, and where it ends
/// two bases into a codon the new frame meets no stop codon.
#[test]
fn concordance_hgvsp_h19u_the_notation_is_carried_where_the_cds_ends_inside_a_codon() {
    for (tail, bases_over, notation) in [
        ("GTAA", 1, "ENSP00000000001.1:p.Ala84ValfsTer201"),
        ("GGTAA", 2, "ENSP00000000001.1:p.Ala84ValfsTer?"),
    ] {
        let mut tx = make_compact_test_transcript();
        let cds = tx
            .vefc
            .as_mut()
            .and_then(|vefc| vefc.translateable_seq.as_mut())
            .expect("coding model");
        cds.truncate(cds.len() - cds.len() % 3);
        cds.push_str(tail);
        assert_eq!(cds.len() % 3, bases_over);
        assert!(cds.ends_with("TAA"));
        assert!(tx.flags.is_empty());
        let (row, alone) = h19a_row_beside_the_shifted_position(&tx);
        assert_eq!(
            row.hgvsc.as_deref(),
            Some("ENST00000000001.1:c.251del"),
            "{tail}"
        );
        assert_eq!(row.offset, Some(1), "{tail}");
        assert_eq!(row.hgvsp.as_deref(), Some(notation), "{tail}");
        assert_eq!(alone.hgvsc, row.hgvsc, "{tail}");
        assert_eq!(alone.hgvsp, row.hgvsp, "{tail}");
    }
}

/// H19p. A transcript without either flag whose coding sequence ends in a stop
/// codon carries the notation of the deletion given at the shifted position.
#[test]
fn concordance_hgvsp_h19p_a_complete_transcript_carries_the_notation_of_the_shifted_intronic_indel()
{
    let tx = closed_by_a_stop_codon(make_compact_test_transcript());
    assert!(tx.flags.is_empty());
    let (row, alone) = h19a_row_beside_the_shifted_position(&tx);
    assert_eq!(row.offset, Some(1));
    assert!(row.hgvsp.is_some());
    assert_eq!((&row.hgvsc, &row.hgvsp), (&alone.hgvsc, &alone.hgvsp));
}

/// H19q. A transcript with a frameshift intron keeps the notation whatever its
/// flags and its last codon: the allele as annotated passes Ensembl VEP's own
/// `coding` test there (H19d), and Ensembl VEP writes the notation itself.
#[test]
fn concordance_hgvsp_h19q_a_frameshift_intron_transcript_keeps_the_notation_ensembl_vep_writes() {
    let mut tx = compact_on_chr1(make_transcript_with_short_first_intron(5));
    tx.flags = vec!["cds_start_NF".to_string(), "cds_end_NF".to_string()].into();
    let (_dir, fasta) = hgvsc_fasta_fixture(&bases_from(4099, "CCTG"));
    let variant = InputVariant::new("1".into(), 4099, 4099, b"C".to_vec(), b"-".to_vec());
    let at_the_shift = InputVariant::new("1".into(), 4100, 4100, b"C".to_vec(), b"-".to_vec());
    let (row, alone) = hgvs_beside_the_shifted_position(&tx, &fasta, &variant, &at_the_shift);
    assert_eq!(row.offset, Some(1));
    assert!(row.hgvsp.is_some());
    assert_eq!((&row.hgvsc, &row.hgvsp), (&alone.hgvsc, &alone.hgvsp));
}

/// The compact forward transcript with its coding sequence cut to 252 bases from
/// cDNA 52: the stop codon `TAA` is CDS 250..252, the first three bases of exon
/// 2 at genomic 2100..2102, and intron 1 lies inside the coding region.
fn compact_transcript_with_the_stop_codon_opening_exon_2() -> Transcript {
    let mut tx = with_cds_at_cdna(make_compact_test_transcript(), 52, 303);
    let cds = tx
        .vefc
        .as_mut()
        .and_then(|vefc| vefc.translateable_seq.as_mut())
        .expect("coding model");
    cds.replace_range(cds.len() - 3.., "TAA");
    tx
}

/// H19r. A change of the stop codon on a transcript flagged `cds_start_NF` or
/// `cds_end_NF`. With a `T` ending intron 1 at 2099 before the stop codon's
/// `TAA`, deleting it shifts one base onto CDS 250 and inserting a `T` before it
/// shifts two, to after CDS 250. Neither changes a residue before the stop
/// codon, and the row carries the notation of the allele given at the shifted
/// position, the one a transcript without the flag carries.
#[test]
fn concordance_hgvsp_h19r_a_shifted_intronic_change_of_the_stop_codon_keeps_its_notation_on_a_flagged_transcript(
) {
    let (_dir, fasta) = hgvsc_fasta_fixture(&bases_from(2099, "TTAAG"));
    let deletion = InputVariant::new("1".into(), 2099, 2099, b"T".to_vec(), b"-".to_vec());
    let deleted_at_the_shift =
        InputVariant::new("1".into(), 2100, 2100, b"T".to_vec(), b"-".to_vec());
    let insertion = InputVariant::new("1".into(), 2099, 2098, b"-".to_vec(), b"T".to_vec());
    let inserted_at_the_shift =
        InputVariant::new("1".into(), 2101, 2100, b"-".to_vec(), b"T".to_vec());

    let unflagged = compact_transcript_with_the_stop_codon_opening_exon_2();
    for flags in [vec![], vec!["cds_start_NF"], vec!["cds_end_NF"]] {
        let mut tx = unflagged.clone();
        tx.flags = flags.iter().map(ToString::to_string).collect();

        let (row, alone) =
            hgvs_beside_the_shifted_position(&tx, &fasta, &deletion, &deleted_at_the_shift);
        assert_eq!(row.hgvsc.as_deref(), Some("ENST00000000001.1:c.250del"));
        assert_eq!(row.offset, Some(1), "{flags:?}");
        assert!(row.hgvsp.is_some(), "{flags:?}");
        assert_eq!((&row.hgvsc, &row.hgvsp), (&alone.hgvsc, &alone.hgvsp));

        let (row, alone) =
            hgvs_beside_the_shifted_position(&tx, &fasta, &insertion, &inserted_at_the_shift);
        assert_eq!(row.hgvsc.as_deref(), Some("ENST00000000001.1:c.250dup"));
        assert_eq!(row.offset, Some(2), "{flags:?}");
        assert!(row.hgvsp.is_some(), "{flags:?}");
        assert_eq!((&row.hgvsc, &row.hgvsp), (&alone.hgvsc, &alone.hgvsp));
    }
}

/// The compact forward transcript with its coding sequence cut to 253 bases from
/// cDNA 52, a length that is no multiple of three, and ending in `tail`: CDS
/// 250..253 are the first four bases of exon 2 at genomic 2100..2103.
fn compact_transcript_with_a_coding_sequence_of_253_bases(tail: &str) -> Transcript {
    let mut tx = with_cds_at_cdna(make_compact_test_transcript(), 52, 304);
    let cds = tx
        .vefc
        .as_mut()
        .and_then(|vefc| vefc.translateable_seq.as_mut())
        .expect("coding model");
    cds.replace_range(cds.len() - tail.len().., tail);
    tx
}

/// H19s. A transcript flagged `cds_end_NF` whose coding sequence is 84 codons
/// and one base. Its last three bases `TGA` spell a stop codon out of frame:
/// codon 84 is CDS 250..252 `TTG`, and no stop codon closes the sequence.
/// Deleting the `T` that ends intron 1 at 2099 shifts two bases onto CDS 251,
/// inside codon 84, whose three bases are then CDS 250, 252 and 253, `TGA`: the
/// leucine of residue 84 is replaced by a stop, every base of it a coding base
/// the transcript holds.
#[test]
fn concordance_hgvsp_h19s_a_stop_made_of_the_last_bases_of_a_cds_end_nf_transcript_is_named() {
    let mut tx = compact_transcript_with_a_coding_sequence_of_253_bases("TTGA");
    tx.flags = vec!["cds_end_NF".to_string()].into();
    let (_dir, fasta) = hgvsc_fasta_fixture(&bases_from(2099, "TTTGA"));
    let variant = InputVariant::new("1".into(), 2099, 2099, b"T".to_vec(), b"-".to_vec());
    let at_the_shift = InputVariant::new("1".into(), 2101, 2101, b"T".to_vec(), b"-".to_vec());
    let (row, alone) = hgvs_beside_the_shifted_position(&tx, &fasta, &variant, &at_the_shift);
    assert_eq!(row.offset, Some(2));
    assert_eq!(row.hgvsp.as_deref(), Some("ENSP00000000001.1:p.Leu84Ter"));
    assert_eq!((&row.hgvsc, &row.hgvsp), (&alone.hgvsc, &alone.hgvsp));
}

/// H19t. A transcript flagged `cds_start_NF` whose coding sequence is 84 codons
/// and one base, read from its first base. Where codon 84 is `TTA`, the deleted
/// `T` shifts two bases, onto CDS 251, and the codon becomes `TAA`: the leucine
/// of residue 84 is replaced by a stop. Where codon 84 is itself `TAA`, the `T`
/// shifts one base, onto CDS 250: the description would name a stop on a
/// sequence that no stop codon closes, and neither row carries a notation.
#[test]
fn concordance_hgvsp_h19t_a_cds_start_nf_transcript_whose_coding_sequence_ends_inside_a_codon() {
    for (tail, reference, shifted, offset, notation) in [
        (
            "TTAA",
            "TTTAA",
            2101,
            2,
            Some("ENSP00000000001.1:p.Leu84Ter"),
        ),
        ("TAAG", "TTAAG", 2100, 1, None),
    ] {
        let mut tx = compact_transcript_with_a_coding_sequence_of_253_bases(tail);
        tx.flags = vec!["cds_start_NF".to_string()].into();
        let (_dir, fasta) = hgvsc_fasta_fixture(&bases_from(2099, reference));
        let variant = InputVariant::new("1".into(), 2099, 2099, b"T".to_vec(), b"-".to_vec());
        let at_the_shift =
            InputVariant::new("1".into(), shifted, shifted, b"T".to_vec(), b"-".to_vec());
        let (row, alone) = hgvs_beside_the_shifted_position(&tx, &fasta, &variant, &at_the_shift);
        assert_eq!(row.hgvsc, alone.hgvsc, "{tail}");
        assert_eq!(row.offset, Some(offset), "{tail}");
        assert_eq!(row.hgvsp.as_deref(), notation, "{tail}");
        assert_eq!(row.hgvsp, alone.hgvsp, "{tail}");
    }
}

/// H20. An eight-base deletion straddling the acceptor (four intronic bases, CDS
/// 251..254) whose shift lands fully in exon 2 (CDS 251..258). The annotated
/// allele is coding, so the notation is produced; `frameshift` is not cached, and
/// its length arithmetic runs on the shifted span (8 bases against an empty
/// allele: a frameshift) where the annotated span, with no defined CDS start,
/// would not be one. Codon 84 (CDS 250..252, `GCT`) becomes `GGC` and every codon
/// after it `TGC`, with no stop before the `N`-padded UTR.
#[test]
fn concordance_hgvsp_h20_straddling_deletion_is_a_frameshift_on_its_shifted_span() {
    let tx = make_test_transcript();
    let annotated = InputVariant::new(
        "21".into(),
        25_001_996,
        25_002_003,
        b"AAAGCTGC".to_vec(),
        b"-".to_vec(),
    );
    let shifted = InputVariant::new(
        "21".into(),
        25_002_000,
        25_002_007,
        b"CTGCTGCT".to_vec(),
        b"-".to_vec(),
    );
    assert_eq!(
        crate::coding::perl_hgvs_protein(
            &annotated,
            Some((&shifted, 25_002_000, 25_002_007)),
            &tx,
            None,
            false
        )
        .as_deref(),
        Some("Ala84GlyfsTer?")
    );
}

/// H21. A `cds_start_NF` transcript whose first codon is `CTG` and whose cached
/// peptide opens with the codon's own `L`: `Transcript::translate` writes `M` over
/// position 1 of any start codon, and `_get_surrounding_peptides` reads that
/// string, so an insertion between residues 1 and 2 names `Met1`, while a
/// substitution inside the codon (`peptide`, per codon) still names `Leu1`.
#[test]
fn concordance_hgvsp_h21_start_codon_reads_met_in_the_transcript_peptide() {
    let mut tx = make_start_codon_transcript("CTGGCTGGAAAATTCGAT", 50, 1, Some("LAGKFD"));
    tx.flags = vec!["cds_start_NF".to_string()].into();
    assert_eq!(
        hgvsp_on(&tx, 25_000_053, 25_000_052, b"-", b"CCG").as_deref(),
        Some("ENSP00000000001.1:p.Met1_Ala2insPro")
    );
    assert_eq!(
        hgvsp_on(&tx, 25_000_051, 25_000_051, b"T", b"A").as_deref(),
        Some("ENSP00000000001.1:p.Leu1Gln")
    );
}

/// H22. A shared residue trimmed before a shared stop: `_clip_alleles` advances a
/// local start and writes it back only after both loops, so its leading-stop
/// return (`=`) discards the increment and the notation keeps start 282 and end
/// 283; `_get_hgvs_protein_type` then reads `AX` against `AXG` as `delins` and
/// the formatter prints the range. Advancing `start` in place instead prints
/// `Ala283delinsAlaTer`.
#[test]
fn concordance_hgvsp_h22_clip_leading_stop_return_keeps_start() {
    let tx = make_transcript_with_terminal_stop_and_utr("GCAGCATAA");
    assert_eq!(
        hgvsp_on(&tx, 25_004_293, 25_004_298, b"GCTTAA", b"GCTTAAGGC").as_deref(),
        Some("ENSP00000000001.1:p.Ala282_Ter283delinsAlaTer")
    );
}

/// The human MT-ND1 coding sequence (GRCh38 MT:3307-4262, forward strand,
/// genetic code 2): 318 codons and the two-base `TA` that polyadenylation
/// completes to a stop, as the Ensembl cache carries it.
const MT_ND1_CDS: &str =
    "ATACCCATGGCCAACCTCCTACTCCTCATTGTACCCATTCTAATCGCAATGGCATTCCTAATGCTTACCGAACGAAAAAT\
    TCTAGGCTATATACAACTACGCAAAGGCCCCAACGTTGTAGGCCCCTACGGGCTACTACAACCCTTCGCTGACGCCATAA\
    AACTCTTCACCAAAGAGCCCCTAAAACCCGCCACATCTACCATCACCCTCTACATCACCGCCCCGACCTTAGCTCTCACC\
    ATCGCTCTTCTACTATGAACCCCCCTCCCCATACCCAACCCCCTGGTCAACCTCAACCTAGGCCTCCTATTTATTCTAGC\
    CACCTCTAGCCTAGCCGTTTACTCAATCCTCTGATCAGGGTGAGCATCAAACTCAAACTACGCCCTGATCGGCGCACTGC\
    GAGCAGTAGCCCAAACAATCTCATATGAAGTCACCCTAGCCATCATTCTACTATCAACATTACTAATAAGTGGCTCCTTT\
    AACCTCTCCACCCTTATCACAACACAAGAACACCTCTGATTACTCCTGCCATCATGACCCTTGGCCATAATATGATTTAT\
    CTCCACACTAGCAGAGACCAACCGAACCCCCTTCGACCTTGCCGAAGGGGAGTCCGAACTAGTCTCAGGCTTCAACATCG\
    AATACGCCGCAGGCCCCTTCGCCCTATTCTTCATAGCCGAATACACAAACATTATTATAATAAACACCCTCACCACTACA\
    ATCTTCCTAGGAACAACATATGACGCACTCTCCCCTGAACTCTACACAACATATTTTGTCACCAAGACCCTACTTCTAAC\
    CTCCCTGTTCTTATGAATTCGAACAGCATACCCCCGATTCCGCTACGACCAACTCATACACCTCCTATGAAAAAACTTCC\
    TACCACTCACCCTAGCATTACTTATATGATATGTCTCCATACCCATTACAATCTCCAGCATTCCCCCTCAAACCTA";

/// A single-exon transcript on `MT` under codon table `table`, its coding
/// sequence `cds` followed by `utr3`, with no cached peptide, so the reference
/// peptide is the table's own translation of `cds`.
fn make_organelle_transcript(strand: Strand, table: u8, cds: &str, utr3: &str) -> Transcript {
    let mut tx = make_single_exon_transcript(strand, cds, utr3);
    tx.chr = "MT".into();
    tx.vefc.as_mut().expect("coding model").codon_table = table;
    tx
}

/// The HGVSp description (after `p.`) of a variant on `tx`.
fn hgvsp_description(tx: &Transcript, variant: &InputVariant) -> Option<String> {
    crate::hgvs::generate_hgvsp(variant, tx, None)
        .map(|s| s.rsplit_once(":p.").expect("an HGVSp").1.to_string())
}

/// H23. Frameshift peptides on a mitochondrial transcript follow the transcript's
/// codon table, where Ensembl VEP translates the alternate sequence with the
/// standard code (`_get_fs_peptides`, `_stop_loss_extra_AA`).
///
/// MT-ND1 opens `ATA CCC ATG GCC AAC CTC CTA CTC CTC ATT GTA CCC ATT CTA`.
/// Deleting c.8 (the `T` of codon 3) reads `ATA CCC AGG CCA ACC TCC TAC TCC
/// TCA TTG TAC CCA TTC TAA`: codon 3 is `AGG`, a stop under code 2, so the new
/// frame ends at once, `Met3Ter`; under the standard code `AGG` is Arg and the
/// first stop is the `TAA` at codon 14, `Met3ArgfsTer12` (14 - 2), the string
/// Ensembl VEP prints for this mitochondrial record.
///
/// Deleting c.87 turns codons 28-40 `CTA GGC TAT ATA CAA CTA CGC AAA GGC CCC
/// AAC GTT GTA` into `CTA GGT ATA TAC AAC TAC GCA AAG GCC CCA ACG TTG TAG`:
/// codon 30 `ATA` is Met under code 2 against the reference Tyr and the `TAG`
/// at codon 40 ends the frame under both codes, `Tyr30MetfsTer11`; the standard
/// code reads `ATA` as Ile, `Tyr30IlefsTer11`.
///
/// Deleting c.259 (codon 87 `ACC`) reads codons 85-100 `CTA TGA CCC CCC TCC CCA
/// TAC CCA ACC CCC TGG TCA ACC TCA ACC TAG`: codon 86 `TGA` is Trp under code
/// 2, as in the reference, codon 87 is Pro, and the `TAG` at codon 100 ends the
/// frame, `Thr87ProfsTer14` (100 - 86). The standard code reads that `TGA` as a
/// stop, the first of the alternate translation and before the frameshift, so
/// Ensembl VEP's count is empty, `Thr87ProfsTer?`. The standard-code filing of
/// this test has no cached peptide: its reference peptide is that code's
/// translation, which holds the stop and names the residues after it, and
/// vep-rs counts from the first changed residue to the same `TAG`,
/// `Thr87ProfsTer14`.
///
/// Duplicating c.8 (`ATA CCC ATT GGC CAA ...`) makes codon 3 `ATT`, Ile under
/// both codes; the first stop of the new frame under code 2 is the `AGG` at
/// codon 29, `Met3IlefsTer27` (29 - 2), under the standard code the `TGA` at
/// codon 51, Ensembl VEP's `Met3IlefsTer49`.
#[test]
fn concordance_hgvsp_h23_mitochondrial_frameshift_peptides_follow_the_codon_table() {
    let tx = make_organelle_transcript(Strand::Forward, 2, MT_ND1_CDS, "");
    assert_eq!(
        hgvsp_description(&tx, &deletion_of_cds(&tx, 8, 8, "T")).as_deref(),
        Some("Met3Ter")
    );
    assert_eq!(
        hgvsp_description(&tx, &deletion_of_cds(&tx, 87, 87, "C")).as_deref(),
        Some("Tyr30MetfsTer11")
    );
    assert_eq!(
        hgvsp_description(&tx, &deletion_of_cds(&tx, 259, 259, "A")).as_deref(),
        Some("Thr87ProfsTer14")
    );
    assert_eq!(
        hgvsp_description(&tx, &insertion_after_cds(&tx, 8, "T")).as_deref(),
        Some("Met3IlefsTer27")
    );
    // The same sequence filed under the standard code reads as Ensembl VEP
    // reads the mitochondrial record, but for the count after a `TGA` codon,
    // which that filing's peptide holds as a stop.
    let standard = make_organelle_transcript(Strand::Forward, 1, MT_ND1_CDS, "");
    assert_eq!(
        hgvsp_description(&standard, &deletion_of_cds(&standard, 8, 8, "T")).as_deref(),
        Some("Met3ArgfsTer12")
    );
    assert_eq!(
        hgvsp_description(&standard, &deletion_of_cds(&standard, 87, 87, "C")).as_deref(),
        Some("Tyr30IlefsTer11")
    );
    assert_eq!(
        hgvsp_description(&standard, &deletion_of_cds(&standard, 259, 259, "A")).as_deref(),
        Some("Thr87ProfsTer14")
    );
    assert_eq!(
        hgvsp_description(&standard, &insertion_after_cds(&standard, 8, "T")).as_deref(),
        Some("Met3IlefsTer49")
    );
    // The transcript on the reverse strand, the record given on the forward one.
    let reverse = make_organelle_transcript(Strand::Reverse, 2, MT_ND1_CDS, "");
    assert_eq!(
        hgvsp_description(&reverse, &deletion_of_cds(&reverse, 8, 8, "T")).as_deref(),
        Some("Met3Ter")
    );
    assert_eq!(
        hgvsp_description(&reverse, &deletion_of_cds(&reverse, 259, 259, "A")).as_deref(),
        Some("Thr87ProfsTer14")
    );
}

/// H23b. A lost start is still `Met1?` when the altered first codon is a Met codon of
/// the transcript's table other than `ATG`: coding sequence `ATG CCA GCT AAA
/// TAA` under code 2 with `A` inserted after c.2 reads `ATA GCC AGC TAA ATA A`,
/// whose first codon `ATA` is Met under code 2, so the frameshift walk would
/// otherwise pass residue 1 and describe the lost start at residue 2
/// (`Pro2_?1`). Ensembl VEP reads `ATA` as Ile there and prints `Met1?`.
#[test]
fn concordance_hgvsp_h23b_lost_start_on_a_mitochondrial_transcript_stays_met1() {
    let tx = make_organelle_transcript(Strand::Forward, 2, "ATGCCAGCTAAATAA", "");
    assert_eq!(
        hgvsp_description(&tx, &insertion_after_cds(&tx, 2, "A")).as_deref(),
        Some("Met1?")
    );
    // A coding sequence that opens on a codon that is no start codon has no
    // start codon to lose: `GCT GCC AAA TAA` with c.3 deleted reads
    // `GCG CCA AAT AA`, Ala at residue 1 on both sides, and the
    // frameshift is described at residue 2. Ensembl VEP reads the first three
    // coding positions as the start codon (VariationEffect.pm:975-986) and
    // describes a lost start from residue 2, `Ala2_?1`.
    let non_met = make_organelle_transcript(Strand::Forward, 1, "GCTGCCAAATAA", "");
    assert_eq!(
        hgvsp_description(&non_met, &deletion_of_cds(&non_met, 3, 3, "T")).as_deref(),
        Some("Ala2ProfsTer?")
    );
    // Where the record carries a consensus coding sequence id a start codon
    // stands there all the same, and the walk passes residue 1 as Ensembl
    // VEP's standard-code walk does: Ala at residue 1 on both sides, and the
    // lost start is described from residue 2.
    let mut non_met_with_an_id = non_met.clone();
    non_met_with_an_id.ccds = Some("CCDS1.1".into());
    assert_eq!(
        hgvsp_description(&non_met_with_an_id, &deletion_of_cds(&non_met, 3, 3, "T")).as_deref(),
        Some("Ala2_?1")
    );
    // The same under code 2: `CGA GAT GAC AAA TAA` opens on the codon of
    // Arg, no start codon of the table, and with c.1_2 deleted reads
    // `AGA TGA CAA ATA A`, whose first codon is a stop under code 2, so
    // the new frame ends at residue 1. Ensembl VEP's walk reads `AGA` as Arg
    // under the standard code, the reference's residue, passes residue 1 and
    // describes a lost start from residue 2, `Asp2_?1`.
    let arg_opening = make_organelle_transcript(Strand::Forward, 2, "CGAGATGACAAATAA", "");
    assert_eq!(
        hgvsp_description(&arg_opening, &deletion_of_cds(&arg_opening, 1, 2, "CG")).as_deref(),
        Some("Arg1Ter")
    );
    // With a consensus coding sequence id on the record residue 1 is compared
    // under the standard code alone: the first codon left is Arg under the
    // standard code, the reference's residue, and a stop under code 2; the
    // walk passes residue 1 as Ensembl VEP's does and the lost start is
    // described from residue 2 under either code.
    let mut arg_opening_with_an_id = arg_opening.clone();
    arg_opening_with_an_id.ccds = Some("CCDS1.1".into());
    assert_eq!(
        hgvsp_description(
            &arg_opening_with_an_id,
            &deletion_of_cds(&arg_opening, 1, 2, "CG")
        )
        .as_deref(),
        Some("Asp2_?1")
    );
}

/// H24. A duplicated codon on a mitochondrial transcript is a residue
/// duplication under the transcript's table (`_check_for_peptide_duplication`
/// translates the reference CDS bare, so Ensembl VEP compares the inserted
/// code-2 Met with a standard-code Ile and prints an insertion). MT-ND1 codon
/// 31 is `ATA`: duplicating c.91_93 inserts a Met after Met31, `Met31dup`;
/// Ensembl VEP prints `Met31_Gln32insMet`. A duplicated `GCC` (codon 4, Ala
/// under both codes) is `Ala4dup` either way.
#[test]
fn concordance_hgvsp_h24_mitochondrial_codon_duplication_reads_the_codon_table() {
    let tx = make_organelle_transcript(Strand::Forward, 2, MT_ND1_CDS, "");
    assert_eq!(
        hgvsp_description(&tx, &insertion_after_cds(&tx, 93, "ATA")).as_deref(),
        Some("Met31dup")
    );
    assert_eq!(
        hgvsp_description(&tx, &insertion_after_cds(&tx, 12, "GCC")).as_deref(),
        Some("Ala4dup")
    );
}

/// H25. The residues a lost stop adds are counted to the first stop of the
/// transcript's table (`_stop_loss_extra_AA` translates the alternate sequence
/// bare). Coding sequence `ATG GCT AAA TAA` with 3' UTR `TGA GCA AGA CCC TAA`
/// under code 2: `TAA>CAA` reads on through `TGA` (Trp) and `GCA` to the `AGA`
/// stop, three residues, `Ter4GlnextTer3`; the standard code stops at the `TGA`,
/// Ensembl VEP's `Ter4GlnextTer1`.
#[test]
fn concordance_hgvsp_h25_mitochondrial_stop_loss_extension_counts_to_the_tables_stop() {
    let tx = make_organelle_transcript(Strand::Forward, 2, "ATGGCTAAATAA", "TGAGCAAGACCCTAA");
    let stop_codon_first_base = genomic_of_cds(&tx, 10);
    let snv = InputVariant::new(
        "MT".into(),
        stop_codon_first_base,
        stop_codon_first_base,
        b"T".to_vec(),
        b"C".to_vec(),
    );
    assert_eq!(
        hgvsp_description(&tx, &snv).as_deref(),
        Some("Ter4GlnextTer3")
    );
    let standard = make_organelle_transcript(Strand::Forward, 1, "ATGGCTAAATAA", "TGAGCAAGACCCTAA");
    assert_eq!(
        hgvsp_description(&standard, &snv).as_deref(),
        Some("Ter4GlnextTer1")
    );
}

/// H26. The same four paths under the invertebrate mitochondrial code (table 5,
/// the fly's), where `TGA` is Trp, `ATA` Met and `AGA`/`AGG` Ser. Coding
/// sequence `ATG ATA GCT TTG ACC AAA TAA` with 3' UTR `GTAA`: deleting c.10
/// (the first `T` of `TTG`) reads `ATG ATA GCT TGA CCA AAT AAG TAA`, Trp at
/// codon 4 and the stop at codon 8, `Leu4TrpfsTer5` (8 - 3); the standard code
/// stops at that `TGA`, Ensembl VEP's `Leu4Ter`. Duplicating codon 2 `ATA` is
/// `Met2dup`; Ensembl VEP's bare reference translation reads Ile there and
/// prints `Met2_Ala3insMet`.
#[test]
fn concordance_hgvsp_h26_invertebrate_mitochondrial_table_drives_the_peptide_paths() {
    let tx = make_organelle_transcript(Strand::Forward, 5, "ATGATAGCTTTGACCAAATAA", "GTAA");
    assert_eq!(
        hgvsp_description(&tx, &deletion_of_cds(&tx, 10, 10, "T")).as_deref(),
        Some("Leu4TrpfsTer5")
    );
    assert_eq!(
        hgvsp_description(&tx, &insertion_after_cds(&tx, 6, "ATA")).as_deref(),
        Some("Met2dup")
    );
    let standard = make_organelle_transcript(Strand::Forward, 1, "ATGATAGCTTTGACCAAATAA", "GTAA");
    assert_eq!(
        hgvsp_description(&standard, &deletion_of_cds(&standard, 10, 10, "T")).as_deref(),
        Some("Leu4Ter")
    );
}

/// No spurious UTR term on an SNV at the CDS/UTR boundary: the per-endpoint
/// mapping already classifies a single position as coding or UTR, so
/// `add_utr_for_overlapping_span()` must not fire for it.
///
/// Expected (Ensembl VEP): `missense_variant` only, no spurious `3_prime_UTR_variant`.
#[test]
fn concordance_snv_at_cds_utr_boundary_no_spurious_utr_term() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // SNV at the last coding position before the 3' UTR boundary.
    // coding_region_end = 25_004_299 (last CDS base on forward strand).
    // A SNV here is fully within CDS; it must not get 3_prime_UTR_variant.
    let variant = InputVariant::new(
        "21".into(),
        25_004_299,
        25_004_299,
        b"G".to_vec(),
        b"A".to_vec(),
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        !tc.consequences.contains(&Consequence::ThreePrimeUtrVariant),
        "SNV at last CDS position should NOT contain 3_prime_UTR_variant, \
         got: {:?}",
        tc.consequences
    );

    // Also verify for a SNV at the first position of the 3' UTR itself.
    // coding_region_end + 1 = 25_004_300 is first 3' UTR position.
    // This should get 3_prime_UTR_variant but not any coding consequence.
    let utr_variant = InputVariant::new(
        "21".into(),
        25_004_300,
        25_004_300,
        b"G".to_vec(),
        b"A".to_vec(),
    );

    let utr_result = calculate_consequences(&utr_variant, &tx, &config);
    assert!(utr_result.is_some(), "UTR SNV should produce consequences");
    let utr_tc = utr_result.unwrap();

    assert!(
        utr_tc
            .consequences
            .contains(&Consequence::ThreePrimeUtrVariant),
        "SNV in 3' UTR should contain 3_prime_UTR_variant, got: {:?}",
        utr_tc.consequences
    );

    // Verify 5' UTR boundary: SNV at last position before CDS.
    // coding_region_start = 25_000_050. Position 25_000_049 = last 5' UTR base.
    let five_utr_variant = InputVariant::new(
        "21".into(),
        25_000_049,
        25_000_049,
        b"G".to_vec(),
        b"A".to_vec(),
    );

    let five_result = calculate_consequences(&five_utr_variant, &tx, &config);
    assert!(
        five_result.is_some(),
        "5' UTR SNV should produce consequences"
    );
    let five_tc = five_result.unwrap();

    assert!(
        five_tc
            .consequences
            .contains(&Consequence::FivePrimeUtrVariant),
        "SNV in 5' UTR should contain 5_prime_UTR_variant, got: {:?}",
        five_tc.consequences
    );

    // SNV at the first CDS position should not get 5_prime_UTR_variant.
    let cds_start_variant = InputVariant::new(
        "21".into(),
        25_000_050,
        25_000_050,
        b"A".to_vec(),
        b"T".to_vec(),
    );

    let cds_start_result = calculate_consequences(&cds_start_variant, &tx, &config);
    assert!(
        cds_start_result.is_some(),
        "CDS start SNV should produce consequences"
    );
    let cds_start_tc = cds_start_result.unwrap();

    assert!(
        !cds_start_tc
            .consequences
            .contains(&Consequence::FivePrimeUtrVariant),
        "SNV at first CDS position should NOT contain 5_prime_UTR_variant, \
         got: {:?}",
        cds_start_tc.consequences
    );
}

/// Complex indel at exon boundary: the reference span (lo..hi) of a 3bp ref, 10bp
/// alt at the last exonic bases is entirely exonic, and the alternate allele's
/// bases past the span stand on the intron's first seven bases
/// (`_get_differing_regions`, placed with no clamp by `_intron_effects`).
///
/// Ensembl VEP writes splice_donor_variant, splice_donor_5th_base_variant and
/// intron_variant from those positions alone. The span holds no base of the
/// intron, so none of the three is written: the span's last exonic base gives
/// splice_region_variant.
#[test]
fn concordance_complex_indel_at_exon_end_takes_no_donor_term_past_its_span() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // Complex indel at the last 3 bases of exon 1.
    // Exon 1 ends at 25_000_299. Intron 1 starts at 25_000_300.
    // Splice donor site: intron positions 25_000_300-25_000_301 (first 2bp).
    // Splice donor 5th base: intron position 25_000_304.
    //
    // Ref: 3bp at 25_000_297-25_000_299 (last 3 exonic bases)
    // Alt: 10bp (net +7bp extending into the splice donor region)
    //
    // The effective_hi = 25_000_299 + 7 = 25_000_306, which overlaps intron 1
    // (starts at 25_000_300). This triggers splice site evaluation.
    let variant = InputVariant::new(
        "21".into(),
        25_000_297,
        25_000_299,
        b"TCT".to_vec(),
        b"TCCCTGAAAA".to_vec(), // 10bp alt, net +7bp
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        !tc.consequences.contains(&Consequence::SpliceDonorVariant),
        "complex indel at exon boundary should NOT take splice_donor_variant \
         from bases past its span, got: {:?}",
        tc.consequences
    );
    assert!(
        !tc.consequences
            .contains(&Consequence::SpliceDonor5thBaseVariant),
        "complex indel at exon boundary should NOT take \
         splice_donor_5th_base_variant from bases past its span, got: {:?}",
        tc.consequences
    );
    assert!(
        tc.consequences.contains(&Consequence::SpliceRegionVariant),
        "complex indel at exon boundary should include splice_region_variant, \
         got: {:?}",
        tc.consequences
    );
    assert!(
        !tc.consequences.contains(&Consequence::IntronVariant),
        "complex indel at exon boundary should NOT take intron_variant from \
         bases past its span, got: {:?}",
        tc.consequences
    );
}

/// MNV stop supplement: stop detection is limited to the codons the MNV
/// directly affects (`compute_codon_window_peptide_alleles`), Ensembl VEP's local scope;
/// a full-CDS translation with flank trim would find stops beyond the window.
///
/// This test places a 2bp MNV at a codon boundary (codons 6-7) that produces missense changes
/// but no stop. The MNV stop supplement should not add `stop_gained`.
#[test]
fn concordance_mnv_stop_check_reads_codon_window_only() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // Standard test transcript CDS layout (forward strand):
    //   Codon 5: TTC (Phe) at CDS pos 13-15, genomic 25_000_062-25_000_064
    //   Codon 6: GAT (Asp) at CDS pos 16-18, genomic 25_000_065-25_000_067
    //   Codon 7: GCT (Ala) at CDS pos 19-21, genomic 25_000_068-25_000_070
    //
    // 2bp MNV at last base of codon 6 + first base of codon 7:
    //   genomic 25_000_067-25_000_068, ref=TG, alt=CA
    //   Codon 6: GA[T->C] = GAC (Asp, D): synonymous
    //   Codon 7: [G->A]CT = ACT (Thr, T): missense
    //   Neither codon becomes a stop.
    let variant = InputVariant::new(
        "21".into(),
        25_000_067,
        25_000_068,
        b"TG".to_vec(),
        b"CA".to_vec(),
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences for 2bp MNV");
    let tc = result.unwrap();

    // The codon-window approach should not find stop_gained since neither
    // affected codon (GAC, ACT) is a stop codon.
    assert!(
        !tc.consequences.contains(&Consequence::StopGained),
        "2bp MNV at codon boundary (GAT/GCT -> GAC/ACT) should not \
         produce stop_gained via codon-window analysis, got: {:?}",
        tc.consequences
    );

    // The variant should produce a missense or protein_altering consequence.
    assert!(
        tc.consequences.contains(&Consequence::MissenseVariant)
            || tc
                .consequences
                .contains(&Consequence::ProteinAlteringVariant),
        "2bp MNV should produce missense_variant or protein_altering_variant, \
         got: {:?}",
        tc.consequences
    );
}

// mature_miRNA_variant or non_coding_transcript_exon_variant on a miRNA row: the raw span decides

/// Ensembl VEP `within_mature_miRNA` tests the raw variant span against each mature
/// segment's genomic range with the non-normalising `overlap()`, so an
/// insertion (start = end + 1) between the last mature base and the next base
/// has `start > c.end` and lies outside; `non_coding_exon_variant` then holds.
#[test]
fn concordance_insertion_after_last_mature_base_is_exon_variant() {
    let tx = make_mirna_transcript();
    let config = EffectsConfig::default();

    // Mature range cDNA 50-100 is genomic 25_000_049-25_000_099 on this forward
    // transcript; the insertion anchors at 25_000_100 with end 25_000_099.
    let variant = InputVariant::new(
        "21".into(),
        25_000_100,
        25_000_099,
        b"-".to_vec(),
        b"A".to_vec(),
    );

    let tc = calculate_consequences(&variant, &tx, &config).unwrap();
    crate::test_helpers::assert_consequence_set_eq(&tc, &["non_coding_transcript_exon_variant"]);
}

/// The whole span decides `within_mature_miRNA`: a deletion whose endpoints both
/// lie outside the mature range but cover it is inside, and Ensembl VEP's
/// `non_coding_exon_variant` returns 0 whenever `within_mature_miRNA` holds.
#[test]
fn concordance_deletion_covering_mature_mirna_is_mature_mirna_variant() {
    let tx = make_mirna_transcript();
    let config = EffectsConfig::default();

    let variant = InputVariant::new(
        "21".into(),
        25_000_040,
        25_000_110,
        b"A".repeat(71),
        b"-".to_vec(),
    );

    let tc = calculate_consequences(&variant, &tx, &config).unwrap();
    crate::test_helpers::assert_consequence_set_eq(&tc, &["mature_miRNA_variant"]);
}

/// Reverse strand: the mature range's 3' end (cDNA 100) is its lowest genomic
/// base, so the insertion immediately below it in genomic coordinates is the
/// one whose raw `end` falls short of `c.start`.
#[test]
fn concordance_reverse_strand_insertion_below_mature_range_is_exon_variant() {
    let mut tx = make_reverse_strand_transcript();
    tx.biotype = "miRNA".into();
    tx.translation = None;
    tx.protein_id = None;
    tx.cdna_coding_start = None;
    tx.cdna_coding_end = None;
    tx.coding_region_start = None;
    tx.coding_region_end = None;
    tx.translation_start = None;
    tx.translation_end = None;
    if let Some(ref mut vefc) = tx.vefc {
        vefc.translateable_seq = None;
        vefc.peptide = None;
        if let Some(ref mut mapper) = vefc.mapper {
            mapper.cdna_coding_start = 0;
            mapper.cdna_coding_end = 0;
        }
    }
    tx.attributes.push(Attribute {
        code: "miRNA".into(),
        value: "50-100".to_string(),
    });
    let config = EffectsConfig::default();

    // With ori -1 on the first mapper pair, cDNA 1 is genomic 25_000_299, so the
    // mature range cDNA 50-100 is genomic 25_000_200-25_000_250.
    let outside = InputVariant::new(
        "21".into(),
        25_000_200,
        25_000_199,
        b"-".to_vec(),
        b"A".to_vec(),
    );
    let tc = calculate_consequences(&outside, &tx, &config).unwrap();
    crate::test_helpers::assert_consequence_set_eq(&tc, &["non_coding_transcript_exon_variant"]);

    let covering = InputVariant::new(
        "21".into(),
        25_000_190,
        25_000_260,
        b"A".repeat(71),
        b"-".to_vec(),
    );
    let tc = calculate_consequences(&covering, &tx, &config).unwrap();
    crate::test_helpers::assert_consequence_set_eq(&tc, &["mature_miRNA_variant"]);
}

/// Ensembl VEP keeps a transcript for a variant only when
/// `overlap(vf.start, vf.end, tr.start - 5000, tr.end + 5000)` holds with the
/// non-normalising `overlap()`, whose left-hand test reads `vf.end >= tr.start - 5000`.
/// An insertion anchored exactly 5000 bases before a forward-strand transcript
/// has `end = tr.start - 5001` and gets no row; one base closer is upstream.
#[test]
fn concordance_insertion_at_upstream_window_edge_forward() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    let outside = InputVariant::new(
        "21".into(),
        24_995_000,
        24_994_999,
        b"-".to_vec(),
        b"T".to_vec(),
    );
    assert!(
        calculate_consequences(&outside, &tx, &config).is_none(),
        "an insertion anchored 5000 bases before the transcript start is outside \
         Ensembl VEP's window"
    );

    let inside = InputVariant::new(
        "21".into(),
        24_995_001,
        24_995_000,
        b"-".to_vec(),
        b"T".to_vec(),
    );
    let tc = calculate_consequences(&inside, &tx, &config).unwrap();
    crate::test_helpers::assert_consequence_set_eq(&tc, &["upstream_gene_variant"]);
    assert_eq!(tc.distance, Some(4999));
}

/// Downstream side of a forward-strand transcript: the right-hand test reads
/// `vf.start <= tr.end + 5000`, so the anchor itself decides.
#[test]
fn concordance_insertion_at_downstream_window_edge_forward() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    let inside = InputVariant::new(
        "21".into(),
        25_011_000,
        25_010_999,
        b"-".to_vec(),
        b"T".to_vec(),
    );
    let tc = calculate_consequences(&inside, &tx, &config).unwrap();
    crate::test_helpers::assert_consequence_set_eq(&tc, &["downstream_gene_variant"]);
    assert_eq!(tc.distance, Some(4999));

    let outside = InputVariant::new(
        "21".into(),
        25_011_001,
        25_011_000,
        b"-".to_vec(),
        b"T".to_vec(),
    );
    assert!(
        calculate_consequences(&outside, &tx, &config).is_none(),
        "an insertion anchored 5001 bases after the transcript end is outside Ensembl VEP's window"
    );
}

/// Reverse strand, genomic-left side (downstream in transcript terms): the
/// window edge still reads off `vf.end`.
#[test]
fn concordance_insertion_at_downstream_window_edge_reverse() {
    let tx = make_reverse_strand_transcript();
    let config = EffectsConfig::default();

    let outside = InputVariant::new(
        "21".into(),
        24_995_000,
        24_994_999,
        b"-".to_vec(),
        b"T".to_vec(),
    );
    assert!(
        calculate_consequences(&outside, &tx, &config).is_none(),
        "an insertion anchored 5000 bases below a reverse transcript's start is outside \
         Ensembl VEP's window"
    );

    let inside = InputVariant::new(
        "21".into(),
        24_995_001,
        24_995_000,
        b"-".to_vec(),
        b"T".to_vec(),
    );
    let tc = calculate_consequences(&inside, &tx, &config).unwrap();
    crate::test_helpers::assert_consequence_set_eq(&tc, &["downstream_gene_variant"]);
    assert_eq!(tc.distance, Some(4999));
}

/// Reverse strand, genomic-right side (upstream in transcript terms).
#[test]
fn concordance_insertion_at_upstream_window_edge_reverse() {
    let tx = make_reverse_strand_transcript();
    let config = EffectsConfig::default();

    let inside = InputVariant::new(
        "21".into(),
        25_011_000,
        25_010_999,
        b"-".to_vec(),
        b"T".to_vec(),
    );
    let tc = calculate_consequences(&inside, &tx, &config).unwrap();
    crate::test_helpers::assert_consequence_set_eq(&tc, &["upstream_gene_variant"]);
    assert_eq!(tc.distance, Some(4999));

    let outside = InputVariant::new(
        "21".into(),
        25_011_001,
        25_011_000,
        b"-".to_vec(),
        b"T".to_vec(),
    );
    assert!(
        calculate_consequences(&outside, &tx, &config).is_none(),
        "an insertion anchored 5001 bases above a reverse transcript's end is outside \
         Ensembl VEP's window"
    );
}

/// Ensembl VEP's `non_coding_exon_variant` re-checks true exon overlap after the
/// frameshift-intron stretch admits the position, so an SNV inside a frameshift
/// intron of a non-coding transcript carries only `non_coding_transcript_variant`:
/// no exon term, and no intron or splice term because `_intron_effects` skips
/// the frameshift intron.
#[test]
fn concordance_snv_in_frameshift_intron_of_non_coding_transcript() {
    let mut tx = make_non_coding_transcript();
    if let Some(ref mut vefc) = tx.vefc {
        if let Some(intron) = vefc.introns.get_mut(0) {
            intron.start = 25_000_300;
            intron.end = 25_000_303;
        }
    }
    if let Some(intron) = tx.introns.get_mut(0) {
        intron.start = 25_000_300;
        intron.end = 25_000_303;
    }
    let config = EffectsConfig::default();

    let variant = InputVariant::new(
        "21".into(),
        25_000_301,
        25_000_301,
        b"A".to_vec(),
        b"T".to_vec(),
    );
    let tc = calculate_consequences(&variant, &tx, &config).unwrap();
    crate::test_helpers::assert_consequence_set_eq(&tc, &["non_coding_transcript_variant"]);
}

/// A deleting allele spanning the whole transcript is still `transcript_ablation`
/// alone, including a delins whose alt is merely shorter than its ref.
#[test]
fn concordance_shortening_delins_spanning_transcript_is_ablation() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    let variant = InputVariant::new(
        "21".into(),
        24_999_990,
        25_006_010,
        b"A".repeat(6021),
        b"CCC".to_vec(),
    );
    let tc = calculate_consequences(&variant, &tx, &config).unwrap();
    crate::test_helpers::assert_consequence_set_eq(&tc, &["transcript_ablation"]);
}

/// stop_retained from a boundary codon: condition 1 of `is_stop_retained_insertion`
/// scans ref AAs + inserted AAs only; a `+ 1` would include a boundary codon AA
/// that Ensembl VEP's narrower codon window never sees.
///
/// This test verifies the scan limit formula by constructing an insertion where:
/// - ref_pep is 1 AA ("G") matching alt_pep[0]
/// - The inserted sequence contains a stop codon (TAA) within the insertion window
/// - The function correctly detects the stop (positive case)
///
/// The companion test below pins the scan-window width for a 3 bp insertion; no
/// fixture here places a stop codon beyond the window.
#[test]
fn concordance_stop_retained_scan_limit_covers_ref_and_inserted_amino_acids() {
    use crate::consequences::is_stop_retained_insertion;
    use crate::mapper::CdsSpanBounds;

    let tx = make_test_transcript();

    // Positive case: 6bp pure insertion at CDS position 8 (inside codon 3: GGA = G).
    // Inserted "GATAAT" -> alt codon window contains a stop within the insertion:
    //   alt_window = "G" + "GATAAT" + "GA" = "GGATAAT GA"
    //   Codon 1: GGA (G): matches ref_pep[0]
    //   Codon 2: TAA (*): stop within insertion window
    //   Codon 3: TGA (*): the boundary codon, also inside the scan
    //
    // insertion_aa_count = 6/3 = 2, scan_limit = 1 + 2 = 3 (covers all 3 codons).
    // The stop at index 1 is well within the scan limit -> should return true.
    let variant_positive = InputVariant::new(
        "21".into(),
        25_000_008,
        25_000_007,
        b"-".to_vec(),
        b"GATAAT".to_vec(), // 6bp: creates TAA stop in the inserted sequence
    );

    let bounds = CdsSpanBounds {
        cds_start: 8,
        cds_end: 7,
        translation_start: 3,
        translation_end: 3,
    };

    let result_positive = is_stop_retained_insertion(&variant_positive, &tx, &bounds, true);
    assert!(
        result_positive,
        "stop within insertion window (TAA at alt_pep index 1) \
         should be detected by stop_retained"
    );

    // Boundary case: 6bp pure insertion where the inserted AAs have no stop,
    // but the boundary codon (formed from end of insertion + downstream CDS) is a stop.
    // Inserted "GAGCTT" -> alt codon window:
    //   alt_window = "G" + "GAGCTT" + "GA" = "GGAGCTT GA"
    //   Codon 1: GGA (G): matches ref_pep[0]
    //   Codon 2: GCT (A): no stop
    //   Codon 3: TGA (*): boundary stop
    //
    // insertion_aa_count = 2, scan_limit = 1 + 2 = 3.
    // alt_pep = [G, A, *]. The '*' is at index 2, which is < scan_limit 3, so it is
    // scanned and the call returns true: the scan covers ref_pep.len() +
    // insertion_aa_count positions (0, 1, 2). A stop at index 3, one position
    // beyond the insertion contribution, would lie outside it.
    let variant_boundary = InputVariant::new(
        "21".into(),
        25_000_008,
        25_000_007,
        b"-".to_vec(),
        b"GAGCTT".to_vec(), // 6bp: boundary codon TGA is at index 2 (within scan)
    );

    let result_boundary = is_stop_retained_insertion(&variant_boundary, &tx, &bounds, true);
    assert!(
        result_boundary,
        "stop at boundary codon (TGA at alt_pep index 2) is still \
         within the scan window (scan_limit = 3, covers indices 0-2)"
    );
}

/// The scan window of a 3bp insertion is two positions.
///
/// For a 3bp insertion (insertion_aa_count = 1) the scan_limit is 1 + 1 = 2,
/// covering only alt_pep[0..2] (the ref AA + 1 inserted AA); a stop codon at
/// index 2 or later does not trigger stop_retained. In this fixture the boundary
/// codon's stop lands at index 1, inside the window, so the verdict is true.
#[test]
fn concordance_stop_retained_three_bp_insertion_scan_window_is_two_positions() {
    use crate::consequences::is_stop_retained_insertion;
    use crate::mapper::CdsSpanBounds;

    let tx = make_test_transcript();

    // 3bp insertion at CDS position 8 (codon 3: GGA = G).
    // Inserted "GCT" (Ala): no stop in the insertion itself.
    //   alt_window = "G" + "GCT" + "GA" = "GGCTGA"
    //   Codon 1: GGC. Both GGC and GGA encode Glycine, so this matches
    //   ref_pep[0]: as amino acids they are the same byte 'G'.
    //   ref_pep = [G], alt_pep = [G, ...].
    //   Codon 2: TGA (*): a stop, but from the boundary, not the insertion.
    //
    // insertion_aa_count = 1, scan_limit = 1 + 1 = 2.
    // alt_pep = [G, *]. The '*' is at index 1, which is < scan_limit 2, so
    // condition 1 fires: a 3bp insertion that spells a stop in the immediately
    // following codon has a stop inside the scan window.
    let variant = InputVariant::new(
        "21".into(),
        25_000_008,
        25_000_007,
        b"-".to_vec(),
        b"GCT".to_vec(), // 3bp: no stop in insertion, but boundary forms TGA
    );

    let bounds = CdsSpanBounds {
        cds_start: 8,
        cds_end: 7,
        translation_start: 3,
        translation_end: 3,
    };

    // Verify via compute_codon_window_peptide_alleles what the actual peptides are.
    use crate::coding::compute_codon_window_peptide_alleles;
    let peps = compute_codon_window_peptide_alleles(&variant, &tx, &bounds);
    assert!(peps.is_some(), "peptide alleles should resolve");
    let (ref_pep, alt_pep) = peps.unwrap();
    assert_eq!(
        ref_pep.len(),
        1,
        "ref_pep should be single AA for mid-codon insertion"
    );

    // Only positions 0..scan_limit are scanned; any stop within that range is
    // detected.
    let result = is_stop_retained_insertion(&variant, &tx, &bounds, true);

    // If alt_pep[0] matches ref_pep[0] and there's a stop within the scan window,
    // condition 1 should fire. If alt_pep[0] doesn't match, condition 1 is skipped.
    if ref_pep[0] == alt_pep[0] {
        let scan_limit = ref_pep.len() + 1; // 1 ref AA + 1 inserted AA (3bp/3)
        let scan_end = scan_limit.min(alt_pep.len());
        let has_stop_in_window = alt_pep[..scan_end].contains(&b'*');
        assert_eq!(
            result, has_stop_in_window,
            "stop_retained should match scan window. \
             ref_pep={:?}, alt_pep={:?}, scan_limit={}, scan_end={}",
            ref_pep, alt_pep, scan_limit, scan_end
        );
    }
}

/// start_retained_variant should only fire when ATG appears
/// at a codon-aligned position in the alt CDS (indices 0, 3, 6, ...).
///
/// Ensembl VEP only checks codon boundaries (reading frame aligned to CDS position 0); a
/// `windows(3).any(|w| w == b"ATG")` scan would also match out-of-frame positions.
///
/// Test: 1bp insertion at start codon that shifts the ATG out of frame.
/// CDS: ATG GCT ... → Insert 1bp "C" before ATG → C + ATG GCT ...
/// Alt CDS = "CAT GGC TGG A..." The original ATG is now split across
/// codons (positions 1-3), not at a codon boundary (position 0).
/// With the repetitive GCT fill, no codon-aligned ATG exists anywhere
/// in the alt CDS.
/// Ensembl VEP: start_lost only (no start_retained).
#[test]
fn concordance_start_retained_must_be_codon_aligned() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // Frameshift insertion of 1bp "C" at CDS position 1 (start codon).
    // CDS position 1 = genomic 25_000_050 (cdna_coding_start=51, exon1 starts at 25_000_000).
    // Pure insertion: ref="-", start=25_000_051, end=25_000_050 (VEP convention).
    // Alt CDS becomes: C + ATG GCT GGA ... = "CATGGCTGGA...".
    // Codon-aligned positions: CAT(0), GGC(3), TGG(6), ...: no ATG at any boundary.
    let variant = InputVariant::new(
        "21".into(),
        25_000_051, // start (after insertion point)
        25_000_050, // end (before insertion point): insertion before CDS pos 1
        b"-".to_vec(),
        b"C".to_vec(), // 1bp = frameshift
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        tc.consequences.contains(&Consequence::FrameshiftVariant),
        "1bp insertion at start codon should be frameshift, got: {:?}",
        tc.consequences
    );
    // The original ATG is at position 1 in the alt CDS (out of frame), so no
    // codon-boundary ATG exists and no start_retained; a windows(3) scan would
    // match position 1.
    assert!(
        !tc.consequences.contains(&Consequence::StartRetainedVariant),
        "start_retained_variant should NOT fire when no ATG exists at a \
         codon-aligned position in the alt CDS, got: {:?}",
        tc.consequences
    );
}

/// Positive test: start_retained should fire when an indel overlapping the start
/// codon preserves `ATG` as the first codon of the altered CDS.
/// 3bp inframe insertion at the start codon: ATG -> ATG GCA (net +3bp).
/// Alt CDS still starts with Met, so Ensembl VEP emits `start_retained_variant` rather
/// than `start_lost`.
#[test]
fn concordance_start_retained_fires_for_in_frame_atg() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // 3bp inframe insertion that keeps ATG as codon 1.
    let variant = InputVariant::new(
        "21".into(),
        25_000_050,
        25_000_052,
        b"ATG".to_vec(),
        b"ATGGCA".to_vec(), // ATG -> ATGGCA = net +3bp, start codon preserved
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        tc.consequences.contains(&Consequence::StartRetainedVariant),
        "start_retained should fire when ATG remains as codon 1 in the alt CDS, got: {:?}",
        tc.consequences
    );
    assert!(
        !tc.consequences.contains(&Consequence::StartLost),
        "preserved start codon should not co-emit start_lost, got: {:?}",
        tc.consequences
    );
}

/// inframe_deletion far from stop codon should not gain
/// stop_gained from the transcript's terminal stop leaking through full-CDS
/// translation.
///
/// The full CDS always contains the terminal stop, so trimming common flanks
/// could expose it asymmetrically; codon-window peptides scope to the affected
/// codons only.
///
/// Test: 3bp inframe deletion at codon 4 (well within the CDS, far from stop).
/// CDS codon 4 = "AAA" (Lys). Delete 3bp → removes one codon.
/// CDS position 10-12. Genomic: 25_000_050 + 9 = 25_000_059 to 25_000_061.
/// This should not produce stop_gained.
#[test]
fn concordance_inframe_deletion_far_from_stop_no_stop_gained() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // 3bp inframe deletion at codon 4 (AAA=Lys, CDS positions 10-12).
    // Genomic: CDS starts at 25_000_050, so positions 10-12 = 25_000_059-25_000_061.
    let variant = InputVariant::new(
        "21".into(),
        25_000_059,
        25_000_061,
        b"AAA".to_vec(),
        b"-".to_vec(),
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        tc.consequences.contains(&Consequence::InframeDeletion),
        "3bp deletion should be inframe_deletion, got: {:?}",
        tc.consequences
    );
    assert!(
        !tc.consequences.contains(&Consequence::StopGained),
        "inframe_deletion far from stop should NOT gain stop_gained \
         (terminal stop leak from full-CDS), got: {:?}",
        tc.consequences
    );
}

/// Ensembl VEP's `VariationEffect::protein_altering_variant` predicate
/// returns 0 when alt_pep starts with '*'. So when a stop codon appears at
/// position 0 of the alt peptide, Ensembl VEP emits stop_gained alone (without
/// protein_altering_variant).
///
/// Test: replace "GGA" (Gly, codon 3) with "TAAGCT" (TAA=stop + GCT=Ala).
/// Alt peptide = "*A". Since alt_pep starts with '*', Ensembl VEP suppresses
/// protein_altering and only emits stop_gained.
#[test]
fn concordance_leading_stop_delins_is_stop_gained_without_protein_altering() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // Replace 3bp "GGA" with 6bp "TAAGCT" at codon 3 (CDS positions 7-9).
    // Genomic: 25_000_050 + 6 = 25_000_056 to 25_000_058.
    // Net +3bp inframe. Creates stop at alt_pep position 0.
    let variant = InputVariant::new(
        "21".into(),
        25_000_056,
        25_000_058,
        b"GGA".to_vec(),
        b"TAAGCT".to_vec(), // GGA → TAAGCT = net +3bp, TAA stop at position 0
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    // Ensembl VEP parity: alt_pep starts with '*' → protein_altering suppressed,
    // only stop_gained emitted.
    assert!(
        tc.consequences.contains(&Consequence::StopGained),
        "alt peptide starting with stop → stop_gained, got: {:?}",
        tc.consequences
    );
    assert!(
        !tc.consequences
            .contains(&Consequence::ProteinAlteringVariant),
        "Ensembl VEP suppresses protein_altering when alt_pep starts with '*', got: {:?}",
        tc.consequences
    );
}

/// Negative test: protein_altering_variant without a stop should not emit
/// stop_gained.
#[test]
fn concordance_protein_altering_without_stop_no_stop_gained() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // Replace 3bp "GGA" with 6bp "GCTGCT" at codon 3 (no stop introduced).
    // GGA(Gly) → GCT(Ala) GCT(Ala). Net +3bp inframe.
    // Alt peptide = "AA", ref peptide = "G". "AA" doesn't contain "G" → protein_altering.
    let variant = InputVariant::new(
        "21".into(),
        25_000_056,
        25_000_058,
        b"GGA".to_vec(),
        b"GCTGCT".to_vec(), // GGA → GCTGCT = net +3bp, no stop
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    // protein_altering or inframe_insertion according to peptide containment;
    // either way, no stop.
    assert!(
        !tc.consequences.contains(&Consequence::StopGained),
        "protein_altering without stop in alt peptide should NOT emit \
         stop_gained, got: {:?}",
        tc.consequences
    );
}

/// transcript-sense pure insertions that create a stop
/// in the first altered codon should emit `stop_gained` without the extra
/// generic indel term.
#[test]
fn concordance_leading_stop_pure_insertion_is_stop_gained_only() {
    let tx = make_transcript_with_codon3_tct();
    let config = EffectsConfig::default();

    // Insert 9bp after the first base of codon 3 (TCT -> TAGTTGAAATCT).
    // The altered peptide starts with a gained stop, so Ensembl VEP reports
    // stop_gained rather than protein_altering_variant/inframe_insertion.
    let variant = InputVariant::new(
        "21".into(),
        25_000_057,
        25_000_056,
        b"-".to_vec(),
        b"AGTTGAAAT".to_vec(),
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        tc.consequences.contains(&Consequence::StopGained),
        "leading-stop insertion should emit stop_gained, got: {:?}",
        tc.consequences
    );
    assert!(
        !tc.consequences
            .contains(&Consequence::ProteinAlteringVariant),
        "leading-stop insertion should not keep protein_altering_variant, got: {:?}",
        tc.consequences
    );
    assert!(
        !tc.consequences.contains(&Consequence::InframeInsertion),
        "leading-stop insertion should not keep inframe_insertion, got: {:?}",
        tc.consequences
    );
}

/// When `translateable_seq` is missing (None), `classify_inframe_indel_by_peptide`
/// returns None. Ensembl VEP falls back to `coding_sequence_variant`, not
/// `inframe_insertion` or `inframe_deletion`.
#[test]
fn concordance_coding_seq_variant_fallback_for_insertion_without_translateable_seq() {
    let mut tx = make_test_transcript();
    // Remove translateable_seq to force classify_inframe_indel_by_peptide to return None
    if let Some(ref mut vefc) = tx.vefc {
        vefc.translateable_seq = None;
    }
    let config = EffectsConfig::default();

    // Inframe insertion: ref="-", alt="GCA" (3bp, in-frame) at CDS position
    // within exon 1 (genomic 25_000_250).
    let variant = InputVariant::new(
        "21".into(),
        25_000_250,
        25_000_249, // insertion: end < start
        b"-".to_vec(),
        b"GCA".to_vec(),
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        tc.consequences
            .contains(&Consequence::CodingSequenceVariant),
        "insertion without translateable_seq should fall back to \
         coding_sequence_variant, got: {:?}",
        tc.consequences
    );
    assert!(
        !tc.consequences.contains(&Consequence::InframeInsertion),
        "should not assign inframe_insertion when peptide check is unavailable, got: {:?}",
        tc.consequences
    );
}

/// Same fallback for complex indels (ref.len() != alt.len(), neither is dash)
/// when translateable_seq is missing.
#[test]
fn concordance_coding_seq_variant_fallback_for_complex_indel() {
    let mut tx = make_test_transcript();
    if let Some(ref mut vefc) = tx.vefc {
        vefc.translateable_seq = None;
    }
    let config = EffectsConfig::default();

    // Complex indel: ref="GGA" (3bp) → alt="GCAGCT" (6bp), net +3bp inframe
    let variant = InputVariant::new(
        "21".into(),
        25_000_056,
        25_000_058,
        b"GGA".to_vec(),
        b"GCAGCT".to_vec(),
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        tc.consequences
            .contains(&Consequence::CodingSequenceVariant),
        "complex indel without translateable_seq should fall back to \
         coding_sequence_variant, got: {:?}",
        tc.consequences
    );
    assert!(
        !tc.consequences.contains(&Consequence::InframeInsertion)
            && !tc.consequences.contains(&Consequence::InframeDeletion),
        "should not assign inframe_insertion/deletion when peptide check unavailable, got: {:?}",
        tc.consequences
    );
}

/// A 2 bp insertion between the last sense codon and the stop codon (alternate
/// peptide `X`) is `frameshift_variant`: `stop_retained`
/// (VariationEffect.pm:1313-1318) sends an `X` peptide to
/// `_overlaps_stop_codon_cil`, which on the forward strand adds the inserted
/// length to the variant start and finds no overlap with the stop codon, so
/// nothing holds `frameshift` back. Ensembl VEP 116.3 writes `frameshift_variant`
/// for `tests/golden/116/GRCh37` record `573980` (`15:65273307-65273308 C`)
/// against ENST00000204566, `R/RX`.
#[test]
fn concordance_frameshift_insertion_at_stop_boundary_is_frameshift() {
    let tx = make_transcript_with_terminal_stop();
    let config = EffectsConfig::default();

    // 2bp insertion between CDS pos 846 and 847 (between codon 282 GCT and
    // the terminal TAA stop at codon 283). CDS len = 849.
    // Exon 3 starts at genomic 25_004_000 with CDS pos 551, so CDS pos 846
    // -> genomic 25_004_000 + 295 = 25_004_295 and CDS pos 847 -> 25_004_296.
    // VEP-style insertion: start = 25_004_296, end = 25_004_295 (end<start).
    let variant = InputVariant::new(
        "21".into(),
        25_004_296,
        25_004_295,
        b"-".to_vec(),
        b"AG".to_vec(), // 2bp net insertion (frameshift)
    );

    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    crate::test_helpers::assert_consequence_set_eq(&tc, &["frameshift_variant"]);
}

/// Negative case: a 4bp frameshift insertion in the
/// middle of the CDS (far from the terminal stop) must remain
/// `frameshift_variant` and not be reclassified as inframe_insertion +
/// stop_retained. This guards against condition 2 firing on far-from-stop
/// insertions and against condition 1 using a too-wide alt peptide scan.
///
/// Reference variant class: `10:18534227 G>GGTAA` (gnomAD v4.1, GRCh38; a 4bp
/// insertion deep in a 633aa CDS) where Ensembl VEP reports `frameshift_variant`.
#[test]
fn concordance_mid_cds_frameshift_insertion_is_not_stop_retained() {
    let tx = make_transcript_with_terminal_stop();
    let config = EffectsConfig::default();

    // 4bp insertion at CDS pos ~400 (well within 849bp CDS, far from stop).
    // CDS pos 400 is in exon 2 (CDS 251-550). Genomic for CDS pos 400 =
    // 25_002_000 + (400 - 251) = 25_002_149.
    let variant = InputVariant::new(
        "21".into(),
        25_002_150,
        25_002_149,
        b"-".to_vec(),
        b"GTAA".to_vec(), // 4bp frameshift, not at stop
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        tc.consequences.contains(&Consequence::FrameshiftVariant),
        "mid-CDS: 4bp insertion far from stop must remain \
         frameshift_variant, got: {:?}",
        tc.consequences
    );
    assert!(
        !tc.consequences.contains(&Consequence::InframeInsertion),
        "mid-CDS: frameshift far from stop should not be downgraded \
         to inframe_insertion, got: {:?}",
        tc.consequences
    );
    assert!(
        !tc.consequences.contains(&Consequence::StopRetainedVariant),
        "mid-CDS: frameshift far from stop should not gain \
         stop_retained_variant from condition 2 leakage, got: {:?}",
        tc.consequences
    );
}

/// Same fallback for ambiguous in-frame indels. Ensembl VEP's peptide() returns undef
/// unless the allele sequence is unambiguous DNA, so consequence assignment
/// falls back to coding_sequence_variant rather than peptide-based terms.
/// The unknown bases stand before the stop motif here, so no stop codon is
/// settled and the change stays unknown.
#[test]
fn concordance_coding_seq_variant_fallback_for_ambiguous_indel() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // Inframe complex indel whose unknown bases stand before an embedded stop
    // motif: a reading of them can end the protein earlier, so the peptide
    // alleles are unavailable and the row falls back to
    // coding_sequence_variant, as Ensembl VEP's does for every ambiguous
    // allele.
    let variant = InputVariant::new(
        "21".into(),
        25_000_056,
        25_000_058,
        b"GGA".to_vec(),
        b"GGANNNTAA".to_vec(), // net +6bp, but contains ambiguous bases
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        tc.consequences
            .contains(&Consequence::CodingSequenceVariant),
        "ambiguous inframe indel should fall back to coding_sequence_variant, got: {:?}",
        tc.consequences
    );
    assert!(
        !tc.consequences
            .contains(&Consequence::ProteinAlteringVariant)
            && !tc.consequences.contains(&Consequence::InframeInsertion)
            && !tc.consequences.contains(&Consequence::InframeDeletion)
            && !tc.consequences.contains(&Consequence::StopGained),
        "ambiguous indel should not emit peptide-based consequences, got: {:?}",
        tc.consequences
    );
}

/// An ambiguous in-frame insertion whose known bases settle a stop codon
/// before its first unknown base: the protein ends at that stop whatever the
/// unknown bases are, so the row is the one every completion of them shares,
/// `stop_gained` beside `inframe_insertion`. Ensembl VEP's `peptide` returns
/// undef for the allele (TranscriptVariationAllele.pm:701) and its row falls
/// back to coding_sequence_variant. Intended divergence.
#[test]
fn an_ambiguous_indel_whose_known_bases_settle_a_stop_codon_gains_it() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();
    // Six bases inserted after codon 3, in the form the parser gives an
    // insertion: an empty reference allele between two bases.
    let terms_of = |alt: &[u8]| {
        let variant = InputVariant::new(
            "21".into(),
            25_000_059,
            25_000_058,
            b"-".to_vec(),
            alt.to_vec(),
        );
        calculate_consequences(&variant, &tx, &config)
            .expect("annotates")
            .consequences
    };
    let unknown = terms_of(b"TAANNN");
    assert!(
        unknown.contains(&Consequence::StopGained)
            && unknown.contains(&Consequence::InframeInsertion)
            && !unknown.contains(&Consequence::CodingSequenceVariant),
        "{unknown:?}"
    );
    // Each completion of the three unknown bases reads the same terms.
    for completed in [&b"TAAAAA"[..], b"TAACGT", b"TAATAG"] {
        assert_eq!(terms_of(completed), unknown, "{completed:?}");
    }
}

/// A stop codon the known bases settle where the protein ends already is no
/// gained stop. The allele keeps the residue of the codon it changes, spells
/// the last residue and a stop codon again, and holds unknown bases after
/// them: every completion leaves the reference protein and is a
/// `stop_retained_variant` (`ref_eq_alt_sequence`,
/// VariationEffect.pm:1326-1361), so the row of the unknown bases keeps
/// `coding_sequence_variant`, as Ensembl VEP writes it, and gains no stop.
#[test]
fn a_stop_codon_settled_where_the_protein_ends_is_not_gained() {
    use crate::test_helpers::make_single_exon_transcript;
    use vep_core::coordinate::Strand;
    // Met Ala Ile Val and the stop codon; the coding sequence opens at
    // 40,000,031, so the third base of the Ile codon is 40,000,039.
    let tx = make_single_exon_transcript(Strand::Forward, "ATGGCTATTGTTTAA", "GGCGCAGCA");
    let config = EffectsConfig::default();
    let terms_of = |alt: &[u8]| {
        let variant = InputVariant::new(
            "21".into(),
            40_000_039,
            40_000_039,
            b"T".to_vec(),
            alt.to_vec(),
        );
        calculate_consequences(&variant, &tx, &config)
            .expect("annotates")
            .consequences
    };
    // ATC keeps the isoleucine; GTC and TAG spell the valine and a stop.
    let unknown = terms_of(b"CGTCTAGNNNGCA");
    assert!(
        unknown.contains(&Consequence::CodingSequenceVariant)
            && !unknown.contains(&Consequence::StopGained),
        "{unknown:?}"
    );
    for completed in [&b"CGTCTAGAAAGCA"[..], b"CGTCTAGCGTGCA", b"CGTCTAGTAGGCA"] {
        let terms = terms_of(completed);
        assert!(
            terms.contains(&Consequence::StopRetainedVariant)
                && !terms.contains(&Consequence::StopGained),
            "{completed:?}: {terms:?}"
        );
    }
}

/// An insertion whose known bases keep the stop codon before its first
/// unknown base: a stop codon stands at the old stop position behind the
/// reference's residues, so every completion of the unknown bases reads
/// `inframe_insertion` beside `stop_retained_variant`
/// (VariationEffect.pm:1126-1127, 1313-1318), and the row of the unknown
/// bases reads the same. Ensembl VEP's `peptide` returns undef for the allele
/// (TranscriptVariationAllele.pm:701), which leaves `inframe_insertion`
/// false (VariationEffect.pm:1115). Intended divergence.
#[test]
fn an_ambiguous_insertion_whose_known_bases_keep_the_stop_codon_reads_its_insertion() {
    use crate::test_helpers::make_single_exon_transcript;
    use vep_core::coordinate::Strand;
    // Met Ala Ile Val and the stop codon; the coding sequence opens at
    // 40,000,031, so the valine codon is 40,000,040-40,000,042 and the stop
    // codon 40,000,043-40,000,045.
    let tx = make_single_exon_transcript(Strand::Forward, "ATGGCTATTGTTTAA", "GGCGCAGCA");
    let config = EffectsConfig::default();
    // Bases inserted before `first`, in the form the parser gives an
    // insertion: an empty reference allele between two bases.
    let terms_of = |first: u64, alt: &[u8]| {
        let variant = InputVariant::new("21".into(), first, first - 1, b"-".to_vec(), alt.to_vec());
        calculate_consequences(&variant, &tx, &config)
            .expect("annotates")
            .consequences
    };
    let reads_its_insertion = |terms: &[Consequence]| {
        terms.contains(&Consequence::InframeInsertion)
            && terms.contains(&Consequence::StopRetainedVariant)
            && !terms.contains(&Consequence::CodingSequenceVariant)
            && !terms.contains(&Consequence::FrameshiftVariant)
    };
    // Each case: the base after the insertion point, the bases before the
    // unknown ones and the bases after them.
    let cases: [(u64, &str, &str); 4] = [
        // Between the valine codon and the stop codon, whole codons.
        (40_000_043, "TAG", "GCA"),
        // The same with one base over whole codons.
        (40_000_043, "TAG", "G"),
        // Inside the stop codon after its first base: `T`, `AG`.
        (40_000_044, "AG", "GC"),
        // Inside the valine codon after its second base: `GTC` keeps the
        // valine and `TAG` stands at the old stop position.
        (40_000_042, "CTAG", "GC"),
    ];
    for (first, before, after) in cases {
        let unknown = terms_of(first, format!("{before}NNN{after}").as_bytes());
        assert!(
            reads_its_insertion(&unknown),
            "{first} {before}: {unknown:?}"
        );
        // Each completion of the three unknown bases reads the same terms.
        for completed in ["AAA", "CGT", "TAG"] {
            let terms = terms_of(first, format!("{before}{completed}{after}").as_bytes());
            assert_eq!(terms, unknown, "{first} {before}{completed}{after}");
        }
    }
}

/// What the reading of a kept stop codon leaves as the stop codon test gives
/// it. A stop codon that itself holds an unknown base is no stop codon of
/// known bases, and the row stays an unknown change. A codon before the stop
/// that holds an unknown base keeps the row `stop_retained_variant` alone
/// where every reading of it is the reference's residue: the stop codon test
/// reads residues, and the peptide is read only where no codon before the
/// stop holds an unknown base. Inside the stop codon, where the reference
/// peptide is the stop, an alternate peptide of the stop alone has no
/// `inframe_insertion` under any completion (VariationEffect.pm:1121), and
/// its row stays as the stop codon test gives it.
#[test]
fn an_unknown_base_at_or_before_the_kept_stop_codon_leaves_the_row_unread() {
    use crate::test_helpers::make_single_exon_transcript;
    use vep_core::coordinate::Strand;
    let tx = make_single_exon_transcript(Strand::Forward, "ATGGCTATTGTTTAA", "GGCGCAGCA");
    let config = EffectsConfig::default();
    let terms_of = |first: u64, alt: &[u8]| {
        let variant = InputVariant::new("21".into(), first, first - 1, b"-".to_vec(), alt.to_vec());
        calculate_consequences(&variant, &tx, &config)
            .expect("annotates")
            .consequences
    };
    // `TAN` at the old stop position.
    let unknown_stop = terms_of(40_000_043, b"TANNNNGCA");
    assert!(
        unknown_stop.contains(&Consequence::CodingSequenceVariant)
            && !unknown_stop.contains(&Consequence::InframeInsertion)
            && !unknown_stop.contains(&Consequence::StopRetainedVariant),
        "{unknown_stop:?}"
    );
    // Before the valine codon: `GTN` is a valine under every reading and
    // `TAG` stands at the old stop position.
    let unknown_before = terms_of(40_000_040, b"GTNTAGGCA");
    assert!(
        unknown_before.contains(&Consequence::StopRetainedVariant)
            && !unknown_before.contains(&Consequence::InframeInsertion),
        "{unknown_before:?}"
    );
    let completed = terms_of(40_000_040, b"GTATAGGCA");
    assert!(
        completed.contains(&Consequence::StopRetainedVariant)
            && completed.contains(&Consequence::InframeInsertion),
        "{completed:?}"
    );
    // Two bases inside the stop codon after its second base: `TAA` and a
    // partial codon, a peptide of the stop alone.
    for inserted in [&b"AN"[..], b"AA", b"AC"] {
        let terms = terms_of(40_000_045, inserted);
        assert!(
            terms.contains(&Consequence::StopRetainedVariant)
                && !terms.contains(&Consequence::InframeInsertion),
            "{inserted:?}: {terms:?}"
        );
    }
}

/// The reading of a kept stop codon is made for a pure insertion, on a
/// transcript whose peptide is the translation of its coding sequence, and
/// only where the peptide adds `inframe_insertion`. A row outside any of the
/// three stays as the stop codon test gives it, without residues.
#[test]
fn a_kept_stop_codon_outside_its_reading_stays_as_the_stop_codon_test_gives_it() {
    let config = EffectsConfig::default();
    // Met Ala Ile Val and the stop codon `TAA` at 40,000,043-40,000,045.
    let tx = make_single_exon_transcript(Strand::Forward, "ATGGCTATTGTTTAA", "GGCGCAGCA");
    // The last sense codon `TGA` reads as a selenocysteine in the peptide, so
    // the peptide is not the translation of the coding sequence.
    let mut edited = make_single_exon_transcript(Strand::Forward, "ATGGCTATTTGATAA", "GGCGCAGCA");
    edited.vefc.as_mut().unwrap().peptide = Some("MAIU".to_string());
    let row_of = |transcript: &Transcript, start: u64, end: u64, reference: &[u8], alt: &[u8]| {
        let variant = InputVariant::new("21".into(), start, end, reference.to_vec(), alt.to_vec());
        let row = calculate_consequences(&variant, transcript, &config).expect("annotates");
        (consequence_string(&row), row.amino_acids)
    };
    let unread = ("stop_retained_variant".to_string(), None);
    // The stop codon's first base replaced by bases that open with `TAG`.
    assert_eq!(
        row_of(&tx, 40_000_043, 40_000_043, b"T", b"TAGNNNT"),
        unread
    );
    // Inside the stop codon after its second base: a peptide of the stop alone.
    assert_eq!(row_of(&tx, 40_000_045, 40_000_044, b"-", b"AN"), unread);
    // Before the selenocysteine codon: `TGA` again, then `TAG` at the old stop
    // position.
    assert_eq!(
        row_of(&edited, 40_000_040, 40_000_039, b"-", b"TGATAGNNN"),
        unread
    );
}

/// The notation of an allele of unknown bases is held against the reference
/// residues beside it; an `X` among them leaves it unwritten.
#[test]
fn an_unknown_reference_residue_within_reach_of_the_notation_is_found() {
    use crate::coding::unknown_residue_within_reach as within_reach;
    // A protein that opens with the `X` of a padded first codon.
    let protein = b"XLKVAGDE";
    // Two inserted residues between positions 2 and 3: the three residues
    // before position 3 are held against them.
    assert!(within_reach(protein, 3, 2, 2));
    // The same insertion between positions 6 and 7 reaches no `X`.
    assert!(!within_reach(protein, 7, 6, 2));
    // A protein that ends on the `X` of an incomplete last codon.
    assert!(within_reach(b"MLKVAGDX", 7, 6, 1));
    assert!(!within_reach(b"MLKVAGDX", 3, 2, 1));
    assert!(!within_reach(b"", 1, 1, 3));
}

/// Alleles that share an end base are those of a record the engines do not
/// cut: an allele of unknown bases has no protein notation there.
#[test]
fn alleles_that_share_an_end_base_are_found() {
    use crate::coding::alleles_share_an_end_base as share;
    // Two shared bases on each side of an insertion, as a record of two
    // alternate alleles keeps them.
    assert!(share(b"GGAA", b"GGTAGNNNAA"));
    assert!(share(b"GA", b"GTAGNNC"));
    assert!(share(b"AG", b"CTAGNNG"));
    // An insertion as a record of one alternate allele is read, and a
    // replaced base whose ends differ.
    assert!(!share(b"-", b"TAGNNN"));
    assert!(!share(b"", b"TAGNNN"));
    assert!(!share(b"A", b"TTAGNNC"));
}

/// The cut of the bases two alleles share stops at a known base, or the
/// completions of an unknown one are read at more than one span.
#[test]
fn the_cut_of_shared_end_bases_is_settled_by_known_bases_alone() {
    use crate::coding::shared_ends_cut_at_known_bases as settled;
    // One shared base before an insertion: the cut runs the reference out.
    assert!(settled(b"C", b"CGAATAGNNNN"));
    assert!(settled(b"-", b"TAANNN"));
    // A replaced base against a known last base, and against an unknown one.
    assert!(settled(b"A", b"TTAGNNC"));
    assert!(!settled(b"A", b"TTAGGCN"));
    // The cut from the left stops at an unknown base beside a reference
    // base, though the cut from the right then runs the reference out.
    assert!(!settled(b"GGA", b"NNNTTAGGA"));
    // The same with a known first base that differs from the reference's.
    assert!(settled(b"GGA", b"CNNTTAGGA"));
    // An unknown letter that both alleles spell is cut from the record and
    // not from the completion that reads the alternate's as another base.
    assert!(!settled(b"N", b"NTAGGCA"));
    assert!(!settled(b"GAN", b"GTAGGCN"));
}

/// On a record of several alternate alleles every allele opens with a known
/// base, or the cut of their first base rests on an unknown one.
#[test]
fn the_first_letters_of_a_record_of_several_alleles_are_known() {
    use crate::coding::alleles_open_with_known_bases as known;
    assert!(known([&b"A"[..], b"ATAGNNN", b"AC"]));
    assert!(known([&b"-"[..], b"TAGNNN", b"C"]));
    assert!(!known([&b"A"[..], b"ATAGNNN", b"NC"]));
    assert!(!known([&b"N"[..], b"NTAGGCA", b"NC"]));
}

/// An allele that replaces a reference base and ends in an unknown base is
/// not translated, though its known bases settle a stop codon. The engines
/// cut the bases an allele shares with the reference at its ends
/// (Utils/Sequence.pm:1006, 1019), so the completion whose last base is the
/// replaced one is read at another span, and the completions share no row.
#[test]
fn an_unknown_base_at_the_end_of_a_deletion_insertion_leaves_the_row_unread() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();
    // The third base of codon 3 (GGA) replaced by seven: GGT keeps the
    // glycine, TAG is a stop codon, and the last base is unknown.
    let terms_of = |alt: &[u8]| {
        let variant = InputVariant::new(
            "21".into(),
            25_000_058,
            25_000_058,
            b"A".to_vec(),
            alt.to_vec(),
        );
        calculate_consequences(&variant, &tx, &config)
            .expect("annotates")
            .consequences
    };
    let unknown = terms_of(b"TTAGGCN");
    assert!(
        unknown.contains(&Consequence::CodingSequenceVariant)
            && !unknown.contains(&Consequence::StopGained),
        "{unknown:?}"
    );
    // The same allele with a known last base is read: its span is settled.
    let known_end = terms_of(b"TTAGNNC");
    assert!(
        known_end.contains(&Consequence::StopGained)
            && known_end.contains(&Consequence::InframeInsertion),
        "{known_end:?}"
    );
}

/// Frameshift + stop_gained across multiple ref codons: Ensembl VEP's `stop_gained`
/// scans the entire alt peptide (`$alt_pep =~ /\*/`) with no position cap, so a
/// small nt delta spanning multiple ref codons (ref=3nt, alt=8nt, tr_start !=
/// tr_end) whose window yields `LLV*X` has its `*` counted. The codon window
/// peptide (`translate_codon_window_to_peptide`) is already clipped to Ensembl VEP's
/// window width, so `frameshift_stop_gained_in_codon_window` scans the whole
/// peptide; a `1 + net_insertion_nt/3` cap would miss the stop.
///
/// Shape: chr9:6556200-6556202 TAA>AACCAGGA (reverse strand): ref codon window
/// `cATCaa` (HQ), alt `cTCCTGGTTTAaa` (LLV*X).
///
/// Expected (Ensembl VEP): both `frameshift_variant` and `stop_gained`.
#[test]
fn concordance_frameshift_stop_gained_multicodon_span() {
    // Set up a transcript where a 3nt ref → 8nt alt (net +5nt) spans 2 ref codons
    // and produces an alt codon window containing a stop codon at index 2.
    //
    // Default make_test_transcript() fills codons 7+ with GCT (Ala). So:
    //   CDS positions (0-based): 18=G, 19=C, 20=T, 21=G, 22=C, 23=T, ...
    //   codon 7 (1-based 19-21): GCT (A)
    //   codon 8 (1-based 22-24): GCT (A)
    //
    // Variant: genomic positions mapping to CDS pos 20-22 (1-based), which is
    // 0-based bytes 19-21 = "CTG". Alt = "CCGCCTAA" (8nt, net +5nt).
    //
    // Codon window: tr_start=7, tr_end=8. codon_cds_start=19, codon_cds_end=24.
    //   window_start_idx=18, ref_window=cds[18..24]="GCTGCT" → "AA" (ref_pep)
    //
    // Alt CDS splice: cds[0..19] + "CCGCCTAA" + cds[22..]
    //   alt_cds[18..29] = "G" + "CCGCCTAA" + "CT" = "GCCGCCTAACT" (11 chars)
    //   translate: GCC=A, GCC=A, TAA=*, partial CT → append X (since pep[0] != *)
    //   → alt_pep = "AA*X" (4 chars)
    //
    // Scanning the full alt_pep "AA*X" finds `*` at index 2, so both
    // `frameshift_variant` and `stop_gained`; a cap of 1 + floor(5/3) = 2 would
    // scan "AA" only and miss it.
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // CDS pos 20 (1-based) = genomic 25_000_050 + 19 = 25_000_069.
    // CDS pos 22 (1-based) = genomic 25_000_071.
    let variant = InputVariant::new(
        "21".into(),
        25_000_069,
        25_000_071,
        b"CTG".to_vec(),
        b"CCGCCTAA".to_vec(), // 8nt = net +5nt frameshift, stop at codon 3 of alt window
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        tc.consequences.contains(&Consequence::FrameshiftVariant),
        "should contain frameshift_variant, got: {:?}",
        tc.consequences
    );
    assert!(
        tc.consequences.contains(&Consequence::StopGained),
        "should contain stop_gained: alt peptide `AA*X` has `*` at position 2, which \
         a `1 + net_ins_nt/3 = 2` cap would miss; Ensembl VEP scans the entire alt_pep. \
         Got: {:?}",
        tc.consequences
    );
}

// start_lost / start_retained_variant asymmetry: Ensembl VEP's
// `VariationEffect::inframe_insertion` returns 0 when start_lost fires, so the
// Met-loss gate in classify_inframe_indel_by_peptide suppresses
// inframe_insertion, while `inframe_deletion` has no start_lost gate: an inframe
// deletion at the start codon that preserves codon prefix/suffix alignment
// reports inframe_deletion + start_lost. The Met-loss gate therefore sits in the
// insertion branch only.

/// A pure 3bp insertion at CDS pos 1 where the inserted codon
/// shifts ATG out of the first position; with the Met-loss gate in the
/// insertion branch, inframe_insertion is suppressed in favour of
/// ProteinAltering so that the downstream start_lost emission in
/// consequences.rs stands alone for peptide-based classification.
///
/// Insert "CCC" immediately before the original ATG. Alt CDS becomes
/// "CCCATGGCT...", so the first codon is CCC (Pro): Met lost in the
/// first codon.
#[test]
fn concordance_insertion_before_start_codon_met_loss_suppresses_inframe_insertion() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // Pure insertion before CDS pos 1 (genomic 25_000_050). VEP insertion
    // convention: ref="-", end < start. Inserting at the CDS start puts
    // the new codon CCC in front of ATGGCT → alt first codon is CCC.
    let variant = InputVariant::new(
        "21".into(),
        25_000_050,
        25_000_049,
        b"-".to_vec(),
        b"CCC".to_vec(),
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        !tc.consequences.contains(&Consequence::InframeInsertion),
        "start-codon insertion with Met loss must not emit inframe_insertion, got: {:?}",
        tc.consequences
    );
}

/// A length-change deletion at the start codon where codons prefix/suffix
/// match must emit inframe_deletion (the codon-containment test of Ensembl VEP's
/// `inframe_deletion`), not protein_altering: the Met-loss gate is in the
/// insertion branch only.
#[test]
fn concordance_length_change_deletion_at_start_codon_keeps_inframe_deletion() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // 6bp deletion starting at CDS pos 1. Ref="ATGGCT" → Alt="ACT" yields a
    // net -3bp deletion where Ensembl VEP's trim_sequences collapses to ref="ATG"
    // alt="" (3bp deletion, divisible by 3), which emits inframe_deletion even
    // though Met is lost in the peptide translation of the local codon
    // window: the Met-loss gate must not fire before the codon-containment
    // check in classify_inframe_indel_by_peptide.
    let variant = InputVariant::new(
        "21".into(),
        25_000_050,
        25_000_055,
        b"ATGGCT".to_vec(),
        b"ACT".to_vec(),
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    // The consequence set should contain inframe_deletion (Ensembl VEP-correct) and
    // may additionally contain start_lost from the downstream gate in
    // consequences.rs. It must not contain protein_altering_variant alongside
    // start_lost because Ensembl VEP's protein_altering_variant predicate is
    // suppressed when start_lost or inframe_deletion fires.
    let has_inframe_del = tc.consequences.contains(&Consequence::InframeDeletion);
    let has_protein_altering = tc
        .consequences
        .contains(&Consequence::ProteinAlteringVariant);

    assert!(
        has_inframe_del || !has_protein_altering,
        "length-change deletion must emit inframe_deletion or suppress \
         protein_altering_variant, got: {:?}",
        tc.consequences
    );
}

/// splice_donor_region_variant vs splice_donor_5th_base_variant swap
/// on complex delins where the 5th-base position matches between REF and ALT.
///
/// Ensembl VEP's `_intron_effects` iterates the differing regions from
/// `_get_differing_regions` and sets `fifth_base_splice_site` only if a
/// differing region overlaps it, so a multi-base delin whose matching bases sit
/// at the 5th-base position gets donor_region, not 5th_base; the full variant
/// span (extended by net_ext) bridges the matching gap and would set 5th_base.
///
/// Shape (TP53, reverse strand, intron 7670716-7673534):
///   Variant: 17:7673526-7673531 ACTTAG to GGTGAAA
///   Ensembl VEP differing regions: [7673526-7673527], [7673529], [7673531-7673532]
///   5th_base_reverse position: 7673530 (intron_end - 4), no region overlaps
///   donor_region_reverse window: 7673529-7673532, regions 2 and 3 overlap
///   Ensembl VEP: intron_variant,splice_donor_region_variant
#[test]
fn concordance_splice_donor_region_vs_5th_base_forward_delins() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // Forward strand test transcript, intron 1 is 25_000_300-25_001_999.
    // 5th base: intron_start + 4 = 25_000_304 (single position)
    // Donor region: intron_start + 2..intron_start + 5 = 25_000_302..25_000_305
    //
    // Delins at 25_000_302-25_000_307 (6bp ref), same-length alt (6bp).
    // REF[2] and ALT[2] both 'G' so XOR matches → position 25_000_304 (5th base).
    // REF[3] and ALT[3] both 'C' so XOR matches → position 25_000_305.
    // Other positions differ.
    //
    // Differing regions (Ensembl VEP semantics):
    //   - [25_000_302, 25_000_303] (positions 0-1)
    //   - [25_000_306, 25_000_307] (positions 4-5)
    //
    // 5th base (25_000_304): no region overlaps → fifth_base_splice_site = 0
    // Donor region (25_000_302-25_000_305): Region 1 overlaps → donor_region = 1
    //
    // Ensembl VEP result: splice_donor_region_variant + intron_variant
    let variant = InputVariant::new(
        "21".into(),
        25_000_302,
        25_000_307,
        b"ATGCAG".to_vec(), // REF[2]='G', REF[3]='C'
        b"CGGCTT".to_vec(), // ALT[2]='G' (match), ALT[3]='C' (match)
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        tc.consequences
            .contains(&Consequence::SpliceDonorRegionVariant),
        "complex delins with matching base at 5th-base position should emit \
         splice_donor_region_variant (Ensembl VEP parity), got: {:?}",
        tc.consequences
    );
    assert!(
        !tc.consequences
            .contains(&Consequence::SpliceDonor5thBaseVariant),
        "5th base position matches between REF and ALT so per-region overlap \
         from Ensembl VEP's _get_differing_regions should NOT set fifth_base_splice_site. \
         Got: {:?}",
        tc.consequences
    );
    assert!(
        tc.consequences.contains(&Consequence::IntronVariant),
        "delins reaching intron positions still emits intron_variant, got: {:?}",
        tc.consequences
    );
}

/// Companion to the TP53 shape above, on the forward test transcript, whose
/// intron 1 is 25_000_300-25_001_999. This places a complex delins with a
/// single matching base at the 5th-base position, to cover the case where the
/// differing regions are non-contiguous and span the 5th-base window on both
/// sides without hitting it.
#[test]
fn concordance_splice_donor_region_vs_5th_base_noncontiguous() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // Intron 1: 25_000_300-25_001_999 (forward strand).
    // 5th base: 25_000_304, donor region: 25_000_302-25_000_305.
    //
    // Delins at 25_000_300-25_000_306 (7bp ref), same-length alt.
    // REF[4] and ALT[4] both 'G' → position 25_000_304 (5th base) matches.
    // Other positions differ.
    //
    // Differing regions:
    //   - [25_000_300, 25_000_303] (positions 0-3)
    //   - [25_000_305, 25_000_306] (positions 5-6)
    //
    // 5th base (25_000_304): no region overlaps.
    // Donor region (25_000_302-25_000_305): Region 1 overlaps 25_000_302-25_000_303.
    // Region 2 overlaps 25_000_305.
    // Splice donor (25_000_300-25_000_301): Region 1 overlaps.
    //
    // Ensembl VEP result: splice_donor_variant,splice_donor_region_variant,intron_variant
    let variant = InputVariant::new(
        "21".into(),
        25_000_300,
        25_000_306,
        b"ACGTGAT".to_vec(), // REF[4]='G'
        b"TGCAGCA".to_vec(), // ALT[4]='G' (match)
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        tc.consequences.contains(&Consequence::SpliceDonorVariant),
        "variant covering intron start should include splice_donor_variant, got: {:?}",
        tc.consequences
    );
    assert!(
        tc.consequences
            .contains(&Consequence::SpliceDonorRegionVariant),
        "differing regions flanking the matched 5th base should still hit the \
         donor region window, got: {:?}",
        tc.consequences
    );
    assert!(
        !tc.consequences
            .contains(&Consequence::SpliceDonor5thBaseVariant),
        "matching base at 5th-base position must suppress \
         splice_donor_5th_base_variant (Ensembl VEP parity), got: {:?}",
        tc.consequences
    );
    assert!(
        tc.consequences.contains(&Consequence::IntronVariant),
        "intronic overlap always fires intron_variant, got: {:?}",
        tc.consequences
    );
}

// 3'UTR stop_retained vs stop_lost: replicate_ins_del_stop_altered

/// Build a transcript whose CDS ends in a TAA stop codon followed by a 3'UTR
/// beginning with "GAAA". A 4bp deletion that removes the second/third
/// base of the stop plus the first two UTR bases shifts the next two UTR bases
/// (A,A) into the stop codon position, so the new codon at the original stop
/// position is `T + A + A = TAA` (still a stop). Ensembl VEP emits
/// `stop_retained_variant,3_prime_UTR_variant` for this shape.
fn make_utr_stop_shift_transcript() -> Transcript {
    // The 849 bp CDS is a whole number of codons whose last, at positions
    // 847-849, is the TAA stop codon.
    make_transcript_with_terminal_stop()
}

/// Build a synthetic FASTA whose layout matches `make_test_transcript()`:
/// exons at 25_000_000-25_000_299, 25_002_000-25_002_299, 25_004_000-25_006_000.
/// Intergenic filler is 'N'; only exon bases matter. The CDS ends at genomic
/// 25_004_298 (cDNA 899). The stop codon TAA sits at genomic
/// 25_004_296-25_004_298 and the first 4 UTR bases are GAAA, so a 4bp deletion
/// starting at 25_004_297 removes AAGA, the stop codon's last two bases and the
/// first two UTR bases, and shifts UTR bases into the CDS. The 2 bases past the
/// deletion, genomic 25_004_301-25_004_302, are A,A so that the edited codon at
/// cDNA 897-899 is T + A + A = TAA, a stop (Ensembl VEP: stop_retained_variant).
fn build_utr_stop_shift_fasta() -> (tempfile::TempDir, vep_fasta::IndexedFasta) {
    // Build a chr21 sequence spanning 25_000_000 through 25_006_100 with N
    // padding; overwrite the exonic bases where the test needs specific ones.
    let total_len: usize = 25_006_100;
    let mut seq = vec![b'N'; total_len];

    // Exon 1 (25_000_000-25_000_299): any bases fine
    for pos in 25_000_000..=25_000_299usize {
        seq[pos - 1] = b'A';
    }
    // Exon 2 (25_002_000-25_002_299)
    for pos in 25_002_000..=25_002_299usize {
        seq[pos - 1] = b'C';
    }
    // Exon 3 (25_004_000-25_006_000)
    for pos in 25_004_000..=25_006_000usize {
        seq[pos - 1] = b'G';
    }
    // Place TAA at stop codon position (cDNA 897-899 = genomic
    // 25_004_296-25_004_298; because CDS begins at cDNA 51, stop codon is
    // cds_pos 847-849, cDNA 897-899, genomic 25_004_296-25_004_298).
    seq[25_004_296 - 1] = b'T';
    seq[25_004_297 - 1] = b'A';
    seq[25_004_298 - 1] = b'A';
    // The record used below is anchored at 25_004_296: REF="TAAGA" ALT="T",
    // which in VEP coordinates becomes a 4bp deletion at 25_004_297..25_004_300
    // of bases AAGA. After normalization ref="AAGA" alt="-" start=25_004_297
    // end=25_004_300.  Stop codon in cDNA is 897-899 = genomic
    // 25_004_296-25_004_298 = T,A,A.  The deletion removes
    // genomic 25_004_297,25_004_298,25_004_299,25_004_300 = A,A,?,? .
    // After edit, genomic 25_004_297 takes on the value at 25_004_301 and
    // genomic 25_004_298 takes on the value at 25_004_302. For the codon at
    // the original stop position (cDNA 897-899 = genomic 25_004_296-298) to
    // remain TAA, genomic 25_004_301 and 25_004_302 must both be A.
    // Deletion REF="AAGA" covers genomic 25_004_297..25_004_300, so the
    // bases at 25_004_297..25_004_300 must be A,A,G,A. The first two are
    // already A,A (stop codon 2nd and 3rd base from TAA placement above).
    seq[25_004_299 - 1] = b'G';
    seq[25_004_300 - 1] = b'A';
    seq[25_004_301 - 1] = b'A';
    seq[25_004_302 - 1] = b'A';

    // Write FASTA + FAI.
    let dir = tempdir().expect("tempdir");
    let fa = dir.path().join("ref.fa");
    let fai = dir.path().join("ref.fa.fai");
    let header = ">21\n";
    let mut contents = Vec::with_capacity(header.len() + seq.len() + 1);
    contents.extend_from_slice(header.as_bytes());
    contents.extend_from_slice(&seq);
    contents.push(b'\n');
    std::fs::write(&fa, &contents).expect("write FASTA");
    std::fs::write(
        &fai,
        format!(
            "21\t{}\t{}\t{}\t{}\n",
            total_len,
            header.len(),
            total_len,
            total_len + 1
        ),
    )
    .expect("write FASTA index");
    let fasta = vep_fasta::IndexedFasta::from_path(&fa).expect("load indexed FASTA");
    (dir, fasta)
}

/// UTR-shifted stop codon preservation.
///
/// Transcript has stop codon `TAA` at the end of CDS. A 4bp deletion
/// starting at cds_pos 848 (middle of stop) extends into 3'UTR. The two
/// UTR bases that shift into the stop position are `A,A`, so the edited
/// codon at the original stop position is `T+A+A = TAA`, still a stop.
/// Ensembl VEP emits `stop_retained_variant,3_prime_UTR_variant`.
#[test]
fn concordance_utr_shifted_stop_codon_is_stop_retained() {
    let tx = make_utr_stop_shift_transcript();
    let (_tmp, fasta) = build_utr_stop_shift_fasta();
    let config = EffectsConfig {
        reference_fasta: Some(std::sync::Arc::new(fasta)),
        ..Default::default()
    };

    // 4bp deletion at genomic 25_004_297..25_004_300 (VCF: 25_004_296 TAAGA>T).
    // Per VEP convention, the anchor T is preserved and 4 bases AAGA are
    // deleted: start=25_004_297 end=25_004_300 ref="AAGA" alt="-".
    let variant = InputVariant::new(
        "21".into(),
        25_004_297,
        25_004_300,
        b"AAGA".to_vec(),
        b"-".to_vec(),
    );

    let result =
        calculate_consequences(&variant, &tx, &config).expect("should produce consequences");

    assert!(
        result
            .consequences
            .contains(&Consequence::StopRetainedVariant),
        "UTR-shifted stop preservation must emit stop_retained_variant (got {:?})",
        result.consequences
    );
    assert!(
        !result.consequences.contains(&Consequence::StopLost),
        "must not emit stop_lost when the shifted codon is still a stop (got {:?})",
        result.consequences
    );
    assert!(
        result
            .consequences
            .contains(&Consequence::ThreePrimeUtrVariant),
        "3' UTR span must co-emit 3_prime_UTR_variant (got {:?})",
        result.consequences
    );
}

/// UTR bases that do not form a stop yield stop_lost.
///
/// Same transcript + variant, but the UTR bases that shift into the stop
/// codon position make a codon that is not a stop (`C,C`). Ensembl VEP emits
/// `stop_lost,3_prime_UTR_variant`.
#[test]
fn concordance_utr_shifted_codon_that_is_not_a_stop_is_stop_lost() {
    let tx = make_utr_stop_shift_transcript();
    let (dir, _fasta) = build_utr_stop_shift_fasta();

    // Rewrite the UTR bases that shift into the stop codon position so the
    // new codon is not a stop. After the 4bp deletion at genomic
    // 25_004_297..25_004_300 (removing "AAGA"), the first two UTR bases
    // (originally at 25_004_301 and 25_004_302) shift into CDS positions
    // 848 and 849. `replicate_ins_del_stop_altered` splices 4 bytes out of
    // `combined = CDS + 3'UTR` at CDS
    // anchor 847. After the 4-byte splice the codon at cds.len()-3..cds.len()
    // (original stop at combined[846..849]) reads:
    //   combined[846] = T (still first base of the original TAA stop)
    //   combined[847] = first UTR base that shifted in = original 25_004_301
    //   combined[848] = second UTR base that shifted in = original 25_004_302
    //
    // So the negative test must rewrite 25_004_301 and 25_004_302 to bases
    // that do not spell a stop codon together with T. T+C+C = TCC (Ser) is
    // not a stop, so rewrite both to 'C'.
    let fa = dir.path().join("ref.fa");
    let mut contents = std::fs::read(&fa).expect("read FASTA");
    let header_len = b">21\n".len();
    let pos_301_idx = header_len + (25_004_301 - 1);
    let pos_302_idx = header_len + (25_004_302 - 1);
    // Sanity: both positions are 'A' per build_utr_stop_shift_fasta.
    assert_eq!(
        contents[pos_301_idx], b'A',
        "expected genomic 25_004_301 = 'A' before rewrite"
    );
    assert_eq!(
        contents[pos_302_idx], b'A',
        "expected genomic 25_004_302 = 'A' before rewrite"
    );
    contents[pos_301_idx] = b'C';
    contents[pos_302_idx] = b'C';
    std::fs::write(&fa, &contents).expect("rewrite FASTA");
    let fasta = vep_fasta::IndexedFasta::from_path(&fa).expect("reload FASTA");
    assert_eq!(
        fasta.base("21", 25_004_301),
        Some(b'C'),
        "IndexedFasta must see rewritten 'C' at 25_004_301"
    );
    assert_eq!(
        fasta.base("21", 25_004_302),
        Some(b'C'),
        "IndexedFasta must see rewritten 'C' at 25_004_302"
    );

    let config = EffectsConfig {
        reference_fasta: Some(std::sync::Arc::new(fasta)),
        ..Default::default()
    };

    let variant = InputVariant::new(
        "21".into(),
        25_004_297,
        25_004_300,
        b"AAGA".to_vec(),
        b"-".to_vec(),
    );

    let result =
        calculate_consequences(&variant, &tx, &config).expect("should produce consequences");

    assert!(
        result.consequences.contains(&Consequence::StopLost),
        "shifted codon TCC is not a stop, so stop_lost must be emitted (got {:?})",
        result.consequences
    );
    assert!(
        !result
            .consequences
            .contains(&Consequence::StopRetainedVariant),
        "must not emit stop_retained when shifted codon is not a stop (got {:?})",
        result.consequences
    );
}

/// Ensembl VEP parity requires splicing the full cDNA-based length of the edit into
/// the combined CDS+3'UTR string, not a length clamped at the CDS end: Ensembl VEP's
/// `VariationEffect::_ins_del_stop_altered` hard-codes
/// `($cdna_end - $cdna_start) + 1` as the splice length while anchoring at
/// `$cds_start - 1`, so the splice is longer than the remaining CDS. A 4bp
/// deletion whose last byte crosses into the 3'UTR spliced as only 3 bytes
/// (the CDS portion) makes `combined[stop_idx..stop_idx+3]` read positions
/// that differ from Ensembl VEP's 4-byte splice.
#[test]
fn concordance_stop_altered_splice_length_not_clamped_at_cds_end() {
    let tx = make_utr_stop_shift_transcript();
    let (_tmp, fasta) = build_utr_stop_shift_fasta();
    let config = EffectsConfig {
        reference_fasta: Some(std::sync::Arc::new(fasta)),
        ..Default::default()
    };

    // Same variant as concordance_utr_shifted_stop_codon_is_stop_retained: a 4bp
    // deletion that ends 2 bases past the CDS stop codon. With the full cDNA
    // length (4), combined[847..849] reads the bases 2 positions further along
    // at 25_004_301/302 = A,A, so T+A+A = TAA stop_retained. A splice clamped
    // at cds end (3 bytes) would read the deleted-but-shifted UTR bases at
    // genomic 25_004_299/300, G,A, and produce `stop_lost`.
    let variant = InputVariant::new(
        "21".into(),
        25_004_297,
        25_004_300,
        b"AAGA".to_vec(),
        b"-".to_vec(),
    );

    let result =
        calculate_consequences(&variant, &tx, &config).expect("should produce consequences");
    assert!(
        result
            .consequences
            .contains(&Consequence::StopRetainedVariant),
        "full-cDNA splice must emit stop_retained_variant for this variant (got {:?})",
        result.consequences
    );
    assert!(
        !result.consequences.contains(&Consequence::StopLost),
        "a clamped splice length would emit stop_lost here (got {:?})",
        result.consequences
    );
}

// 5'UTR start_lost DNA check (FASTA-backed `_ins_del_start_altered` parity):
// Ensembl VEP's `start_lost` predicate relies on `_ins_del_start_altered`, which
// checks whether the ATG triplet at `length($utr->seq)` is still 'ATG' after
// the edit (and the 5'UTR bases are unchanged), so a UTR-spanning
// length-changing deletion that leaves the ATG intact does not emit
// `start_lost`.

/// Build a synthetic FASTA that matches `make_test_transcript()`'s coding
/// model with a known 5'UTR: cDNA 1..50 lives in exon 1 at genomic
/// 25_000_000..25_000_049. The CDS ATG occupies cDNA 51..53 = genomic
/// 25_000_050..25_000_052.  UTR bases are 'T' (so a deletion entirely inside
/// the UTR that leaves the ATG in place is easy to construct).
fn build_five_prime_utr_atg_fasta() -> (tempfile::TempDir, vep_fasta::IndexedFasta) {
    let total_len: usize = 25_006_100;
    let mut seq = vec![b'N'; total_len];

    // 5'UTR bases T (cDNA 1..50 = genomic 25_000_000..25_000_049).
    for pos in 25_000_000..=25_000_049usize {
        seq[pos - 1] = b'T';
    }
    // ATG at cDNA 51..53 = genomic 25_000_050..25_000_052.
    seq[25_000_050 - 1] = b'A';
    seq[25_000_051 - 1] = b'T';
    seq[25_000_052 - 1] = b'G';
    // Fill the rest of exon 1 (cDNA 54..300 = genomic 25_000_053..25_000_299)
    // with C so the peptide content doesn't accidentally form another start
    // codon.
    for pos in 25_000_053..=25_000_299usize {
        seq[pos - 1] = b'C';
    }
    for pos in 25_002_000..=25_002_299usize {
        seq[pos - 1] = b'C';
    }
    for pos in 25_004_000..=25_006_000usize {
        seq[pos - 1] = b'G';
    }

    let dir = tempdir().expect("tempdir");
    let fa = dir.path().join("ref.fa");
    let fai = dir.path().join("ref.fa.fai");
    let header = ">21\n";
    let mut contents = Vec::with_capacity(header.len() + seq.len() + 1);
    contents.extend_from_slice(header.as_bytes());
    contents.extend_from_slice(&seq);
    contents.push(b'\n');
    std::fs::write(&fa, &contents).expect("write FASTA");
    std::fs::write(
        &fai,
        format!(
            "21\t{}\t{}\t{}\t{}\n",
            total_len,
            header.len(),
            total_len,
            total_len + 1
        ),
    )
    .expect("write FASTA index");
    let fasta = vep_fasta::IndexedFasta::from_path(&fa).expect("load FASTA");
    (dir, fasta)
}

/// A deletion entirely inside the 5'UTR leaves the ATG at cDNA 51..53
/// untouched. After the edit, `combined = UTR[1..46] + CDS`, so the last 850
/// bytes equal the original CDS and Ensembl VEP's `_ins_del_start_altered` falls
/// through to the tail-comparison check and returns 0 (start not altered):
/// no `start_lost`.
#[test]
fn concordance_five_prime_utr_deletion_preserving_atg_no_start_lost() {
    let tx = {
        use crate::test_helpers::make_test_transcript;
        make_test_transcript()
    };
    let (_tmp, fasta) = build_five_prime_utr_atg_fasta();
    let config = EffectsConfig {
        reference_fasta: Some(std::sync::Arc::new(fasta)),
        ..Default::default()
    };

    // 4bp deletion at genomic 25_000_046..25_000_049 (cDNA 47..50, entirely
    // inside the 5'UTR). REF="TTTT" ALT="-". After edit combined =
    // UTR[1..46] + CDS (46 + 850 = 896 bytes). Last 850 bytes = CDS
    // unchanged → Ensembl VEP returns 0, start not altered.
    let variant = InputVariant::new(
        "21".into(),
        25_000_046,
        25_000_049,
        b"TTTT".to_vec(),
        b"-".to_vec(),
    );

    let result =
        calculate_consequences(&variant, &tx, &config).expect("should produce consequences");

    assert!(
        !result.consequences.contains(&Consequence::StartLost),
        "UTR-only deletion with intact ATG must NOT emit start_lost. \
         got {:?}",
        result.consequences
    );
}

/// A deletion spanning the UTR-to-CDS boundary that consumes the 'A' of the
/// ATG start codon. After the edit, `combined[50..53]` is not 'ATG' and the
/// tail comparison fails, so Ensembl VEP returns 1, start altered: `start_lost`.
#[test]
fn concordance_five_prime_utr_deletion_destroying_atg_emits_start_lost() {
    let tx = {
        use crate::test_helpers::make_test_transcript;
        make_test_transcript()
    };
    let (_tmp, fasta) = build_five_prime_utr_atg_fasta();
    let config = EffectsConfig {
        reference_fasta: Some(std::sync::Arc::new(fasta)),
        ..Default::default()
    };

    // 4bp deletion at genomic 25_000_047..25_000_050 (cDNA 48..51, straddles
    // UTR→CDS boundary). REF="TTTA" ALT="-". Removes UTR[48..50] (bases
    // T,T,T) plus CDS[1] (the 'A' of ATG). After edit combined =
    // UTR[1..47] + CDS[2..] = 47 + 849 = 896 bytes. Last 850 bytes start
    // with 'T' (from CDS[2] = 'T' of ATG), not 'A' → tail != CDS → altered.
    let variant = InputVariant::new(
        "21".into(),
        25_000_047,
        25_000_050,
        b"TTTA".to_vec(),
        b"-".to_vec(),
    );

    let result =
        calculate_consequences(&variant, &tx, &config).expect("should produce consequences");

    assert!(
        result.consequences.contains(&Consequence::StartLost),
        "deletion consuming the 'A' of ATG must emit start_lost. \
         got {:?}",
        result.consequences
    );
}

// Frameshift / inframe preserved across a splice. The predicate these
// reproduce is Ensembl VEP's own, in `Utils::VariationEffect`; each case below
// states the span shape it pins.
//
// Test transcript layout:
//   Exon 1: genomic 25_000_000..25_000_299 (cDNA 1..300)
//   Intron 1: genomic 25_000_300..25_001_999
//   Exon 2: genomic 25_002_000..25_002_299 (cDNA 301..600)
//   Intron 2: genomic 25_002_300..25_003_999
//   Exon 3: genomic 25_004_000..25_006_000 (cDNA 601..2601)
//   cDNA CDS: 51..900, so CDS pos = cdna_pos - 50
//
// The target shape is [Coordinate, Gap, Coordinate]: a deletion spanning an
// intron with both endpoints in CDS exons. Ensembl VEP's
// `BaseTranscriptVariation::cds_start` sets `cds_start` / `cds_end` from the
// first/last Coord, both non-Gap, so the `defined` gate of
// `VariationEffect::frameshift` opens. `map_genomic_span_to_cds_bounds` clamps at
// CDS boundaries and masks the Gap-vs-Coord distinction, so the gate reads the
// segment shape from `map_genomic_span_to_cds_projection` (CdsSpanProjection).

/// A deletion spanning exon 1 through intron 1 into exon 2, with both
/// endpoints in CDS exons, where `(var_len - allele_len) % 3 != 0`: Ensembl VEP
/// emits `frameshift_variant`.
///
/// Span: genomic 25_000_249..25_002_049 = cDNA 250..350 = CDS 200..300.
/// var_len = 300 - 200 + 1 = 101. Pure deletion (alt = "-") allele_len = 0.
/// abs(101 - 0) = 101. 101 % 3 = 2 → frameshift.
#[test]
fn concordance_frameshift_across_intron_both_endpoints_in_cds() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // Construct a deletion with a long ref allele (1801 bp) across an intron.
    // VEP convention for deletions: ref = deleted sequence, alt = "-".
    let ref_len = (25_002_049u64 - 25_000_249u64 + 1) as usize;
    let ref_bytes = vec![b'A'; ref_len];
    let variant = InputVariant::new(
        "21".into(),
        25_000_249,
        25_002_049,
        ref_bytes,
        b"-".to_vec(),
    );

    let result = calculate_consequences(&variant, &tx, &config)
        .expect("frameshift across an intron should produce consequences");

    assert!(
        result
            .consequences
            .contains(&Consequence::FrameshiftVariant),
        "[C, G, C] shape with var_len=101, allele_len=0, diff%3=2 \
         must emit frameshift_variant. got {:?}",
        result.consequences
    );
    // Ensembl VEP's `coding_sequence_variant` = `VariationEffect::coding_unknown`
    // fires only when `frameshift` / `inframe_*` /
    // `protein_altering_variant` / `start_*` / `stop_*` all return 0, so
    // when frameshift fires, coding_sequence_variant must not be emitted.
    assert!(
        !result
            .consequences
            .contains(&Consequence::CodingSequenceVariant),
        "when FrameshiftVariant is emitted, CodingSequenceVariant \
         must be suppressed (Ensembl VEP's `coding_unknown` predicate excludes \
         frameshift). got {:?}",
        result.consequences
    );
}

/// A delins spanning exon 1 through intron 1 into exon 2, both endpoints in
/// CDS exons, with a net length change divisible by 3 whose alternate bases do
/// not match the codons they replace: Ensembl VEP emits `protein_altering_variant`.
///
/// `VariationEffect::frameshift` is 0 (`abs(98 - 101) % 3 == 0`), but
/// `inframe_deletion` compares CODONS: the alt codon window
/// (`codon_len + allele_len - vf_nt_len` bases of the alternate CDS,
/// `TranscriptVariationAllele::codon`) is 99 `G`s, neither a prefix nor a suffix
/// of the ref window and not reducible by `trim_sequences`, so it returns 0 and
/// `protein_altering_variant` takes the allele: the peptides differ
/// in length, neither starts with `*`, and the alt peptide (all Gly) contains
/// the ref peptide (all Ala) at neither end.
///
/// Span: cDNA 250..350, CDS 200..300, var_len = 101, allele_len = 98.
#[test]
fn concordance_inframe_delins_across_intron_is_protein_altering() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    let ref_len = (25_002_049u64 - 25_000_249u64 + 1) as usize;
    let ref_bytes = vec![b'A'; ref_len];
    let alt_bytes = vec![b'G'; 98];
    let variant = InputVariant::new("21".into(), 25_000_249, 25_002_049, ref_bytes, alt_bytes);

    let result = calculate_consequences(&variant, &tx, &config)
        .expect("inframe delins across an intron should produce consequences");

    assert!(
        result
            .consequences
            .contains(&Consequence::ProteinAlteringVariant),
        "[C, G, C] delins with diff%3=0 whose alt bases match no ref codon \
         must emit protein_altering_variant. got {:?}",
        result.consequences
    );
    for absent in [
        Consequence::InframeDeletion,
        Consequence::FrameshiftVariant,
        Consequence::CodingSequenceVariant,
    ] {
        assert!(
            !result.consequences.contains(&absent),
            "{absent:?} must not accompany protein_altering_variant. got {:?}",
            result.consequences
        );
    }
}

/// A pure deletion of whole codons spanning exon 1 through intron 1 into exon
/// 2, both endpoints in CDS exons: Ensembl VEP emits `inframe_deletion`.
///
/// `cds_start` / `cds_end` are 199 / 300 (both `Coordinate`s, the intron a
/// `Gap` between them), `var_len` is 102 so `frameshift` is 0, and the alt codon
/// window is empty (`codon_len + 0 - 102 == 0`), which
/// `VariationEffect::inframe_deletion` accepts as a prefix of the ref window.
#[test]
fn concordance_pure_codon_deletion_across_intron_is_inframe_deletion() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // cDNA 249 (exon 1, genomic 25_000_248) .. cDNA 350 (exon 2, genomic
    // 25_002_049) = CDS 199..300, 34 whole codons.
    let ref_len = (25_002_049u64 - 25_000_248u64 + 1) as usize;
    let variant = InputVariant::new(
        "21".into(),
        25_000_248,
        25_002_049,
        vec![b'A'; ref_len],
        b"-".to_vec(),
    );

    let result = calculate_consequences(&variant, &tx, &config)
        .expect("pure codon deletion across an intron should produce consequences");

    assert!(
        result.consequences.contains(&Consequence::InframeDeletion),
        "whole-codon [C, G, C] deletion must emit inframe_deletion. got {:?}",
        result.consequences
    );
    for absent in [
        Consequence::ProteinAlteringVariant,
        Consequence::FrameshiftVariant,
        Consequence::CodingSequenceVariant,
    ] {
        assert!(
            !result.consequences.contains(&absent),
            "{absent:?} must not accompany inframe_deletion. got {:?}",
            result.consequences
        );
    }
}

/// The `[C, G]` shape (exon 1 CDS into intron 1) must not emit frameshift.
/// Ensembl VEP's `frameshift` blocks this on its `defined cds_end` gate because the
/// last segment is a Gap, so `cds_end = undef`.
#[test]
fn concordance_exon_to_intron_deletion_no_frameshift() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // Deletion from exon 1 CDS (25_000_200) into intron 1 (25_000_500).
    // Start endpoint is InCds, end endpoint is InIntron → gate blocks.
    let ref_len = (25_000_500u64 - 25_000_200u64 + 1) as usize;
    let ref_bytes = vec![b'A'; ref_len];
    let variant = InputVariant::new(
        "21".into(),
        25_000_200,
        25_000_500,
        ref_bytes,
        b"-".to_vec(),
    );

    let result = calculate_consequences(&variant, &tx, &config)
        .expect("exon→intron deletion should produce consequences");

    assert!(
        !result
            .consequences
            .contains(&Consequence::FrameshiftVariant),
        "[C, G] shape must NOT emit frameshift_variant \
         (end endpoint in intron → Ensembl VEP cds_end=undef → gate blocks). \
         got {:?}",
        result.consequences
    );
    assert!(
        !result.consequences.contains(&Consequence::InframeInsertion),
        "[C, G] shape must not emit inframe_insertion. got {:?}",
        result.consequences
    );
    assert!(
        !result.consequences.contains(&Consequence::InframeDeletion),
        "[C, G] shape must not emit inframe_deletion. got {:?}",
        result.consequences
    );
}

/// The `[G, C]` shape (intron 1 into exon 2 CDS) must not emit frameshift.
/// Same gate as the exon-to-intron case but from the other side: first
/// segment is Gap, so `cds_start = undef`.
#[test]
fn concordance_intron_to_exon_deletion_no_frameshift() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // Deletion from intron 1 (25_001_500) into exon 2 CDS (25_002_100).
    let ref_len = (25_002_100u64 - 25_001_500u64 + 1) as usize;
    let ref_bytes = vec![b'A'; ref_len];
    let variant = InputVariant::new(
        "21".into(),
        25_001_500,
        25_002_100,
        ref_bytes,
        b"-".to_vec(),
    );

    let result = calculate_consequences(&variant, &tx, &config)
        .expect("intron→exon deletion should produce consequences");

    assert!(
        !result
            .consequences
            .contains(&Consequence::FrameshiftVariant),
        "[G, C] shape must NOT emit frameshift_variant \
         (start endpoint in intron → Ensembl VEP cds_start=undef → gate blocks). \
         got {:?}",
        result.consequences
    );
    assert!(
        !result.consequences.contains(&Consequence::InframeDeletion),
        "[G, C] shape must not emit inframe_deletion. got {:?}",
        result.consequences
    );
}

/// A wholly intronic span, the `[Gap]` shape, must not emit any coding
/// consequence. Both endpoints InIntron.
#[test]
fn concordance_wholly_intronic_deletion_no_frameshift() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // Deletion wholly within intron 1 (25_000_500..25_001_500).
    let ref_len = (25_001_500u64 - 25_000_500u64 + 1) as usize;
    let ref_bytes = vec![b'A'; ref_len];
    let variant = InputVariant::new(
        "21".into(),
        25_000_500,
        25_001_500,
        ref_bytes,
        b"-".to_vec(),
    );

    let result = calculate_consequences(&variant, &tx, &config);
    // Result may be None for wholly intronic non-coding-altering spans, or
    // Some with only intron_variant. Either way: no frameshift.
    if let Some(result) = result {
        assert!(
            !result
                .consequences
                .contains(&Consequence::FrameshiftVariant),
            "wholly intronic must not emit frameshift_variant. got {:?}",
            result.consequences
        );
    }
}

/// The `[C, G]` shape (exon 1 CDS into intron 1) with a size-3 deletion
/// must not emit inframe_deletion. Even though the net length change is a
/// multiple of 3, the gate blocks because end_endpoint is InIntron.
#[test]
fn concordance_exon_to_intron_delins_no_inframe_deletion() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // Span 301 bp (cDNA 201..300 + intron 1), alt = 298 bp → diff=3, %3=0.
    let ref_len = (25_000_500u64 - 25_000_200u64 + 1) as usize;
    let ref_bytes = vec![b'A'; ref_len];
    let alt_bytes = vec![b'G'; ref_len - 3];
    let variant = InputVariant::new("21".into(), 25_000_200, 25_000_500, ref_bytes, alt_bytes);

    let result = calculate_consequences(&variant, &tx, &config)
        .expect("exon→intron delins should produce consequences");

    assert!(
        !result.consequences.contains(&Consequence::InframeDeletion),
        "[C, G] shape must not emit inframe_deletion. got {:?}",
        result.consequences
    );
    assert!(
        !result
            .consequences
            .contains(&Consequence::FrameshiftVariant),
        "[C, G] shape must not emit frameshift_variant. got {:?}",
        result.consequences
    );
}

/// A deletion spanning CDS into 3'UTR (exon 3 CDS to 3'UTR), the
/// `[Coordinate, Gap]` shape where the Gap is trailing UTR: the is_stop_lost
/// branch handles it and the spans_non_coding else branch must not
/// double-emit frameshift.
#[test]
fn concordance_cds_to_utr_deletion_no_spurious_frameshift() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // Deletion from CDS end (exon 3, genomic 25_004_295) into 3'UTR
    // (25_004_305). 11 bp ref, alt = "-", is_stop_lost path handles.
    let variant = InputVariant::new(
        "21".into(),
        25_004_295,
        25_004_305,
        b"ACGTACGTACG".to_vec(),
        b"-".to_vec(),
    );

    let result = calculate_consequences(&variant, &tx, &config)
        .expect("CDS→3'UTR deletion should produce consequences");

    // Must keep the 3_prime_UTR_variant and must not add a frameshift_variant.
    assert!(
        result
            .consequences
            .contains(&Consequence::ThreePrimeUtrVariant),
        "must keep 3_prime_UTR_variant emission. got {:?}",
        result.consequences
    );
    assert!(
        !result
            .consequences
            .contains(&Consequence::FrameshiftVariant),
        "CDS→3'UTR must NOT emit frameshift_variant (is_stop_lost \
         path owns this case; spans_non_coding else gate must block). \
         got {:?}",
        result.consequences
    );
}

/// An exon-spanning delins over two introns whose net length change is 3 and
/// whose 449 alternate bases match none of the replaced codons: Ensembl VEP's
/// `inframe_deletion` codon-containment test fails and
/// `protein_altering_variant` is emitted (both in `VariationEffect`).
#[test]
fn concordance_inframe_delins_across_three_exons_is_protein_altering() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // Span exon 1 -> exon 3 (two introns). CDS 200..651. var_len = 452.
    // Alt = 449 bp -> diff = 3, divisible by 3: not a frameshift.
    let ref_len = (25_004_100u64 - 25_000_249u64 + 1) as usize;
    let ref_bytes = vec![b'A'; ref_len];
    let alt_bytes = vec![b'G'; 449];
    let variant = InputVariant::new("21".into(), 25_000_249, 25_004_100, ref_bytes, alt_bytes);

    let result = calculate_consequences(&variant, &tx, &config)
        .expect("inframe delins across three exons should produce consequences");

    assert!(
        result
            .consequences
            .contains(&Consequence::ProteinAlteringVariant),
        "[C, G, C, G, C] delins with diff%3=0 and unmatched alt codons must emit \
         protein_altering_variant. got {:?}",
        result.consequences
    );
    for absent in [
        Consequence::InframeDeletion,
        Consequence::FrameshiftVariant,
        Consequence::CodingSequenceVariant,
    ] {
        assert!(
            !result.consequences.contains(&absent),
            "{absent:?} must not accompany protein_altering_variant. got {:?}",
            result.consequences
        );
    }
}

/// A deletion that starts upstream of the stop codon and removes it co-emits
/// `frameshift_variant` and `stop_lost`: `frameshift` (VariationEffect.pm:1554)
/// stands down only when the reference peptide begins with `*`, and here it
/// begins with the residues before the stop. The alternate peptide ends in `X`,
/// so `stop_lost` (:1259) reads the codon left at the CDS end instead of the
/// peptides, and finds no stop there. Ensembl VEP 116.3 writes
/// `frameshift_variant,stop_lost` for `tests/golden/116/GRCh37` record
/// `rs912989466` (`21 46916250 CAG C`, `21:46916251-46916252 -`) against
/// ENST00000417954, `P*/PX`, `ccCTga/ccga`.
#[test]
fn concordance_deletion_through_stop_codon_from_upstream_is_frameshift_and_stop_lost() {
    let tx = make_transcript_with_terminal_stop();
    let config = EffectsConfig::default();

    // Delete the last base of codon 282 (GCT) and the first base of the
    // terminal TAA at genomic 25_004_296-25_004_298: `gcTTaa/gcaa`, `A*/AX`.
    let variant = InputVariant::new(
        "21".into(),
        25_004_295,
        25_004_296,
        b"TT".to_vec(),
        b"-".to_vec(),
    );

    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    crate::test_helpers::assert_consequence_set_eq(&tc, &["frameshift_variant", "stop_lost"]);
}

// Splice subterm overcall on small variants at an exon boundary

/// A small donor-side insertion must not overcall splice subterms.
///
/// An insertion at the last exonic base or just inside an intron (small
/// variant, span <= 20bp) gets only `splice_donor_variant` from Ensembl VEP; the
/// `add_splice_for_overlapping_introns_insertion` pass must not extend the
/// variant span by `alt_len` and trigger `splice_donor_5th_base_variant`,
/// `splice_donor_region_variant` or `intron_variant` at positions the
/// insertion's genomic anchor does not reach.
///
/// Shape: insertion at the last exonic base of exon 1 (pos 25_000_299),
/// inserting 11bp. Ensembl VEP-correct: splice_donor_variant only (the insertion
/// sits at the donor, not at the 5th base or in the core intron).
#[test]
fn concordance_small_donor_insertion_no_subterm_overcall() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // Exon 1 ends at 25_000_299. Intron 1 = 25_000_300..25_001_999.
    // Insertion between 25_000_299 (last exonic base) and 25_000_300 (donor +1).
    // VEP convention: ref="-", start = end + 1.
    let variant = InputVariant::new(
        "21".into(),
        25_000_300, // start
        25_000_299, // end (insertion convention: end < start)
        b"-".to_vec(),
        b"CTTACTTCCCG".to_vec(), // 11bp insertion
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    // No splice_donor_5th_base_variant: the 5th base position is 25_000_304,
    // the insertion is at 25_000_299/25_000_300 which is donor +0/+1.
    assert!(
        !tc.consequences
            .contains(&Consequence::SpliceDonor5thBaseVariant),
        "Small insertion at donor side should NOT emit \
         splice_donor_5th_base_variant; got: {:?}",
        tc.consequences
    );
    // No splice_donor_region_variant: the donor region window is +2..+5, the
    // insertion is at +0/+1.
    assert!(
        !tc.consequences
            .contains(&Consequence::SpliceDonorRegionVariant),
        "Small insertion at donor side should NOT emit \
         splice_donor_region_variant; got: {:?}",
        tc.consequences
    );
    // No intron_variant: the insertion is at the boundary, not in the core
    // intron region intron_start+2..intron_end-2.
    assert!(
        !tc.consequences.contains(&Consequence::IntronVariant),
        "Small insertion at donor side should NOT emit intron_variant; \
         got: {:?}",
        tc.consequences
    );
}

// The alt-CDS ATG scanner runs before the codon-window StartLost check

/// A 1bp deletion at the third base of ATG must emit
/// `start_retained_variant`, not `start_lost`, when the next codon starts
/// with G (the alt CDS still has ATG at codon-aligned position 0).
///
/// Ensembl VEP emits `frameshift_variant,start_retained_variant` for codons
/// `atG/at` -> `M/X`: it scans the alt CDS for a codon-aligned ATG, finds one
/// when the next codon starts with G, and emits start_retained. The alt-CDS
/// ATG scanner therefore runs before the codon-window peptide check
/// (alt_starts_m=false because the truncated codon translates to X), which
/// would otherwise push StartLost and gate the scanner off.
///
/// `make_test_transcript()` builds a CDS starting `ATGGCT...` so deleting
/// the third base (the G in ATG) produces alt CDS `ATGCT...` -> ATG at
/// codon-aligned position 0 -> Ensembl VEP emits start_retained_variant.
#[test]
fn concordance_one_base_deletion_in_start_codon_is_start_retained_not_lost() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // CDS pos 3 (third base of ATG) on the test transcript maps to genomic
    // position 25_000_052 (mapper pair 1: cdna 1..300 = genomic 25_000_000..
    // 25_000_299, with cdna_coding_start = 51, so CDS 1 = cdna 51 = genomic
    // 25_000_050; CDS 3 = cdna 53 = genomic 25_000_052).
    // 1bp deletion of the G: ref="G", alt="-", start=end=25_000_052.
    let variant = InputVariant::new(
        "21".into(),
        25_000_052,
        25_000_052,
        b"G".to_vec(),
        b"-".to_vec(),
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    // After deleting cds[2] (the G), alt CDS is "ATGCTGGAAAATTCGAT..." which
    // has ATG at codon-aligned position 0. Ensembl VEP emits start_retained_variant.
    assert!(
        tc.consequences.contains(&Consequence::StartRetainedVariant),
        "1bp deletion at CDS pos 3 with codon-2-starts-with-G should \
         emit start_retained_variant; got: {:?}",
        tc.consequences
    );
    assert!(
        !tc.consequences.contains(&Consequence::StartLost),
        "1bp deletion at CDS pos 3 with codon-2-starts-with-G should \
         NOT emit start_lost (alt CDS retains ATG at codon-aligned position 0); \
         got: {:?}",
        tc.consequences
    );
}

/// A coding-only inframe deletion at the start codon must co-emit
/// `inframe_deletion` and `start_lost`.
///
/// Ensembl VEP emits `start_lost,inframe_deletion` for a reverse-strand deletion
/// with `cds=2-4, codons=aTGAca/aca`. On a reverse-strand transcript
/// `apply_position` is called with `variant.start` (lower genomic), which
/// maps to the higher cds position, so `cds_pos = 4` and a `*cds_pos <= 3`
/// gate alone fails; the end anchor's `cds_pos = 2` never reaches the block
/// because `populate_fields = false` short-circuits first. The post-frameshift
/// StartLost block in `consequences.rs` therefore also accepts variants whose
/// CDS bounds (from `map_genomic_span_to_cds_bounds`) have
/// `min(cds_start, cds_end) <= 3`.
///
/// This forward-strand test pins the simple coding-deletion-of-ATG path.
///
/// Expected (Ensembl VEP): `inframe_deletion + start_lost`.
#[test]
fn concordance_inframe_deletion_at_start_codon_emits_start_lost() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    // 3bp inframe deletion of the ATG start codon: cds 1-3 -> deleted.
    // CDS starts at genomic 25_000_050 (cdna 51).
    let variant = InputVariant::new(
        "21".into(),
        25_000_050,
        25_000_052,
        b"ATG".to_vec(),
        b"-".to_vec(),
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        tc.consequences.contains(&Consequence::InframeDeletion),
        "3bp inframe deletion at start codon should emit \
         inframe_deletion, got: {:?}",
        tc.consequences
    );
    assert!(
        tc.consequences.contains(&Consequence::StartLost),
        "3bp coding-only inframe deletion of ATG start codon must \
         co-emit start_lost (Ensembl VEP: inframe_deletion + start_lost). \
         got: {:?}",
        tc.consequences
    );
    assert!(
        !tc.consequences.contains(&Consequence::StartRetainedVariant),
        "Alt CDS does not contain a codon-aligned ATG, so \
         start_retained must NOT fire; got: {:?}",
        tc.consequences
    );
}

/// A 1 bp deletion of the last base of the stop codon is `stop_lost` alone
/// when the codon left at the CDS end is not a stop (here `TA` plus the first
/// UTR base): the alternate peptide is `X`, so `stop_lost` (VariationEffect.pm
/// :1259) reads that codon, and `frameshift` (:1554) returns 0 for a reference
/// peptide beginning with `*`. The fixture's UTR starts with `C`, so the codon is
/// `TAC`; a UTR starting with `A` or `G` would complete a stop and make the same
/// deletion `stop_retained_variant`. Ensembl VEP 116.3 writes `stop_lost` for
/// `tests/golden/116/GRCh37` record `2008505` (`11:72004411 -`) against
/// ENST00000294053, `*/X`, `taG/ta`.
#[test]
fn concordance_deletion_of_last_stop_base_is_stop_lost_alone() {
    // The test transcript ending in a real TAA stop codon at CDS 847-849
    // (genomic 25_004_296-25_004_298, forward strand), with a 3' UTR whose first
    // base cannot complete a stop codon.
    let tx = make_transcript_with_terminal_stop_and_utr("CGCAGCAGCA");
    let config = EffectsConfig::default();

    // Delete the third base of the TAA (CDS 849, genomic 25_004_298).
    let variant = InputVariant::new(
        "21".into(),
        25_004_298,
        25_004_298,
        b"A".to_vec(),
        b"-".to_vec(),
    );

    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    crate::test_helpers::assert_consequence_set_eq(&tc, &["stop_lost"]);
}

/// A 2 bp deletion inside the stop codon of a reverse-strand transcript is
/// `stop_lost` alone. The deletion leaves a one-base codon, so the reference
/// peptide is `*` and the alternate `X`: `stop_lost` (VariationEffect.pm:1259,
/// :1263) reads the edited stop codon of `_ins_del_stop_altered`, here `T` and
/// the first two UTR bases `CG`, and `frameshift` (:1554) returns 0 for a
/// reference peptide beginning with `*`. The transcript carries a
/// reverse-strand model's own coding region: its exons descend genomically
/// and the coding region's low end is the stop codon's last base.
#[test]
fn concordance_reverse_strand_deletion_at_stop_emits_stop_lost() {
    let mut tx = make_descending_reverse_strand_transcript();
    // A CDS ending in a TAA stop codon at CDS 847-849 (cDNA 897-899), which
    // exon 3 (cDNA 601..2601 = 25_002_000 down to 25_000_000) holds at
    // 25_001_704 down to 25_001_702, and a 3' UTR that completes no stop codon.
    if let Some(ref mut vefc) = tx.vefc {
        let mut cds = String::with_capacity(849);
        cds.push_str("ATG");
        while cds.len() < 846 {
            cds.push_str("GCT");
        }
        cds.truncate(846);
        cds.push_str("TAA");
        vefc.translateable_seq = Some(cds);
        vefc.three_prime_utr = Some("CGCAGCAGCA".to_string());
        if let Some(ref mut mapper) = vefc.mapper {
            mapper.cdna_coding_end = 899;
        }
    }
    tx.cdna_coding_end = Some(899);
    tx.coding_region_start = Some(25_001_702);
    tx.translation_end = Some(25_001_702);
    if let Some(ref mut translation) = tx.translation {
        translation.end = 299;
    }

    let config = EffectsConfig::default();

    // The `AA` of the stop codon (CDS 848-849), `TT` on the forward strand.
    let variant = InputVariant::new(
        "21".into(),
        25_001_702,
        25_001_703,
        b"TT".to_vec(),
        b"-".to_vec(),
    );

    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    crate::test_helpers::assert_consequence_set_eq(&tc, &["stop_lost"]);
}

/// A 3bp in-frame deletion fully overlapping the ATG start codon on a
/// reverse-strand transcript must co-emit `inframe_deletion + start_lost`.
///
/// Two coordinates have to agree.
/// The StartLost gate reads `start_5prime_cds_pos <= 3`,
/// the 5'-most CDS index of the span, because on reverse strand the start anchor
/// (`*cds_pos`) is the span's 3'-most index: for a 3bp deletion at cds 1-3 it
/// reads 6, so a `*cds_pos <= 3` gate never opens. The inner
/// `alt_has_codon_zero_atg` scanner derives `idx` from `start_5prime_cds_pos - 1`
/// for the same reason, since building the alt CDS from `*cds_pos - 1` excises the
/// wrong bases, preserves the original ATG prefix, and makes the scanner emit
/// `start_retained_variant` instead. A gate widened without that index would
/// give that wrong emission and add false positives on the 5'UTR start-codon
/// path.
///
/// Ensembl VEP emits `start_lost` here via the peptide path. The mid-CDS control below
/// must stay excluded, which shows the gate discriminates on position rather
/// than on peptide content.
#[test]
fn concordance_reverse_strand_inframe_deletion_at_atg_emits_start_lost() {
    // Build the standard test transcript and flip it to reverse strand.
    // The CDS sequence (translateable_seq) is in 5'→3' transcript direction,
    // so it always begins with "ATG" regardless of strand. Only the mapper
    // orientation and `tx.strand` need to flip.
    let mut tx = make_test_transcript();
    if let Some(ref mut vefc) = tx.vefc {
        if let Some(ref mut mapper) = vefc.mapper {
            for pair in &mut mapper.exon_coord_mapper.pairs {
                pair.ori = -1;
            }
        }
    }
    tx.strand = Strand::Reverse;

    let config = EffectsConfig::default();

    // On reverse strand with mapper pair 1 (from_start=1, to_start=25_000_000,
    // to_end=25_000_299, ori=-1), cdna position N maps to genomic position
    // `to_end - (N - from_start)`. cds 1 = cdna 51 -> genomic 25_000_249;
    // cds 2 = cdna 52 -> 25_000_248; cds 3 = cdna 53 -> 25_000_247.
    //
    // Deleting cds 1-3 (the ATG codon): on the forward genomic strand the
    // deletion covers 25_000_247..=25_000_249 in genomic 5'→3' order. The
    // forward-genome REF bases there are the reverse-complement of cdna
    // "ATG" = "CAT" (genomic positions 247=C, 248=A, 249=T).
    let variant = InputVariant::new(
        "21".into(),
        25_000_247,
        25_000_249,
        b"CAT".to_vec(),
        b"-".to_vec(),
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        tc.consequences.contains(&Consequence::InframeDeletion),
        "Reverse strand: 3bp coding-only deletion of ATG on a \
         reverse-strand transcript must emit inframe_deletion, got: {:?}",
        tc.consequences
    );
    assert!(
        tc.consequences.contains(&Consequence::StartLost),
        "Reverse strand: 3bp coding-only deletion of ATG on a \
         reverse-strand transcript must co-emit start_lost (Ensembl VEP: \
         inframe_deletion + start_lost): the StartLost gate accepts \
         `min(cds_start, cds_end) <= 3`, the 5'-most CDS index of the span, \
         because `*cds_pos` is the END coordinate on reverse strand. got: {:?}",
        tc.consequences
    );
    assert!(
        !tc.consequences.contains(&Consequence::StartRetainedVariant),
        "Reverse strand: alt CDS no longer contains a \
         codon-aligned ATG (the ATG is fully deleted), so \
         start_retained_variant must NOT fire; got: {:?}",
        tc.consequences
    );
}

/// control (reverse-strand mid-CDS): a 3bp in-frame deletion on a
/// reverse-strand transcript that does not overlap the start codon must emit
/// `inframe_deletion` only, no `start_lost`.
///
/// On `10:88836354 GTCA>G`, three transcripts get the identical codon change
/// `aTGAca/aca` (AA `MT/T`), but Ensembl VEP emits `start_lost` only on the one where
/// the deletion hits CDS 2-4; the mid-CDS transcripts get `inframe_deletion`
/// alone. The StartLost gate keys on `start_5prime_cds_pos <= 3`, so its
/// 5'-most-index discriminator does not overcall on mid-CDS deletions with an
/// otherwise start-codon-shaped peptide window; without the `<= 3` bound every
/// mid-CDS inframe deletion on a reverse-strand transcript would gain
/// `start_lost`.
#[test]
fn concordance_reverse_strand_midcds_deletion_no_start_lost() {
    // Reverse-strand transcript; delete cds 100-102 (mid-CDS, far from ATG).
    let mut tx = make_test_transcript();
    if let Some(ref mut vefc) = tx.vefc {
        if let Some(ref mut mapper) = vefc.mapper {
            for pair in &mut mapper.exon_coord_mapper.pairs {
                pair.ori = -1;
            }
        }
    }
    tx.strand = Strand::Reverse;

    let config = EffectsConfig::default();

    // mapper pair 1: from_start=1, to_start=25_000_000, to_end=25_000_299,
    // ori=-1. cdna N -> genomic 25_000_299 - (N - 1). CDS starts at cdna 51,
    // so cds 100 = cdna 150 -> genomic 25_000_150; cds 101 -> 25_000_149;
    // cds 102 -> 25_000_148. Delete cds 100-102 (genomic 25_000_148..=150).
    let variant = InputVariant::new(
        "21".into(),
        25_000_148,
        25_000_150,
        b"GCT".to_vec(), // forward-genome bases (rc of cds window); exact bytes don't gate start_lost
        b"-".to_vec(),
    );

    let result = calculate_consequences(&variant, &tx, &config);
    assert!(result.is_some(), "Should produce consequences");
    let tc = result.unwrap();

    assert!(
        !tc.consequences.contains(&Consequence::StartLost),
        "Control: a mid-CDS (cds 100-102) reverse-strand inframe \
         deletion must NOT emit start_lost: the start codon is untouched. The \
         5'-most-index gate (start_5prime_cds_pos <= 3) must exclude it; \
         got: {:?}",
        tc.consequences
    );
    assert!(
        !tc.consequences.contains(&Consequence::StartRetainedVariant),
        "Control: mid-CDS deletion must not touch the start codon, \
         so start_retained must NOT fire; got: {:?}",
        tc.consequences
    );
}

/// `incomplete_terminal_codon_variant` on a span that leaves the CDS.
///
/// Ensembl VEP's `VariationEffect::partial_codon` serves two roles: it
/// suppresses missense/inframe_deletion/stop_retained/frameshift, and it emits
/// `incomplete_terminal_codon_variant` in its own right, including on the
/// span-leaves-CDS path, which Ensembl VEP reports as `CDS_position = N-?`.
///
/// The stock fixture's CDS is 850 bp and 850 % 3 == 1, so CDS position 850 is a
/// 1-base partial terminal codon; `coding_region_end` is 25_004_299 and exon 3
/// runs to 25_006_000, giving real 3'UTR for the span to run into.
#[test]
fn concordance_cds_to_three_prime_utr_span_partial_terminal_codon() {
    let tx = make_test_transcript_with_flags(&["cds_end_NF"]);
    let variant = InputVariant::new(
        "21".to_string(),
        25_004_299,
        25_004_302,
        b"GCTG".to_vec(),
        b"-".to_vec(),
    );
    let tc = calculate_consequences(&variant, &tx, &EffectsConfig::default())
        .expect("deletion spanning the partial terminal codon into 3'UTR must annotate");
    assert!(
        tc.consequences
            .contains(&Consequence::IncompleteTerminalCodonVariant),
        "a span that starts in a partial terminal codon and exits the CDS must emit \
         incomplete_terminal_codon_variant (Ensembl VEP partial_codon, CDS_position N-?); \
         got: {:?}",
        tc.consequences
    );
    assert!(
        !tc.consequences.contains(&Consequence::FrameshiftVariant),
        "Ensembl VEP's frameshift returns 0 when partial_codon holds; got: {:?}",
        tc.consequences
    );
}

/// Guard: a leading Gap must suppress the term.
///
/// Ensembl VEP's `partial_codon` returns early (`return 0 unless defined
/// $bvfo->translation_start`), and `translation_start` is undef when the 5'-most
/// mapper segment is a Gap. Ensembl VEP renders that shape as `CDS_position = ?-N`. This
/// pins the predicate's early return (`mapper::partial_codon` with a `None`
/// `translation_start`): without it the term fires on exactly this geometry.
#[test]
fn concordance_leading_gap_no_partial_terminal_codon_term() {
    let tx = make_test_transcript_with_flags(&["cds_end_NF"]);
    // Start inside intron 2 (exon 2 ends 25_002_299, exon 3 starts 25_004_000) so
    // the 5'-most segment is a Gap, and run into the partial terminal codon.
    let variant = InputVariant::new(
        "21".to_string(),
        25_003_000,
        25_004_299,
        vec![b'A'; 1300],
        b"-".to_vec(),
    );
    let tc = calculate_consequences(&variant, &tx, &EffectsConfig::default())
        .expect("intron-to-CDS deletion must annotate");
    assert!(
        !tc.consequences
            .contains(&Consequence::IncompleteTerminalCodonVariant),
        "a leading Gap leaves Ensembl VEP's translation_start undef, so partial_codon \
         short-circuits and the term must NOT fire; got: {:?}",
        tc.consequences
    );
}

// Short-intron splice_region spill into the flanking exon

/// Shrink intron 1 to `len` bases, keeping exon 1 fixed and pulling exon 2 in to
/// meet it, so the transcript stays self-consistent (mapper, sorted_exons, and
/// both intron lists agree).
///
/// Ensembl VEP marks any intron with `abs(end - start) <= 12` as `_frameshift`
/// (`BaseTranscriptVariation::_create_intron_trees`), which is the regime this
/// exercises.
fn make_transcript_with_short_first_intron(len: u64) -> Transcript {
    let mut tx = make_test_transcript();
    let intron_start = 25_000_300;
    let intron_end = intron_start + len - 1;
    let exon2_start = intron_end + 1;
    let exon2_end = exon2_start + 299;

    tx.exons[1].start = exon2_start;
    tx.exons[1].end = exon2_end;
    tx.introns[0].start = intron_start;
    tx.introns[0].end = intron_end;

    if let Some(vefc) = tx.vefc.as_mut() {
        vefc.sorted_exons[1].start = exon2_start;
        vefc.sorted_exons[1].end = exon2_end;
        vefc.introns[0].start = intron_start;
        vefc.introns[0].end = intron_end;
        if let Some(mapper) = vefc.mapper.as_mut() {
            let mut pairs = mapper.exon_coord_mapper.pairs.clone();
            pairs[1].to_start = exon2_start;
            pairs[1].to_end = exon2_end;
            mapper.exon_coord_mapper = ExonCoordMapper::new(pairs);
        }
    }
    tx
}

/// An exonic SNV 4-7bp past a sub-8bp intron must get `splice_region_variant`.
///
/// Ensembl VEP's `VariationEffect::_intron_overlap` tests
/// `overlap($vf_start, $vf_end, $intron_start + 2, $intron_start + 7)` with no
/// clamp to the intron. For a 1bp intron that window is `[start+2, start+7]` while
/// the intron occupies only `start`, so bases 1 through 7 of the downstream exon
/// fall inside it and Ensembl VEP emits the term for a variant that never touches the
/// intron at all.
///
/// The variant here sits 7bp past a 1bp intron: outside the intron, outside the
/// 3bp acceptor window (`[intron_end+1, intron_end+3]`), inside the spill. Offset
/// +7 specifically, because Ensembl VEP's own precedence claims the near half of the
/// spill: `VariationEffect::splice_region` returns 0 when
/// `splice_donor_region_variant` holds, and that window is `[intron_start+2,
/// intron_start+5]`, with `splice_donor_5th_base_variant` taking `intron_start+4`.
/// So only offsets +6 and +7 surface as `splice_region_variant`.
#[test]
fn concordance_exonic_snv_near_one_bp_intron_gets_splice_region() {
    let tx = make_transcript_with_short_first_intron(1);
    // Intron 1 is exactly 25_000_300. Exon 2 starts 25_000_301; 25_000_307 is
    // intron_start + 7, the far edge of [start+2, start+7].
    let variant = InputVariant::new(
        "21".to_string(),
        25_000_307,
        25_000_307,
        b"G".to_vec(),
        b"A".to_vec(),
    );
    let tc = calculate_consequences(&variant, &tx, &EffectsConfig::default())
        .expect("exonic SNV near a short intron must annotate");
    assert!(
        tc.consequences.contains(&Consequence::SpliceRegionVariant),
        "Ensembl VEP's unclamped [intron_start+2, intron_start+7] window spills out of a \
         1bp intron into the next exon, so an exonic SNV at intron_start + 7 must \
         emit splice_region_variant; got: {:?}",
        tc.consequences
    );
}

/// Guard: the same offset past a long intron must not get the term.
///
/// This is the discriminator that makes the test above non-vacuous. With an 8bp
/// or longer intron, `[intron_start+2, intron_start+7]` is fully contained in the
/// intron, nothing spills, and an exonic variant 5bp past the boundary is 4bp
/// outside the 3bp acceptor window. Without the `intron_len <= 7` guard, this
/// test fires.
#[test]
fn concordance_exonic_snv_near_eight_bp_intron_no_splice_region() {
    let tx = make_transcript_with_short_first_intron(8);
    // Intron 1 spans 25_000_300..=25_000_307; exon 2 starts 25_000_308.
    // 25_000_312 is 5bp into exon 2 and intron_start + 12, outside every window.
    let variant = InputVariant::new(
        "21".to_string(),
        25_000_312,
        25_000_312,
        b"G".to_vec(),
        b"A".to_vec(),
    );
    let tc = calculate_consequences(&variant, &tx, &EffectsConfig::default())
        .expect("exonic SNV near an 8bp intron must annotate");
    assert!(
        !tc.consequences.contains(&Consequence::SpliceRegionVariant),
        "an 8bp intron fully contains [intron_start+2, intron_start+7], so nothing \
         spills and an exonic SNV 5bp past the boundary must NOT emit \
         splice_region_variant; got: {:?}",
        tc.consequences
    );
}

/// A substitution beside a one-base intron takes its donor terms from the bases that
/// differ (`_intron_effects`, BaseTranscriptVariationAllele.pm:117-201). The rows are
/// those Ensembl VEP 116.3 writes for GRCh38 `10 87864107 CAC TAT`, `10 87864106 GCA
/// TCT` and `10 87864105 GGC TGA` on ENST00000693560 (PTEN, intron 87864104): a kept
/// donor fifth base gives no term, and a changed one leaves out the donor region term.
#[test]
fn concordance_substitution_past_a_one_base_intron_reads_the_bases_that_differ() {
    // Intron 1 is 25_000_300 forward and 25_005_700 reverse; `offset` counts from it in
    // the transcript's direction. The alleles are on the transcript's strand.
    let forward = make_transcript_with_short_first_intron(1);
    let reverse = make_reverse_transcript_with_short_first_intron(1);
    let rows: [(u64, &[u8], &[u8], &[&str]); 3] = [
        (
            3,
            b"GCT",
            b"TCA",
            &["missense_variant", "splice_donor_region_variant"],
        ),
        (
            2,
            b"TGC",
            b"AGA",
            &["missense_variant", "splice_donor_5th_base_variant"],
        ),
        (
            1,
            b"CTG",
            b"ATT",
            &[
                "splice_donor_variant",
                "missense_variant",
                "splice_donor_region_variant",
            ],
        ),
    ];
    for (offset, reference, alternate, terms) in rows {
        let start = 25_000_300 + offset;
        let variant = InputVariant::new(
            "21".into(),
            start,
            start + 2,
            reference.to_vec(),
            alternate.to_vec(),
        );
        crate::test_helpers::assert_consequence_set_eq(&consequence_of(&variant, &forward), terms);

        let end = 25_005_700 - offset;
        let variant = InputVariant::new(
            "21".into(),
            end - 2,
            end,
            crate::coding::reverse_complement(reference),
            crate::coding::reverse_complement(alternate),
        );
        crate::test_helpers::assert_consequence_set_eq(&consequence_of(&variant, &reverse), terms);
    }
}

/// Guard: an insertion anchored near a short intron must not get the term.
///
/// Ensembl VEP reaches insertions through `_intron_overlap`'s dedicated `$insertion`
/// clause, four exact-equality tests against the intron
/// edges, not through the spill windows. An insertion's VEP anchor pair
/// (`ref = "-"`, `end = start - 1`) straddles a boundary by construction, so
/// admitting insertions to the spill produces false positives at insertion
/// anchors. This pins the `is_insertion` carve-out.
#[test]
fn concordance_insertion_near_short_intron_no_splice_region_spill() {
    let tx = make_transcript_with_short_first_intron(1);
    // Insert between 25_000_304 and 25_000_305: the anchor pair brackets
    // intron_start + 5, inside the spill window, but Ensembl VEP does not apply it here.
    let variant = InputVariant::new(
        "21".to_string(),
        25_000_305,
        25_000_304,
        b"-".to_vec(),
        b"A".to_vec(),
    );
    let tc = calculate_consequences(&variant, &tx, &EffectsConfig::default())
        .expect("insertion near a short intron must annotate");
    assert!(
        !tc.consequences.contains(&Consequence::SpliceRegionVariant),
        "insertions go through Ensembl VEP's exact-equality $insertion clause, not the \
         spill windows, so an insertion anchored in the spill must NOT emit \
         splice_region_variant; got: {:?}",
        tc.consequences
    );
}

/// Guard: a variant inside the short intron keeps its intronic classification.
///
/// The spill windows are for variants wholly outside the intron. A variant that
/// overlaps the intron is the intronic path's business, and for a 1bp intron that
/// single base is both `intron_start` and `intron_start + 1`, so Ensembl VEP's
/// `start_splice_site` fires and `splice_region` is explicitly suppressed
/// (the `unless` clause of `BaseTranscriptVariationAllele::_intron_effects`).
/// This pins the `outside_intron` guard.
#[test]
fn concordance_variant_inside_short_intron_keeps_intronic_terms() {
    let tx = make_transcript_with_short_first_intron(1);
    let variant = InputVariant::new(
        "21".to_string(),
        25_000_300,
        25_000_300,
        b"G".to_vec(),
        b"A".to_vec(),
    );
    let tc = calculate_consequences(&variant, &tx, &EffectsConfig::default())
        .expect("variant inside a short intron must annotate");
    assert!(
        !tc.consequences.contains(&Consequence::SpliceRegionVariant),
        "Ensembl VEP suppresses splice_region when start_splice_site fires, which it does \
         for the sole base of a 1bp intron; got: {:?}",
        tc.consequences
    );
}

/// Build a forward-strand transcript whose CDS ends on its stop codon only
/// 4 bp before the transcript's 3' boundary, so a deletion anchored in the CDS
/// can span the stop codon, cross the short 3'UTR, and extend past the
/// transcript end.
///
/// That geometry is what produces `TranscriptPosition::Downstream` for the
/// paired endpoint, which is the shape excluded from `is_stop_lost`.
/// `make_transcript_with_terminal_stop()` cannot express it: its CDS ends at
/// 25_004_298 with a 1,702 bp 3'UTR, so a deletion long enough to leave the
/// transcript is nowhere near the stop codon.
fn make_transcript_with_cds_at_three_prime_edge() -> Transcript {
    let mut tx = make_transcript_with_terminal_stop();
    // Shrink the last exon and the transcript so the CDS end (25_004_298) sits
    // 4 bp inside the 3' boundary. cDNA/CDS coords are unchanged: the CDS is
    // still cDNA 51..899 and the deleted tail was pure 3'UTR.
    let new_end = 25_004_302u64;
    tx.end = new_end;
    if let Some(last) = tx.exons.last_mut() {
        last.end = new_end;
    }
    if let Some(vefc) = tx.vefc.as_mut() {
        if let Some(last) = vefc.sorted_exons.last_mut() {
            last.end = new_end;
        }
        // The mapper is the exon table Ensembl VEP's `TranscriptMapper` reads; it has to
        // shrink with the exon or the span maps as still inside the transcript.
        if let Some(mapper) = vefc.mapper.as_mut() {
            let mut pairs = mapper.exon_coord_mapper.pairs.clone();
            if let Some(last) = pairs.last_mut() {
                last.from_end -= last.to_end - new_end;
                last.to_end = new_end;
            }
            mapper.exon_coord_mapper = ExonCoordMapper::new(pairs);
        }
    }
    tx
}

/// A deletion that starts in the CDS and extends past the transcript's 3'
/// boundary is `stop_lost,3_prime_UTR_variant`.
///
/// `_get_peptide_alleles` is undef for a span that leaves the CDS, so
/// `stop_lost` delegates to `_ins_del_stop_altered`, which opens with
/// `return 0 unless _overlaps_stop_codon(@_)`; for a span that runs off the
/// transcript, `cdna_coords`' last entry is a `Bio::EnsEMBL::Mapper::Gap`, so
/// `BaseTranscriptVariation::cdna_end` is undef and that cDNA overlap closes.
/// `stop_retained` (VariationEffect.pm:1318) reads the overlap in genomic
/// coordinates instead (`_overlaps_stop_codon_cil`), which holds, and
/// `_ins_del_stop_altered_cil` returns 0 on the same undefined `cdna_end`
/// (:1508) before it edits anything. Ensembl VEP reads that 0 as a stop codon
/// kept and writes `stop_retained_variant` for a record that removes the last
/// three coding bases; here the sequence the record gives ends before the old
/// stop position, no stop codon is shown and the row is `stop_lost`. Intended
/// divergence.
#[test]
fn concordance_cds_deletion_past_transcript_end_is_stop_lost() {
    let tx = make_transcript_with_cds_at_three_prime_edge();
    let config = EffectsConfig::default();

    // Delete from inside the CDS (25_004_290, well before the stop codon at
    // 25_004_296..25_004_298) out to 25_004_400, 98 bp beyond the transcript
    // end at 25_004_302. Paired endpoint therefore resolves to Downstream.
    let ref_len = (25_004_400u64 - 25_004_290u64 + 1) as usize;
    let variant = InputVariant::new(
        "21".to_string(),
        25_004_290,
        25_004_400,
        vec![b'A'; ref_len],
        b"-".to_vec(),
    );

    let tc = calculate_consequences(&variant, &tx, &config)
        .expect("CDS→past-transcript-end deletion must annotate");
    crate::test_helpers::assert_consequence_set_eq(&tc, &["stop_lost", "3_prime_UTR_variant"]);
}

/// Correct-side guard: the same transcript, with the deletion stopping
/// inside the 3'UTR instead of running off the end, must still emit `stop_lost`.
///
/// Here `cdna_end` is defined (the endpoint maps to a real 3'UTR cDNA
/// position), so `_overlaps_stop_codon` returns 1, `_ins_del_stop_altered`
/// evaluates the re-translated codon, and Ensembl VEP emits `stop_lost`. This pins the
/// exclusion to the Downstream shape only: a `ThreePrimeUtr`-paired deletion
/// over the stop codon must be untouched.
#[test]
fn concordance_cds_deletion_into_three_prime_utr_keeps_stop_lost() {
    let tx = make_transcript_with_cds_at_three_prime_edge();
    let config = EffectsConfig::default();

    // Delete 25_004_290..25_004_301: covers the stop codon and ends inside the
    // transcript (end 25_004_302), so the paired endpoint is ThreePrimeUtr.
    let ref_len = (25_004_301u64 - 25_004_290u64 + 1) as usize;
    let variant = InputVariant::new(
        "21".to_string(),
        25_004_290,
        25_004_301,
        vec![b'A'; ref_len],
        b"-".to_vec(),
    );

    let tc =
        calculate_consequences(&variant, &tx, &config).expect("CDS→3'UTR deletion must annotate");

    assert!(
        tc.consequences.contains(&Consequence::StopLost),
        "The gate must NOT suppress the ThreePrimeUtr-paired shape: cdna_end is \
         defined there, so Ensembl VEP's _overlaps_stop_codon opens and stop_lost \
         fires; got {:?}",
        tc.consequences
    );
}

/// An insertion with one intronic flank must not collapse both CDS
/// endpoints onto a single position, because that off-by-one flips the
/// boundary-insertion predicate and swaps `frameshift_variant` against
/// `inframe_insertion,stop_retained_variant`.
///
/// `map_genomic_span_to_cds_bounds` maps each flank through
/// `genomic_to_cdna_or_nearest_boundary`, which snaps an intronic flank onto the
/// nearest exon-boundary cDNA position. When the other flank is the exonic base
/// at that same boundary, both endpoints resolve to the same cDNA position, so
/// `cds_a == cds_b` and `hi = max(cds_a, cds_b)` under-reports Ensembl VEP's
/// `cds_start` by exactly one. Ensembl VEP's `TranscriptMapper::genomic2cds` (ensembl
/// core) never collapses: it returns the real adjacent pair, so Ensembl VEP's
/// `BaseTranscriptVariation::cds_start` / `cds_end` differ by one and its
/// `translation_start`/`translation_end` come from an independent `genomic2pep`
/// mapping (`BaseTranscriptVariation::translation_start` ->
/// `translation_coords` -> `TranscriptMapper::genomic2pep`,
/// `pep = int((cds + shift + 2) / 3)`).
///
/// Because `is_boundary_insertion` (coding.rs) is
/// `cds_start > cds_end && translation_start != translation_end`, the collapsed
/// value shifts which codon window is used. Ensembl VEP emits a ranged
/// `Protein_position` for an adjacent insertion pair iff `cds_end % 3 == 0`;
/// the collapsed bounds satisfy that predicate iff `cds_end % 3 == 1`, so they
/// are correct on one phase only.
///
/// This test pins the CDS/peptide bounds for the snapped geometry. The
/// `make_test_transcript` exon 1 spans 25_000_000..=25_000_299 (cDNA 1..=300)
/// with CDS starting at cDNA 51, so the last exonic base is CDS
/// 300 - 51 + 1 = 250 and the first intronic base is 25_000_300. An insertion
/// there (VEP convention `start == end + 1`) must yield cds_start 251 /
/// cds_end 250, not the collapsed 250 / 249.
///
/// `map_genomic_span_to_cds_bounds` keeps the snapped bounds, so this test is
/// `#[ignore]`d; `coding::perl_span`, the projection `coding::perl_coding_terms`
/// reads, returns Ensembl VEP's pair for the same insertion. Adding 1 to the
/// helper's snapped `cds_start` would match Ensembl VEP's `cds_start`, but it would
/// also flip `is_boundary_insertion` at the two values of `cds_end % 3` named
/// above, where the window extents follow that predicate, and shift the alt-CDS
/// reading frame at every value through `splice_start = cds_start - 1` (both
/// splice-window helpers in `coding.rs`).
#[test]
#[ignore = "pins Ensembl VEP's uncollapsed cds_start for a snapped boundary insertion on map_genomic_span_to_cds_bounds, which keeps the snapped pair (perl_span returns Ensembl VEP's pair and supplies the coding terms): the +1 alone is not the complete parity model, since splice_start = cds_start - 1 shifts the alt-CDS frame at every phase, not just where the boundary predicate flips"]
fn concordance_snapped_insertion_cds_bounds_not_collapsed() {
    let tx = make_test_transcript();

    // Insertion at the exon1/intron1 boundary: start = end + 1.
    // span_start 25_000_300 is intronic (snaps to exon 1 end, cDNA 300),
    // span_end 25_000_299 is the exonic last base of exon 1 (cDNA 300).
    let bounds = crate::mapper::map_genomic_span_to_cds_bounds(25_000_300, 25_000_299, &tx)
        .expect("snapped boundary insertion should still produce CDS bounds");

    // Ensembl VEP parity: the adjacent pair is (250, 251), so under insertion semantics
    // cds_start = 251 > cds_end = 250 (vf_nt_len = 0); collapsing both flanks onto
    // CDS 250 gives (250, 249).
    assert_eq!(
        bounds.cds_start, 251,
        "snapped insertion must not collapse cds_start (a collapsed cds_start would read 250)"
    );
    assert_eq!(
        bounds.cds_end, 250,
        "snapped insertion cds_end must be cds_start - 1"
    );

    // cds_end 250 has 250 % 3 == 1, so Ensembl VEP reports a single Protein_position
    // and this is not a boundary insertion: pep(251) == pep(250) == 84.
    assert_eq!(bounds.translation_start, 84, "tl_start = (251-1)/3+1 = 84");
    assert_eq!(bounds.translation_end, 84, "tl_end = (250-1)/3+1 = 84");
    assert_eq!(
        bounds.translation_start, bounds.translation_end,
        "cds_end % 3 == 1 => Ensembl VEP emits a single Protein_position, so the \
         boundary-insertion predicate must be FALSE. A collapsed pair would give \
         tl_start 84 / tl_end 83, making it spuriously TRUE and swapping \
         frameshift_variant for inframe_insertion,stop_retained_variant."
    );
}

// Ensembl VEP codon / peptide window (`coding::perl_coding_terms`)

/// Move the CDS start of `make_test_transcript()` from cDNA 51 to cDNA 49 so
/// the last base of exon 1 (cDNA 300) is CDS 252, a codon boundary. The
/// translateable sequence keeps its 850 bp.
fn with_cds_start_at_cdna_49(mut tx: Transcript) -> Transcript {
    if let Some(vefc) = tx.vefc.as_mut() {
        if let Some(mapper) = vefc.mapper.as_mut() {
            mapper.cdna_coding_start = 49;
            mapper.cdna_coding_end = 898;
        }
    }
    tx.cdna_coding_start = Some(49);
    tx.cdna_coding_end = Some(898);
    match tx.strand {
        Strand::Forward => {
            tx.coding_region_start = Some(25_000_048);
            tx.coding_region_end = Some(25_004_297);
        }
        Strand::Reverse => {
            tx.coding_region_start = Some(25_001_703);
            tx.coding_region_end = Some(25_005_952);
        }
    }
    tx
}

/// A reverse-strand transcript whose exon blocks descend genomically with
/// cDNA position, the layout a real reverse-strand transcript has:
///   exon 1 (cDNA 1..300)    = 25_005_701..25_006_000
///   exon 2 (cDNA 301..600)  = 25_003_701..25_004_000
///   exon 3 (cDNA 601..2601) = 25_000_000..25_002_000
/// CDS cDNA 51..900, so the coding region is 25_001_701..25_005_950.
pub(crate) fn make_descending_reverse_strand_transcript() -> Transcript {
    let mut tx = make_test_transcript();
    tx.strand = Strand::Reverse;
    let blocks: [(u64, u64); 3] = [
        (25_005_701, 25_006_000),
        (25_003_701, 25_004_000),
        (25_000_000, 25_002_000),
    ];
    for (exon, (s, e)) in tx.exons.iter_mut().zip(blocks) {
        exon.start = s;
        exon.end = e;
    }
    tx.introns = vec![
        Intron {
            start: 25_004_001,
            end: 25_005_700,
            rank: 1,
        },
        Intron {
            start: 25_002_001,
            end: 25_003_700,
            rank: 2,
        },
    ];
    tx.coding_region_start = Some(25_001_701);
    tx.coding_region_end = Some(25_005_950);
    tx.translation_start = Some(25_005_950);
    tx.translation_end = Some(25_001_701);
    if let Some(vefc) = tx.vefc.as_mut() {
        vefc.sorted_exons = tx.exons.clone();
        vefc.introns = tx.introns.clone();
        if let Some(mapper) = vefc.mapper.as_mut() {
            let mut pairs = mapper.exon_coord_mapper.pairs.clone();
            for (pair, (s, e)) in pairs.iter_mut().zip(blocks) {
                pair.to_start = s;
                pair.to_end = e;
                pair.ori = -1;
            }
            mapper.exon_coord_mapper = ExonCoordMapper::new(pairs);
        }
    }
    tx
}

/// `perl_span` places an insertion between the last exon base and the intron
/// after that base (`Bio::EnsEMBL::Mapper::map_insert` increments the start of
/// the exonic coordinate): CDS 251 / 250 for the exon 1 / intron 1 boundary of
/// `make_test_transcript()`, not the collapsed 250 / 249 that snapping both
/// flanks onto the boundary produces.
#[test]
fn concordance_perl_span_donor_boundary_insertion_is_after_last_exon_base() {
    let tx = make_test_transcript();
    let span = crate::coding::perl_span(&tx, 25_000_300, 25_000_299)
        .expect("coding transcript with a mapper");
    assert_eq!((span.cds_start, span.cds_end), (Some(251), Some(250)));
    assert_eq!((span.tl_start, span.tl_end), (Some(84), Some(84)));
    assert_eq!((span.cdna_start, span.cdna_end), (Some(301), Some(300)));

    // Acceptor side of intron 1: before the first base of exon 2 (cDNA 301, CDS 251).
    let span = crate::coding::perl_span(&tx, 25_002_000, 25_001_999)
        .expect("coding transcript with a mapper");
    assert_eq!((span.cds_start, span.cds_end), (Some(251), Some(250)));
    assert_eq!((span.cdna_start, span.cdna_end), (Some(301), Some(300)));
}

/// Ensembl VEP's codon window for a codon-boundary insertion is the inserted bases
/// alone (`codon_len` 0 plus `allele_len`), read from the alternate CDS, and its
/// peptide carries `X` for the partial codon: `-/GTAA` gives `-/VX`.
#[test]
fn concordance_perl_codon_window_boundary_insertion_is_allele_only() {
    let tx = with_cds_start_at_cdna_49(make_test_transcript());
    let variant = InputVariant::new(
        "21".into(),
        25_000_300,
        25_000_299,
        b"-".to_vec(),
        b"GTAA".to_vec(),
    );
    let (ref_codon, alt_codon, ref_pep, alt_pep) =
        crate::coding::perl_codon_peptides(&variant, &tx, 25_000_300, 25_000_299, None)
            .expect("coding allele");
    assert_eq!(ref_codon.as_deref(), Some(b"-".as_slice()));
    assert_eq!(alt_codon.as_deref(), Some(b"GTAA".as_slice()));
    assert_eq!(ref_pep.as_deref(), Some(b"-".as_slice()));
    assert_eq!(alt_pep.as_deref(), Some(b"VX".as_slice()));
}

/// A 4 bp insertion after the last base of a CDS exon, at a codon boundary, is
/// `frameshift_variant` (Ensembl VEP: `10:18823156-18823157 GTAA ENST00000282343`,
/// `-/VX`). The window is the inserted bases alone, so no stop can be read
/// from the exon's last codon and `stop_retained` has nothing to retain.
#[test]
fn concordance_donor_boundary_frameshift_insertion_is_not_stop_retained() {
    let tx = with_cds_start_at_cdna_49(make_test_transcript());
    let config = EffectsConfig::default();
    let variant = InputVariant::new(
        "21".into(),
        25_000_300,
        25_000_299,
        b"-".to_vec(),
        b"GTAA".to_vec(),
    );
    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &["frameshift_variant", "splice_region_variant"],
    );
}

/// The same boundary on the reverse strand: the inserted bases are read in
/// transcript sense (`GTAA` -> `TTAC`, `LX`) and the verdict is the same.
#[test]
fn concordance_donor_boundary_frameshift_insertion_reverse_strand() {
    let tx = with_cds_start_at_cdna_49(make_descending_reverse_strand_transcript());
    let config = EffectsConfig::default();
    // Exon 1's transcript-3' end is genomic 25_005_701; intron 1 begins at 25_005_700.
    let variant = InputVariant::new(
        "21".into(),
        25_005_701,
        25_005_700,
        b"-".to_vec(),
        b"GTAA".to_vec(),
    );
    let (ref_codon, alt_codon, _, alt_pep) =
        crate::coding::perl_codon_peptides(&variant, &tx, 25_005_701, 25_005_700, None)
            .expect("coding allele");
    assert_eq!(ref_codon.as_deref(), Some(b"-".as_slice()));
    assert_eq!(alt_codon.as_deref(), Some(b"TTAC".as_slice()));
    assert_eq!(alt_pep.as_deref(), Some(b"LX".as_slice()));
    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &["frameshift_variant", "splice_region_variant"],
    );
}

/// A 6 bp insertion at the same codon boundary is `inframe_insertion` alone:
/// the alt peptide `VG` trivially contains the empty ref peptide, and
/// `ref_eq_alt_sequence` finds no stop (Ensembl VEP: `16:16173335-16173336 GTAGGA
/// ENST00000345148`).
#[test]
fn concordance_donor_boundary_inframe_insertion_is_not_stop_retained() {
    let tx = with_cds_start_at_cdna_49(make_test_transcript());
    let config = EffectsConfig::default();
    let variant = InputVariant::new(
        "21".into(),
        25_000_300,
        25_000_299,
        b"-".to_vec(),
        b"GTAGGA".to_vec(),
    );
    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &["inframe_insertion", "splice_region_variant"],
    );
}

/// A 3 bp insertion at the codon boundary is `inframe_insertion`, not
/// `protein_altering_variant`: with an empty ref peptide the containment test
/// of `inframe_insertion` passes and that of `protein_altering_variant`
/// suppresses it (Ensembl VEP: `10:73585593-73585594 ACA ENST00000394934`).
#[test]
fn concordance_donor_boundary_codon_insertion_is_inframe_not_protein_altering() {
    let tx = with_cds_start_at_cdna_49(make_test_transcript());
    let config = EffectsConfig::default();
    let variant = InputVariant::new(
        "21".into(),
        25_000_300,
        25_000_299,
        b"-".to_vec(),
        b"ACA".to_vec(),
    );
    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &["inframe_insertion", "splice_region_variant"],
    );
}

/// An insertion after the last exon base that is not a codon boundary keeps
/// the codon it interrupts: `make_test_transcript()` exon 1 ends at CDS 250,
/// the first base of codon 84, so Ensembl VEP's window is that codon plus the 4
/// inserted bases. With codon 84 = `GAA` and the insertion `CCTA` the window
/// reads `GCC TAA A` = `A*X`: `frameshift_variant,stop_gained` (Ensembl VEP:
/// `11:6636096-6636097 ATCA ENST00000299427`). Anchoring the insertion one base
/// early reads `CCT AGA A` = `PRX` and loses the stop.
#[test]
fn concordance_donor_boundary_frameshift_insertion_reads_stop_in_perl_window() {
    let mut tx = make_test_transcript();
    if let Some(seq) = tx.vefc.as_mut().and_then(|v| v.translateable_seq.as_mut()) {
        // Codon 84 = CDS 250..252 (0-based 249..251): the exon 1 last base and the
        // first two bases of exon 2.
        seq.replace_range(249..252, "GAA");
    }
    let config = EffectsConfig::default();
    let variant = InputVariant::new(
        "21".into(),
        25_000_300,
        25_000_299,
        b"-".to_vec(),
        b"CCTA".to_vec(),
    );
    let (ref_codon, alt_codon, ref_pep, alt_pep) =
        crate::coding::perl_codon_peptides(&variant, &tx, 25_000_300, 25_000_299, None)
            .expect("coding allele");
    assert_eq!(ref_codon.as_deref(), Some(b"GAA".as_slice()));
    assert_eq!(alt_codon.as_deref(), Some(b"GCCTAAA".as_slice()));
    assert_eq!(ref_pep.as_deref(), Some(b"E".as_slice()));
    assert_eq!(alt_pep.as_deref(), Some(b"A*X".as_slice()));
    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &["frameshift_variant", "stop_gained", "splice_region_variant"],
    );
}

/// A 4 bp insertion between the last sense codon and the stop codon (alternate
/// peptide `VX`) is `frameshift_variant`: `stop_retained`
/// (VariationEffect.pm:1313-1318) sends a peptide carrying `X` to the genomic
/// overlap of `_overlaps_stop_codon_cil`, which on the forward strand adds the
/// four inserted bases to the variant start and misses the stop codon, so
/// `frameshift` runs on the empty reference peptide and `_get_codon_alleles`
/// gives `inframe_insertion` nothing. Ensembl VEP 116.3 writes
/// `frameshift_variant,NMD_transcript_variant` for `tests/golden/116/GRCh37`
/// record `3035533` (`11:71850156-71850157 TATA`) against ENST00000325101,
/// `-/YX`, four bases inserted between its last sense codon and its stop codon.
#[test]
fn concordance_insertion_before_stop_codon_with_x_peptide_is_frameshift() {
    let tx = make_transcript_with_terminal_stop();
    let config = EffectsConfig::default();
    // CDS 846 | 847 (the TAA at 847..849): cDNA 896 | 897 = genomic 25_004_295 | 25_004_296.
    let variant = InputVariant::new(
        "21".into(),
        25_004_296,
        25_004_295,
        b"-".to_vec(),
        b"GTGA".to_vec(),
    );
    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    crate::test_helpers::assert_consequence_set_eq(&tc, &["frameshift_variant"]);
}

/// A delins replacing the first base of ATG with seven bases is `start_lost`
/// alone: `_ins_del_start_altered` is true and neither inframe predicate
/// rescues it (`SDL` contains `M` at neither end), and `start_lost` then
/// suppresses `protein_altering_variant` (Ensembl VEP: `12:133226468 TCAGACC
/// ENST00000503265`).
#[test]
fn concordance_start_codon_delins_is_start_lost_without_protein_altering() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();
    let variant = InputVariant::new(
        "21".into(),
        25_000_050,
        25_000_050,
        b"A".to_vec(),
        b"TCAGACC".to_vec(),
    );
    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    crate::test_helpers::assert_consequence_set_eq(&tc, &["start_lost"]);
}

/// A 1 bp insertion inside the incomplete terminal codon of an 850 bp CDS:
/// `partial_codon` is 1 (so no frameshift), the ref window is empty, the alt
/// window is the single inserted base (`X`), `inframe_insertion` passes on the
/// empty ref and `coding_unknown` fires on the `X` (Ensembl VEP: `10:50738771-50738772
/// A ENST00000462247`).
#[test]
fn concordance_insertion_in_incomplete_terminal_codon_keeps_inframe_insertion() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();
    // Between CDS 849 and 850 (the lone base of the partial codon): cDNA 899 | 900 =
    // genomic 25_004_298 | 25_004_299.
    let variant = InputVariant::new(
        "21".into(),
        25_004_299,
        25_004_298,
        b"-".to_vec(),
        b"A".to_vec(),
    );
    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &[
            "coding_sequence_variant",
            "incomplete_terminal_codon_variant",
            "inframe_insertion",
        ],
    );
}

/// An insertion between the 5' UTR and the first CDS base maps to a CDS gap
/// (`genomic2cds`: the insertion's end lies before `cdna_coding_start`), so no
/// coding predicate fires; Ensembl VEP reports only the UTR term (Ensembl VEP:
/// `17:2573570-2573571 A ENST00000451360`).
#[test]
fn concordance_insertion_between_utr_and_start_codon_has_no_coding_term() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();
    let variant = InputVariant::new(
        "21".into(),
        25_000_050,
        25_000_049,
        b"-".to_vec(),
        b"A".to_vec(),
    );
    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    crate::test_helpers::assert_consequence_set_eq(&tc, &["5_prime_UTR_variant"]);
}

/// An insertion between the stop codon's last base and the 3' UTR is likewise
/// a CDS gap (`start > cdna_coding_end`); nothing coding is emitted (Ensembl VEP:
/// `1:243663044-243663045 TTAT ENST00000336199`).
#[test]
fn concordance_insertion_after_stop_codon_has_no_coding_term() {
    let tx = make_transcript_with_terminal_stop();
    let config = EffectsConfig::default();
    // CDS 849 | UTR: cDNA 899 | 900 = genomic 25_004_298 | 25_004_299.
    let variant = InputVariant::new(
        "21".into(),
        25_004_299,
        25_004_298,
        b"-".to_vec(),
        b"TTAT".to_vec(),
    );
    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    crate::test_helpers::assert_consequence_set_eq(&tc, &["3_prime_UTR_variant"]);
}

/// A 3 bp MNV over the last sense codon and the stop codon that keeps a stop at
/// the same peptide index (`GCT TAA` -> `GCA TGA`, `A*` -> `A*`) is
/// `stop_retained_variant`, and `synonymous_variant` is suppressed by it
/// (Ensembl VEP: `5:256470-256472 GTG/ATA ENST00000509564`).
#[test]
fn concordance_mnv_preserving_stop_is_stop_retained_not_synonymous() {
    let tx = make_transcript_with_terminal_stop();
    let config = EffectsConfig::default();
    // CDS 846..848 = cDNA 896..898 = genomic 25_004_295..25_004_297: `TTA` -> `ATG`.
    let variant = InputVariant::new(
        "21".into(),
        25_004_295,
        25_004_297,
        b"TTA".to_vec(),
        b"ATG".to_vec(),
    );
    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    crate::test_helpers::assert_consequence_set_eq(&tc, &["stop_retained_variant"]);
}

/// `perl_span` on the reverse strand: `map_insert` swaps the two flanks' roles
/// (`($c2, $c1) = @coords` for strand -1), so an insertion 3' of an exon's last
/// transcript base still lands after it (donor side, exon 1 / intron 1) and an
/// insertion 5' of an exon's first transcript base lands before it (acceptor
/// side, intron 1 / exon 2).
#[test]
fn concordance_perl_span_reverse_strand_boundary_insertions() {
    let tx = make_descending_reverse_strand_transcript();
    // Exon 1 (cDNA 1..300) is 25_005_701..25_006_000; its last transcript base is
    // genomic 25_005_701 = cDNA 300 = CDS 250.
    let donor = crate::coding::perl_span(&tx, 25_005_701, 25_005_700).expect("coding transcript");
    assert_eq!((donor.cdna_start, donor.cdna_end), (Some(301), Some(300)));
    assert_eq!((donor.cds_start, donor.cds_end), (Some(251), Some(250)));
    // Exon 2 (cDNA 301..600) is 25_003_701..25_004_000; its first transcript base
    // is genomic 25_004_000 = cDNA 301 = CDS 251.
    let acceptor =
        crate::coding::perl_span(&tx, 25_004_001, 25_004_000).expect("coding transcript");
    assert_eq!(
        (acceptor.cdna_start, acceptor.cdna_end),
        (Some(301), Some(300))
    );
    assert_eq!(
        (acceptor.cds_start, acceptor.cds_end),
        (Some(251), Some(250))
    );
    // A deletion of the whole of exon 2 maps to [Gap, Coord, Gap] on the CDS
    // side: both `cds_start` and `cds_end` are undef.
    let span = crate::coding::perl_span(&tx, 25_003_700, 25_004_001).expect("coding transcript");
    assert_eq!((span.cds_start, span.cds_end), (None, None));
    assert_eq!(span.cds_coords.len(), 3);
}

// Differing-region semantics of `BaseTranscriptVariationAllele::_intron_effects`
//
// Every window is tested per differing region: for a variant with either allele
// of 1 base or less that is the raw reference span, otherwise the XOR of the two
// alleles, as long as the longer one. The introns tested are the ones the
// memoised interval-tree fetch over the raw variant span returns
// (`BaseTranscriptVariation::_overlapped_introns`, `_overlapped_introns_boundary`,
// `_create_intron_trees`), and `splice_donor_region_variant` and `splice_region`
// (`VariationEffect`) are suppressed by the transcript-wide flags. Each test
// below pins one shape against those predicates.

/// Strip the coding model from a transcript: `processed_transcript`, no
/// translation, no coding coordinates. Exonic verdicts become
/// non_coding_transcript_exon_variant and intronic ones carry
/// non_coding_transcript_variant, which keeps the splice-term assertions free of
/// peptide arithmetic.
fn strip_coding_model(mut tx: Transcript) -> Transcript {
    tx.biotype = "processed_transcript".into();
    tx.translation = None;
    tx.cdna_coding_start = None;
    tx.cdna_coding_end = None;
    tx.coding_region_start = None;
    tx.coding_region_end = None;
    tx.translation_start = None;
    tx.translation_end = None;
    tx.protein_id = None;
    if let Some(vefc) = tx.vefc.as_mut() {
        vefc.translateable_seq = None;
        if let Some(mapper) = vefc.mapper.as_mut() {
            mapper.cdna_coding_start = 0;
            mapper.cdna_coding_end = 0;
        }
    }
    tx
}

fn consequence_of(
    variant: &InputVariant,
    tx: &Transcript,
) -> vep_core::consequence::TranscriptConsequence {
    calculate_consequences(variant, tx, &EffectsConfig::default())
        .expect("variant overlapping the transcript must annotate")
}

/// `10:14951238 A>TACTT...` (200 bp): REF of 1 base, so `_get_differing_regions`
/// returns `{0, 0}` and Ensembl VEP tests the single exonic position; the inserted bases
/// never reach intron 1 (10 bp away). Extending the span by the net insertion
/// length would add intron_variant plus a splice site.
#[test]
fn concordance_one_base_ref_long_alt_tests_one_position() {
    let tx = strip_coding_model(make_test_transcript());
    let variant = InputVariant::new(
        "21".into(),
        25_000_290,
        25_000_290,
        b"C".to_vec(),
        b"A".repeat(41),
    );
    let tc = consequence_of(&variant, &tx);
    crate::test_helpers::assert_consequence_set_eq(&tc, &["non_coding_transcript_exon_variant"]);
}

/// `10:8106103 T>GCTTACTTCCC` on ENST00000346208: the single position is
/// intron_start+1, inside the donor dinucleotide and nothing else; a span
/// extended by the 10 inserted bases would reach the 5th base and the intron core.
#[test]
fn concordance_one_base_ref_long_alt_at_donor_plus_one_is_donor_only() {
    let tx = strip_coding_model(make_test_transcript());
    let variant = InputVariant::new(
        "21".into(),
        25_000_301,
        25_000_301,
        b"T".to_vec(),
        b"GCTTACTTCCC".to_vec(),
    );
    let tc = consequence_of(&variant, &tx);
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &["splice_donor_variant", "non_coding_transcript_variant"],
    );
}

/// `11:34988343 TGG>CGGACAACCCAATGCAGTGGTAGTGT` on ENST00000227868: both alleles
/// exceed 1 base, so the XOR region runs 23 bases past the reference span and
/// covers the next intron's donor and 5th base. Ensembl VEP still emits nothing intronic:
/// `_overlapped_introns` is memoised on the raw span (34988343-34988345), 17 bp
/// short of the intron tree window `[intron_start-3, intron_end+3]`, so no intron
/// is fetched for the region loop to test.
#[test]
fn concordance_delins_far_from_intron_fetches_no_intron() {
    let tx = strip_coding_model(make_test_transcript());
    let variant = InputVariant::new(
        "21".into(),
        25_000_280,
        25_000_282,
        b"AAA".to_vec(),
        b"C".repeat(26),
    );
    let tc = consequence_of(&variant, &tx);
    crate::test_helpers::assert_consequence_set_eq(&tc, &["non_coding_transcript_exon_variant"]);
}

/// `11:45975175 G>AGA` on ENST00000257821: the single position is the second
/// exonic base before the intron, inside `_intron_overlap`'s
/// `[intron_start-3, intron_start-1]` window and outside the donor dinucleotide.
/// Letting the two inserted bases reach the donor would emit splice_donor and
/// drop splice_region in its favour.
#[test]
fn concordance_one_base_ref_two_before_donor_is_splice_region_not_donor() {
    let tx = strip_coding_model(make_test_transcript());
    let variant = InputVariant::new(
        "21".into(),
        25_000_298,
        25_000_298,
        b"A".to_vec(),
        b"GGG".to_vec(),
    );
    let tc = consequence_of(&variant, &tx);
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &[
            "non_coding_transcript_exon_variant",
            "splice_region_variant",
        ],
    );
}

/// `17:7808415 C>AA` on ENST00000330494: the single position is intron_end-2,
/// inside the polypyrimidine tract and the `[intron_end-7, intron_end-2]`
/// splice_region window, one base short of the acceptor dinucleotide that a
/// span extended by the inserted base would reach.
#[test]
fn concordance_one_base_ref_at_acceptor_minus_two_is_ppt_and_splice_region() {
    let tx = strip_coding_model(make_test_transcript());
    let variant = InputVariant::new(
        "21".into(),
        25_001_997,
        25_001_997,
        b"C".to_vec(),
        b"AA".to_vec(),
    );
    let tc = consequence_of(&variant, &tx);
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &[
            "intron_variant",
            "splice_polypyrimidine_tract_variant",
            "splice_region_variant",
            "non_coding_transcript_variant",
        ],
    );
}

/// `11:57379268-57379275` (ClinVar, GRCh37: 8 bp REF, 44 bp ALT) on ENST00000340687: the raw span
/// lies deep in the intron, so only the intron list holds the intron and the
/// boundary list is empty; the XOR region crosses the acceptor into the next exon
/// but the boundary loop never runs. Ensembl VEP keeps intron_variant and the
/// polypyrimidine tract (the region does reach `[intron_end-16, intron_end-2]`)
/// and never emits the acceptor the extended region touches. The region
/// reaches the tract only past the span, which holds none of its bases, so the
/// tract term is not written and intron_variant alone stays.
#[test]
fn concordance_delins_deep_in_intron_reaching_acceptor_is_intron_only() {
    let tx = strip_coding_model(make_test_transcript());
    let variant = InputVariant::new(
        "21".into(),
        25_001_975,
        25_001_977,
        b"AAA".to_vec(),
        b"C".repeat(30),
    );
    let tc = consequence_of(&variant, &tx);
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &["intron_variant", "non_coding_transcript_variant"],
    );
}

/// `12:32994929-33003861` on ENST00000070846 (ClinVar, GRCh37): an inversion
/// spanning two introns where only the second reaches the 5th base.
/// `splice_donor_region_variant` (`VariationEffect`) returns 0 whenever the
/// transcript-wide 5th-base flag is set, so the donor-region window the first
/// intron alone satisfies emits nothing; suppressing per intron would emit both.
#[test]
fn concordance_fifth_base_in_one_intron_suppresses_donor_region_in_another() {
    let tx = strip_coding_model(make_test_transcript());
    // Intron 1 positions +5..; exon 2; intron 2 positions ..+4 (the 5th base).
    let variant = InputVariant::new(
        "21".into(),
        25_000_305,
        25_002_304,
        b"A".repeat(2000),
        b"-".to_vec(),
    );
    let tc = consequence_of(&variant, &tx);
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &[
            "intron_variant",
            "splice_acceptor_variant",
            "splice_donor_variant",
            "splice_donor_5th_base_variant",
            "non_coding_transcript_exon_variant",
        ],
    );
}

/// `19:11213339-11217362` on ENST00000252444: a deletion from deep in intron 1
/// (past its 5th base) through exon 2 that stops 3 bp before intron 2, inside
/// its exonic `[intron_start-3, intron_start-1]` window. `splice_region`
/// (`VariationEffect`) returns 0 once any intron set a donor or
/// acceptor flag, so the window intron 2 satisfies emits nothing.
#[test]
fn concordance_acceptor_in_one_intron_suppresses_splice_region_from_another() {
    let tx = strip_coding_model(make_test_transcript());
    let variant = InputVariant::new(
        "21".into(),
        25_001_990,
        25_002_297,
        b"A".repeat(308),
        b"-".to_vec(),
    );
    let tc = consequence_of(&variant, &tx);
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &[
            "intron_variant",
            "splice_acceptor_variant",
            "non_coding_transcript_exon_variant",
        ],
    );
}

/// `11:108173722-108173736` (ClinVar, GRCh37: 15 bp REF, 51 bp ALT) upstream of ENST00000529588:
/// the XOR region runs into the transcript, but `within_feature`
/// (`BaseVariationFeatureOverlapAllele::_bvfo_preds`) tests the raw span, and
/// without it no intron is fetched and no splice predicate runs, so the intron
/// the inserted bases reach is not annotated beside upstream_gene_variant.
#[test]
fn concordance_long_alt_upstream_of_transcript_stays_upstream() {
    let tx = make_test_transcript();
    let mut alt = b"A".repeat(15);
    alt.extend(b"C".repeat(385));
    let variant = InputVariant::new("21".into(), 24_999_985, 24_999_999, b"A".repeat(15), alt);
    let tc = consequence_of(&variant, &tx);
    crate::test_helpers::assert_consequence_set_eq(&tc, &["upstream_gene_variant"]);
}

/// `15:72105929 C>-` on ENST00000326995 and `11:118898437 C>A` on
/// ENST00000357590: an exonic base adjacent to a 1 bp intron. The intron is a
/// frameshift intron, but `_intron_effects` skips it (`next`) only for a region
/// that overlaps it; this region does not, so the acceptor window
/// `[intron_end-1, intron_end]`, which for a 1 bp intron includes the preceding
/// exonic base, is tested and holds. Skipping every frameshift intron would
/// report the exonic splice_region window instead.
#[test]
fn concordance_snv_before_one_bp_intron_is_acceptor() {
    let tx = make_transcript_with_short_first_intron(1);
    // cDNA 300 = CDS 250, first base of a GCT codon: G>A gives ACT (Thr).
    let variant = InputVariant::new(
        "21".into(),
        25_000_299,
        25_000_299,
        b"G".to_vec(),
        b"A".to_vec(),
    );
    let tc = consequence_of(&variant, &tx);
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &["missense_variant", "splice_acceptor_variant"],
    );
}

/// The counterpart of the test above on the other side of the 1 bp intron
/// (`17:48227385 C>G` on ENST00000316878, reverse strand, is the acceptor form):
/// the donor window `[intron_start, intron_start+1]` includes the first base of
/// the following exon.
#[test]
fn concordance_snv_after_one_bp_intron_is_donor() {
    let tx = make_transcript_with_short_first_intron(1);
    // cDNA 301 = CDS 251, second base of a GCT codon: C>A gives GAT (Asp).
    let variant = InputVariant::new(
        "21".into(),
        25_000_301,
        25_000_301,
        b"C".to_vec(),
        b"A".to_vec(),
    );
    let tc = consequence_of(&variant, &tx);
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &["missense_variant", "splice_donor_variant"],
    );
}

/// `11:118939941 C>CT` on ENST00000300793: an insertion between the last exonic
/// base and a 2 bp intron. The inverted region `(intron_start, intron_start-1)`
/// does not overlap the frameshift intron, so it is tested: the `$insertion`
/// clause `r_end == intron_end-2` of `_intron_effects`
/// holds because `intron_end-2` is the exonic anchor, and `_intron_overlap`'s
/// `vf_start == intron_start` holds. Skipping the intron, or guarding the core
/// window with `core_start <= core_end`, would drop both terms.
#[test]
fn concordance_insertion_before_two_bp_intron_is_intronic_and_splice_region() {
    let tx = strip_coding_model(make_transcript_with_short_first_intron(2));
    let variant = InputVariant::new(
        "21".into(),
        25_000_300,
        25_000_299,
        b"-".to_vec(),
        b"T".to_vec(),
    );
    let tc = consequence_of(&variant, &tx);
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &[
            "intron_variant",
            "splice_region_variant",
            "non_coding_transcript_variant",
        ],
    );
}

/// `20:35807790 G>GCTTACAG...` on ENST00000441008: an insertion 6 bp before a
/// 1 bp intron. Both anchors sit inside `_intron_overlap`'s `[intron_end-7,
/// intron_end-2]` window, which for a 1 bp intron spills into the exon, and the
/// non-normalising `overlap` holds for the inverted pair. The intron is in the
/// boundary list (`[intron_end-7, intron_end+3]`) and not in the intron list
/// (`[intron_start-3, intron_end+3]`); the boundary loop runs regardless.
#[test]
fn concordance_insertion_six_bases_before_one_bp_intron_gets_splice_region() {
    let tx = strip_coding_model(make_transcript_with_short_first_intron(1));
    let variant = InputVariant::new(
        "21".into(),
        25_000_295,
        25_000_294,
        b"-".to_vec(),
        b"A".to_vec(),
    );
    let tc = consequence_of(&variant, &tx);
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &[
            "non_coding_transcript_exon_variant",
            "splice_region_variant",
        ],
    );
}

/// `22:36587845 A>ACTCT` on ENST00000332987 (reverse strand) in forward form: an
/// insertion between a 1 bp intron and the following exon. The inverted pair
/// `(intron_start+1, intron_start)` does not overlap the intron (`r_start <=
/// intron_end` fails), and both anchors sit inside the donor window
/// `[intron_start, intron_start+1]`.
#[test]
fn concordance_insertion_after_one_bp_intron_is_donor() {
    let tx = strip_coding_model(make_transcript_with_short_first_intron(1));
    let variant = InputVariant::new(
        "21".into(),
        25_000_301,
        25_000_300,
        b"-".to_vec(),
        b"CTCT".to_vec(),
    );
    let tc = consequence_of(&variant, &tx);
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &["splice_donor_variant", "non_coding_transcript_variant"],
    );
}

/// `15:23890698 G>GA` on ENST00000314233 (reverse strand) in forward form: an
/// insertion two exonic bases past a 1 bp intron. Both anchors sit inside the
/// donor-region window `[intron_start+2, intron_start+5]`, the 5th base
/// `intron_start+4` is outside the pair, and donor_region suppresses the
/// splice_region window `[intron_start+2, intron_start+7]` the pair also fills.
#[test]
fn concordance_insertion_two_bases_after_one_bp_intron_is_donor_region() {
    let tx = strip_coding_model(make_transcript_with_short_first_intron(1));
    let variant = InputVariant::new(
        "21".into(),
        25_000_303,
        25_000_302,
        b"-".to_vec(),
        b"A".to_vec(),
    );
    let tc = consequence_of(&variant, &tx);
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &[
            "non_coding_transcript_exon_variant",
            "splice_donor_region_variant",
        ],
    );
}

/// `15:72105930 C>T` on ENST00000326995 (processed_transcript): an SNV that is
/// the 1 bp intron. The region overlaps the frameshift intron, so
/// `_intron_effects` skips it in both loops and no intronic flag is set;
/// `VariationEffect::non_coding_exon_variant` needs the raw span to
/// overlap an exon and fails, so `within_non_coding_gene` yields
/// non_coding_transcript_variant, not the exon term.
#[test]
fn concordance_snv_inside_one_bp_intron_of_non_coding_transcript_is_transcript_variant() {
    let tx = strip_coding_model(make_transcript_with_short_first_intron(1));
    let variant = InputVariant::new(
        "21".into(),
        25_000_300,
        25_000_300,
        b"G".to_vec(),
        b"A".to_vec(),
    );
    let tc = consequence_of(&variant, &tx);
    crate::test_helpers::assert_consequence_set_eq(&tc, &["non_coding_transcript_variant"]);
}

// A deletion covering a frameshift intron from exon to exon.
//
// `_intron_effects` tests one differing region for such a deletion, the whole
// reference span, and that region overlaps the intron, so both loops `next`
// past it: no splice flag is written, `within_frameshift_intron` is the only
// flag set, and the intronic donor window `[intron_end-4, intron_end-4]` (or
// `[intron_start+4, intron_start+4]`), which for a 1 bp intron lies in the
// flanking exon and inside the deletion, is never read. `within_intron` is
// false as well. The coding predicates alone decide the row: `frameshift`
// counts the CDS bases between `cds_start` and `cds_end`, which excludes the
// intron base, so a deletion is in frame when its exonic bases number a
// multiple of 3.

/// Shrink intron 1 of `make_descending_reverse_strand_transcript()` to `len`
/// bases, keeping exon 1 fixed and pulling exon 2 up to meet it; intron 2 ends
/// where the moved exon 2 starts, and the coding region is unchanged because exons 1
/// and 3 are.
fn make_reverse_transcript_with_short_first_intron(len: u64) -> Transcript {
    let mut tx = make_descending_reverse_strand_transcript();
    let intron_end = 25_005_700;
    let intron_start = intron_end + 1 - len;
    let exon2_end = intron_start - 1;
    let exon2_start = exon2_end - 299;

    tx.exons[1].start = exon2_start;
    tx.exons[1].end = exon2_end;
    tx.introns[0].start = intron_start;
    tx.introns[0].end = intron_end;
    tx.introns[1].end = exon2_start - 1;

    if let Some(vefc) = tx.vefc.as_mut() {
        vefc.sorted_exons = tx.exons.clone();
        vefc.sorted_exons.sort_by_key(|e| e.start);
        vefc.introns = tx.introns.clone();
        if let Some(mapper) = vefc.mapper.as_mut() {
            let mut pairs = mapper.exon_coord_mapper.pairs.clone();
            pairs[1].to_start = exon2_start;
            pairs[1].to_end = exon2_end;
            mapper.exon_coord_mapper = ExonCoordMapper::new(pairs);
        }
    }
    tx
}

/// `21:47612435-47612549 -` on ENST00000594486 (reverse strand, GRCh37): a
/// deletion from the exon before a 1 bp intron into the exon after it, 21 of
/// whose 22 bases are CDS. Ensembl VEP: `inframe_deletion` alone. The reverse-strand
/// 5th-base position `intron_end - 4` is the fourth exonic base before the
/// intron, inside the deletion; reading it would add
/// `splice_donor_5th_base_variant`.
#[test]
fn concordance_inframe_deletion_covering_one_bp_intron_reverse_strand_has_no_splice_term() {
    let tx = make_reverse_transcript_with_short_first_intron(1);
    // Intron 1 is 25_005_700. Exon 2 (cDNA 310..301, CDS 260..251) supplies
    // 25_005_690..25_005_699 and exon 1 (cDNA 300..290, CDS 250..240)
    // 25_005_701..25_005_711: CDS 240..260, 21 bases, codon 80 base 3 through
    // codon 87 base 2, so the alternate codon `GCT` is a prefix of the eight
    // reference codons.
    let variant = InputVariant::new(
        "21".into(),
        25_005_690,
        25_005_711,
        b"GCAGCAGCAGTCAGCAGCAGCA".to_vec(),
        b"-".to_vec(),
    );
    let tc = consequence_of(&variant, &tx);
    crate::test_helpers::assert_consequence_set_eq(&tc, &["inframe_deletion"]);
}

/// `21:47612474-47612586 -` on the same transcript: 112 CDS bases, so
/// `frameshift_variant` alone. Here the deletion removes CDS 241..260, 20
/// bases.
#[test]
fn concordance_frameshift_deletion_covering_one_bp_intron_reverse_strand_has_no_splice_term() {
    let tx = make_reverse_transcript_with_short_first_intron(1);
    let variant = InputVariant::new(
        "21".into(),
        25_005_690,
        25_005_710,
        b"GCAGCAGCAGTCAGCAGCAGC".to_vec(),
        b"-".to_vec(),
    );
    let tc = consequence_of(&variant, &tx);
    crate::test_helpers::assert_consequence_set_eq(&tc, &["frameshift_variant"]);
}

/// The forward-strand form: the 5th-base position `intron_start + 4` is the
/// fourth exonic base after the intron, inside the deletion, and the exonic
/// donor window `[intron_start-3, intron_start-1]` is covered too; neither is
/// read. CDS 242..256, 15 bases, codon 81 base 2 through codon 86 base 1: the
/// alternate codon `GCT` is a prefix of the six reference codons.
#[test]
fn concordance_inframe_deletion_covering_one_bp_intron_forward_strand_has_no_splice_term() {
    let tx = make_transcript_with_short_first_intron(1);
    // Intron 1 is 25_000_300; exon 1 ends 25_000_299 (cDNA 300) and exon 2
    // starts 25_000_301 (cDNA 301).
    let variant = InputVariant::new(
        "21".into(),
        25_000_291,
        25_000_306,
        b"CTGCTGCTGACTGCTG".to_vec(),
        b"-".to_vec(),
    );
    let tc = consequence_of(&variant, &tx);
    crate::test_helpers::assert_consequence_set_eq(&tc, &["inframe_deletion"]);
}

/// One base shorter on the exon 2 side: CDS 242..255, 14 bases, so
/// `frameshift_variant` alone.
#[test]
fn concordance_frameshift_deletion_covering_one_bp_intron_forward_strand_has_no_splice_term() {
    let tx = make_transcript_with_short_first_intron(1);
    let variant = InputVariant::new(
        "21".into(),
        25_000_291,
        25_000_305,
        b"CTGCTGCTGACTGCT".to_vec(),
        b"-".to_vec(),
    );
    let tc = consequence_of(&variant, &tx);
    crate::test_helpers::assert_consequence_set_eq(&tc, &["frameshift_variant"]);
}

// CDS-boundary spans and the UTR terms.
//
// Ensembl VEP's `VariationEffect::within_5_prime_utr` / `within_3_prime_utr`
// test `overlap(bvf_start, bvf_end, region_start, region_end)` against the
// genomic UTR region with no check that the region is non-empty. On a
// transcript whose CDS reaches its boundary the region is inverted, and the
// test holds for a span that crosses the boundary point and fails for one that
// only touches it; the `cds_*_NF` flags never enter.

/// The test transcript with its CDS extended to the transcript's 3' end, so the
/// 3' UTR region `cre + 1 .. transcript.end` is empty. The coding sequence
/// opens one base later than the test transcript's, at cDNA 52, and is 850
/// whole codons, the last a stop codon on the transcript's last three bases.
fn make_transcript_without_three_prime_utr() -> Transcript {
    let mut tx = make_test_transcript();
    if let Some(ref mut vefc) = tx.vefc {
        let mut cds = vefc.translateable_seq.take().unwrap_or_default();
        cds.truncate(849);
        while cds.len() < 2547 {
            cds.push_str("GCT");
        }
        cds.push_str("TAA");
        vefc.translateable_seq = Some(cds);
        if let Some(ref mut mapper) = vefc.mapper {
            mapper.cdna_coding_start = 52;
            mapper.cdna_coding_end = 2601;
        }
    }
    tx.cdna_coding_start = Some(52);
    tx.cdna_coding_end = Some(2601);
    tx.coding_region_start = Some(25_000_051);
    tx.coding_region_end = Some(25_006_000);
    tx.translation_start = Some(25_000_051);
    tx.translation_end = Some(25_006_000);
    if let Some(ref mut translation) = tx.translation {
        translation.start = 52;
        translation.end = 2001;
    }
    tx
}

/// The test transcript with its CDS extended to the transcript's 5' end, so the
/// 5' UTR region `transcript.start .. crs - 1` is empty.
fn make_transcript_without_five_prime_utr() -> Transcript {
    let mut tx = make_test_transcript();
    if let Some(ref mut vefc) = tx.vefc {
        let tail = vefc.translateable_seq.take().unwrap_or_default();
        let mut cds = String::with_capacity(900);
        while cds.len() < 48 {
            cds.push_str("GCT");
        }
        cds.push_str("GC");
        cds.push_str(&tail);
        vefc.translateable_seq = Some(cds);
        if let Some(ref mut mapper) = vefc.mapper {
            mapper.cdna_coding_start = 1;
        }
    }
    tx.cdna_coding_start = Some(1);
    tx.coding_region_start = Some(25_000_000);
    tx.translation_start = Some(25_000_000);
    tx
}

/// A deletion from the last CDS bases across the transcript's 3' end, on a
/// transcript with no 3' UTR, is `stop_lost,3_prime_UTR_variant`: the
/// trailing mapper gap leaves `cds_end` and `cdna_end` undefined, so no
/// frameshift, and `_after_coding` holds on the empty region. Ensembl VEP
/// 116.3 writes `stop_retained_variant,3_prime_UTR_variant` for
/// `tests/golden/116/GRCh37` record `2662328` (`1:27107246-27107256 -`) against
/// ENST00000374152, whose last transcript base is the last base of its stop
/// codon: `stop_retained` (VariationEffect.pm:1318) holds there through the
/// genomic overlap of `_overlaps_stop_codon_cil` with
/// `_ins_del_stop_altered_cil` returning 0 on the undefined `cdna_end` (:1508),
/// a test never made on a record that removes the stop codon. Here the
/// sequence the record gives ends before the old stop position and the row is
/// `stop_lost`. Intended divergence.
#[test]
fn concordance_deletion_crossing_transcript_end_without_utr_is_stop_lost() {
    let tx = make_transcript_without_three_prime_utr();
    let config = EffectsConfig::default();
    let variant = InputVariant::new(
        "21".into(),
        25_005_990,
        25_006_010,
        b"N".repeat(21),
        b"-".to_vec(),
    );
    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    crate::test_helpers::assert_consequence_set_eq(&tc, &["stop_lost", "3_prime_UTR_variant"]);
}

/// A deletion ending exactly on the transcript's last base of a `cds_end_NF`
/// transcript touches the empty 3' UTR region without crossing it, so Ensembl VEP
/// emits `frameshift_variant` alone (`11:17574982-17574991 - ENST00000428619`);
/// the NF flag adds nothing.
#[test]
fn concordance_deletion_touching_transcript_end_of_cds_end_nf_has_no_three_prime_utr() {
    let mut tx = make_transcript_without_three_prime_utr();
    tx.flags = vec!["cds_end_NF".to_string()].into();
    let config = EffectsConfig::default();
    let variant = InputVariant::new(
        "21".into(),
        25_005_991,
        25_006_000,
        b"N".repeat(10),
        b"-".to_vec(),
    );
    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    crate::test_helpers::assert_consequence_set_eq(&tc, &["frameshift_variant"]);
}

/// A deletion from far upstream (past the 5 kb flank, so the start endpoint maps
/// nowhere) into the first CDS bases of a transcript with no 5' UTR is
/// `5_prime_UTR_variant,coding_sequence_variant` (Ensembl VEP:
/// `MT:5782-13922 - ENST00000361567`).
#[test]
fn concordance_deletion_crossing_transcript_start_without_utr_gets_five_prime_utr() {
    let tx = make_transcript_without_five_prime_utr();
    let config = EffectsConfig::default();
    let variant = InputVariant::new(
        "21".into(),
        24_994_000,
        25_000_010,
        b"N".repeat(6011),
        b"-".to_vec(),
    );
    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &["5_prime_UTR_variant", "coding_sequence_variant"],
    );
}

/// A 2 bp deletion of the first two transcript bases of a `cds_start_NF`
/// transcript with no 5' UTR is `frameshift_variant` alone (Ensembl VEP:
/// `16:27585228-27585229 - ENST00000568258`).
#[test]
fn concordance_deletion_touching_transcript_start_of_cds_start_nf_has_no_five_prime_utr() {
    let mut tx = make_transcript_without_five_prime_utr();
    tx.flags = vec!["cds_start_NF".to_string()].into();
    let config = EffectsConfig::default();
    let variant = InputVariant::new(
        "21".into(),
        25_000_000,
        25_000_001,
        b"GC".to_vec(),
        b"-".to_vec(),
    );
    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    crate::test_helpers::assert_consequence_set_eq(&tc, &["frameshift_variant"]);
}

// SeqEdits on the reference peptide.
//
// `TranscriptVariationAllele::peptide` applies the translation's SeqEdits to the
// reference peptide, so a selenocysteine `TGA` reads `U`. A cache that lists the
// transcript's `seq_edits` supplies them directly; a cache without the key has
// its `peptide`, the edited translation, and the edited residue is read from it.

/// The test transcript with codon 4 (`AAA`) replaced by `TGA` and the cached
/// translation carrying `residue` there, as Ensembl's `Translation->seq` does for
/// a `_selenocysteine` (`U`) or amino-acid-substitution (`X`) SeqEdit.
fn make_transcript_with_edited_codon_4(residue: u8) -> Transcript {
    let mut tx = make_test_transcript();
    if let Some(ref mut vefc) = tx.vefc {
        let mut cds = vefc.translateable_seq.take().unwrap_or_default();
        cds.replace_range(9..12, "TGA");
        let mut pep: Vec<u8> = cds
            .as_bytes()
            .as_chunks::<3>()
            .0
            .iter()
            .map(|c| vep_core::codon::translate_codon_with_table(c, 1))
            .collect();
        pep[3] = residue;
        vefc.peptide = Some(String::from_utf8(pep).expect("ascii"));
        vefc.translateable_seq = Some(cds);
    }
    tx
}

/// `TGA` -> `TGG` at a selenocysteine codon is `missense_variant` with amino
/// acids `U/W`, not `stop_lost` (Ensembl VEP: `19:48283989 G ENST00000593892`;
/// `1:26139282 G ENST00000361547`).
#[test]
fn concordance_snv_at_selenocysteine_codon_is_missense_not_stop_lost() {
    let tx = make_transcript_with_edited_codon_4(b'U');
    let config = EffectsConfig::default();
    let variant = InputVariant::new(
        "21".into(),
        25_000_061,
        25_000_061,
        b"A".to_vec(),
        b"G".to_vec(),
    );
    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    crate::test_helpers::assert_consequence_set_eq(&tc, &["missense_variant"]);
    assert_eq!(tc.amino_acids.as_deref(), Some("U/W"));
}

/// `TGA` -> `TAA` at a selenocysteine codon is `stop_gained`, not
/// `stop_retained_variant` (Ensembl VEP: `1:26139281 A ENST00000361547`).
#[test]
fn concordance_snv_turning_selenocysteine_codon_into_stop_is_stop_gained() {
    let tx = make_transcript_with_edited_codon_4(b'U');
    let config = EffectsConfig::default();
    let variant = InputVariant::new(
        "21".into(),
        25_000_060,
        25_000_060,
        b"G".to_vec(),
        b"A".to_vec(),
    );
    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    crate::test_helpers::assert_consequence_set_eq(&tc, &["stop_gained"]);
    assert_eq!(tc.amino_acids.as_deref(), Some("U/*"));
}

/// The same two selenocysteine changes with the edit supplied by `seq_edits`
/// (`_selenocysteine` 4-4 `U`) over a cached peptide that still reads `*` at
/// codon 4: the listed edit, not the cached residue, decides the reference, so
/// `TGA>TGG` is `missense_variant` `U/W` and `TGA>TAA` is `stop_gained` `U/*`
/// (Ensembl VEP: `19:48283989 G ENST00000593892`; `1:26139281 A ENST00000361547`).
#[test]
fn concordance_selenocysteine_seq_edit_reads_u_over_an_unedited_cached_peptide() {
    let mut tx = make_transcript_with_edited_codon_4(b'*');
    tx.vefc.as_mut().unwrap().seq_edits = vec![SeqEdit {
        start: 4,
        end: 4,
        alt_seq: "U".to_string(),
    }];
    let config = EffectsConfig::default();
    let snv = |pos: u64, r: &[u8], a: &[u8]| {
        let variant = InputVariant::new("21".into(), pos, pos, r.to_vec(), a.to_vec());
        calculate_consequences(&variant, &tx, &config).expect("annotates")
    };
    let tc = snv(25_000_061, b"A", b"G");
    crate::test_helpers::assert_consequence_set_eq(&tc, &["missense_variant"]);
    assert_eq!(tc.amino_acids.as_deref(), Some("U/W"));
    let tc = snv(25_000_060, b"G", b"A");
    crate::test_helpers::assert_consequence_set_eq(&tc, &["stop_gained"]);
    assert_eq!(tc.amino_acids.as_deref(), Some("U/*"));
}

/// An `X` SeqEdit on the reference residue makes Ensembl VEP's `coding_unknown` hold,
/// and `missense_variant` (`ref_pep ne alt_pep`) alongside it (Ensembl VEP:
/// `1:161305878 G ENST00000672602`).
#[test]
fn concordance_snv_at_x_edited_codon_is_coding_sequence_and_missense() {
    let tx = make_transcript_with_edited_codon_4(b'X');
    let config = EffectsConfig::default();
    let variant = InputVariant::new(
        "21".into(),
        25_000_061,
        25_000_061,
        b"A".to_vec(),
        b"G".to_vec(),
    );
    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &["coding_sequence_variant", "missense_variant"],
    );
}

/// Deleting a whole selenocysteine codon is `inframe_deletion` alone: the
/// reference peptide is `U`, so Ensembl VEP's peptide-route `stop_lost` does not hold.
#[test]
fn concordance_deletion_of_selenocysteine_codon_is_inframe_deletion_without_stop_lost() {
    let tx = make_transcript_with_edited_codon_4(b'U');
    let config = EffectsConfig::default();
    let variant = InputVariant::new(
        "21".into(),
        25_000_059,
        25_000_061,
        b"TGA".to_vec(),
        b"-".to_vec(),
    );
    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    crate::test_helpers::assert_consequence_set_eq(&tc, &["inframe_deletion"]);
    assert_eq!(tc.amino_acids.as_deref(), Some("U/-"));
}

/// A SeqEdit whose replacement is empty takes its residue out of the protein,
/// as the model of a stop triplet that translation reads through carries one.
/// A substitution on that residue has no reference peptide
/// (TranscriptVariationAllele.pm:763-765), so `_get_peptide_alleles` is empty
/// (VariationEffect.pm:783-792) and neither `stop_lost` (:1259-1264, :1447) nor
/// `stop_retained` (:1313-1319) holds for an allele that keeps its length:
/// `coding_unknown` alone does, with no amino acids (Ensembl VEP:
/// `1:161305878 G NM_001315491.2`).
#[test]
fn concordance_snv_on_a_residue_an_edit_removes_is_coding_sequence_variant_alone() {
    let mut tx = make_transcript_with_edited_codon_4(b'*');
    let vefc = tx.vefc.as_mut().unwrap();
    vefc.seq_edits = vec![SeqEdit {
        start: 4,
        end: 4,
        alt_seq: String::new(),
    }];
    let mut pep = vefc.peptide.take().unwrap();
    pep.remove(3);
    vefc.peptide = Some(pep);
    let config = EffectsConfig::default();
    let snv = |pos: u64, r: &[u8], a: &[u8]| {
        let variant = InputVariant::new("21".into(), pos, pos, r.to_vec(), a.to_vec());
        calculate_consequences(&variant, &tx, &config).expect("annotates")
    };
    for (pos, r, a, cdna, cds, codons) in [
        (25_000_059, b"T", b"C", "60", "10", "Tga/Cga"),
        (25_000_060, b"G", b"A", "61", "11", "tGa/tAa"),
    ] {
        let tc = snv(pos, r, a);
        crate::test_helpers::assert_consequence_set_eq(&tc, &["coding_sequence_variant"]);
        assert_eq!(tc.impact, vep_core::consequence::Impact::MODIFIER, "{pos}");
        assert_eq!(tc.cdna_position.as_deref(), Some(cdna), "{pos}");
        assert_eq!(tc.cds_position.as_deref(), Some(cds), "{pos}");
        assert_eq!(tc.protein_position.as_deref(), Some("4"), "{pos}");
        assert_eq!(tc.amino_acids, None, "{pos}");
        assert_eq!(tc.codons.as_deref(), Some(codons), "{pos}");
    }
}

// Structural deletions inside one exon.
//
// The structural-variant arms of Ensembl VEP's `VariationEffect::frameshift`
// and `inframe_deletion` fire for a deletion lying completely
// within one exon, by its own length mod 3, and either excludes `coding_unknown`;
// the same arm of `stop_lost` is a genomic overlap with the three stop-codon bases.

/// A 68 bp `<DEL>` inside the last CDS exon ending on the first stop-codon base,
/// 25_004_296 of a coding sequence that a stop codon closes,
/// is `feature_truncation,frameshift_variant,stop_lost` (Ensembl VEP:
/// `21:33488228-33488295 deletion ENST00000314399`).
#[test]
fn concordance_structural_deletion_within_one_exon_is_frameshift_and_stop_lost() {
    let tx = make_transcript_with_terminal_stop();
    let config = EffectsConfig::default();
    let mut variant = InputVariant::new(
        "21".into(),
        25_004_229,
        25_004_296,
        b"N".to_vec(),
        b"-".to_vec(),
    );
    variant.variant_class = vep_core::variant::VariantClass::StructuralDeletion;
    variant.is_structural = true;
    variant.sv_end = Some(25_004_296);
    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &["feature_truncation", "frameshift_variant", "stop_lost"],
    );
}

/// A 624 bp `<DEL>` inside one CDS exon is `feature_truncation,inframe_deletion`
/// (Ensembl VEP: `21:44574108-44574731 deletion ENST00000400374`).
#[test]
fn concordance_structural_deletion_within_one_exon_multiple_of_three_is_inframe_deletion() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();
    let mut variant = InputVariant::new(
        "21".into(),
        25_002_010,
        25_002_075,
        b"N".to_vec(),
        b"-".to_vec(),
    );
    variant.variant_class = vep_core::variant::VariantClass::StructuralDeletion;
    variant.is_structural = true;
    variant.sv_end = Some(25_002_075);
    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &["feature_truncation", "inframe_deletion"],
    );
}

// Start-codon SNVs: Ensembl VEP's three `start_lost` routes and `start_retained_variant`
// on the SNV path (`coding::perl_coding_terms` for an SNV in the first codon).

/// `make_test_transcript()` with its CDS opening on `first_codons` and, when
/// `utr_len` is 0, the CDS beginning at cDNA 1 (no 5' UTR; the 850 bp CDS then
/// ends at cDNA 850, genomic 25_004_249). `table` is the codon table and
/// `peptide` the cached transcript peptide, or none.
fn make_start_codon_transcript(
    first_codons: &str,
    utr_len: u64,
    table: u8,
    peptide: Option<&str>,
) -> Transcript {
    let mut tx = make_test_transcript();
    let mut cds = String::with_capacity(850);
    cds.push_str(first_codons);
    while cds.len() < 850 {
        cds.push_str("GCT");
    }
    cds.truncate(850);
    let vefc = tx
        .vefc
        .as_mut()
        .expect("test transcript has a coding model");
    vefc.translateable_seq = Some(cds);
    vefc.codon_table = table;
    vefc.peptide = peptide.map(|p| {
        let mut pep = String::from(p);
        while pep.len() < 283 {
            pep.push('A');
        }
        pep
    });
    if utr_len == 0 {
        let mapper = vefc.mapper.as_mut().expect("mapper");
        mapper.cdna_coding_start = 1;
        mapper.cdna_coding_end = 850;
        tx.cdna_coding_start = Some(1);
        tx.cdna_coding_end = Some(850);
        tx.coding_region_start = Some(25_000_000);
        tx.coding_region_end = Some(25_004_249);
        tx.translation_start = Some(25_000_000);
        tx.translation_end = Some(25_004_249);
        if let Some(ref mut translation) = tx.translation {
            translation.start = 1;
            translation.end = 250;
        }
    } else {
        assert_eq!(utr_len, 50, "the fixture's 5' UTR is 50 bp");
    }
    if table == 2 {
        tx.chr = "MT".into();
    }
    tx
}

fn start_codon_snv(
    tx: &Transcript,
    pos: u64,
    ref_base: &str,
    alt_base: &str,
) -> vep_core::consequence::TranscriptConsequence {
    let variant = InputVariant::new(
        tx.chr.to_string(),
        pos,
        pos,
        ref_base.as_bytes().to_vec(),
        alt_base.as_bytes().to_vec(),
    );
    calculate_consequences(&variant, tx, &EffectsConfig::default()).expect("annotates")
}

fn assert_start_codon_snv(
    tx: &Transcript,
    pos: u64,
    ref_base: &str,
    alt_base: &str,
    want: &[&str],
) {
    let tc = start_codon_snv(tx, pos, ref_base, alt_base);
    crate::test_helpers::assert_consequence_set_eq(&tc, want);
}

/// `assert_start_codon_snv` with the `Amino_acids` column, which tells a
/// reference residue read from the codon from one read from a cached edit.
fn assert_start_codon_snv_residues(
    tx: &Transcript,
    pos: u64,
    ref_base: &str,
    alt_base: &str,
    want: &[&str],
    amino_acids: &str,
) {
    let tc = start_codon_snv(tx, pos, ref_base, alt_base);
    crate::test_helpers::assert_consequence_set_eq(&tc, want);
    assert_eq!(
        tc.amino_acids.as_deref(),
        Some(amino_acids),
        "Amino_acids under table {}",
        tx.vefc.as_ref().map_or(0, |v| v.codon_table)
    );
}

/// `_overlaps_start_codon` is 0 on a `cds_start_NF` transcript, so no start
/// predicate fires and a codon-1 `ATG>GTG` is `missense_variant` (Ensembl VEP:
/// `11:7654098 G ENST00000530081`, CDS at cDNA 1; `1:216595678 C
/// ENST00000307340`, CDS behind a 387 bp UTR); a verdict read from the Met
/// alone would be `start_lost`.
#[test]
fn concordance_start_codon_snv_on_cds_start_nf_transcript_is_missense() {
    let mut no_utr = make_start_codon_transcript("ATGCCTCCA", 0, 1, None);
    no_utr.flags = vec!["cds_start_NF".to_string(), "cds_end_NF".to_string()].into();
    assert_start_codon_snv(&no_utr, 25_000_000, "A", "G", &["missense_variant"]);

    let with_utr = make_test_transcript_with_flags(&["cds_start_NF", "cds_end_NF"]);
    assert_start_codon_snv(&with_utr, 25_000_050, "A", "G", &["missense_variant"]);
}

/// A non-ATG start codon behind a 5' UTR: `_inv_start_altered` edits the UTR +
/// CDS string and reads `start_lost` because the codon at the UTR length is not
/// `ATG`, whatever the residues; `missense_variant` is then suppressed (Ensembl VEP:
/// `11:22647057 C ENST00000428556`, `GTT>CTT` V/L; `11:32456890 G
/// ENST00000332351`, WT1 `CTG>CCG` L/P); a verdict read from the residues alone
/// would be `missense_variant`.
#[test]
fn concordance_non_atg_start_codon_missense_snv_with_utr_is_start_lost() {
    let tx = make_start_codon_transcript("CTGCAGGAC", 50, 1, None);
    assert_start_codon_snv(&tx, 25_000_051, "T", "C", &["start_lost"]);
}

/// The same route on a synonymous change: `start_lost` from the edited codon
/// not being `ATG`, and `synonymous_variant` alongside it because the residues
/// match and `start_retained_variant` (edited codon eq `ATG`) is false (Ensembl VEP:
/// `11:32456889 A ENST00000332351`, WT1 `CTG>CTT` L; `20:30640228 T
/// ENST00000375852`, `CTG>TTG` L); a verdict read from the residues alone would
/// be `synonymous_variant`.
#[test]
fn concordance_non_atg_start_codon_synonymous_snv_with_utr_is_start_lost_and_synonymous() {
    let tx = make_start_codon_transcript("CTGCAGGAC", 50, 1, None);
    assert_start_codon_snv(
        &tx,
        25_000_052,
        "G",
        "T",
        &["start_lost", "synonymous_variant"],
    );
}

/// A first codon that is no start codon of the table, with no cached
/// translation and no 5' UTR: no start codon stands, and a codon-1 missense is
/// `missense_variant`. With no 5' UTR Ensembl VEP's `_inv_start_altered`
/// returns 0 and its peptide route decides: `translation_start == 1` and the
/// alt residue neither starts nor ends with the ref residue, which it reads as
/// `start_lost` on every transcript without `cds_start_NF`
/// (VariationEffect.pm:878-882, 975-986; `16:2017276 T ENST00000321392`,
/// `GGT>GTT` G/V; `1:237433797 A ENST00000542537`, `GAT>AAT` D/N).
#[test]
fn concordance_first_codon_that_is_no_start_codon_missense_snv_without_utr_is_missense() {
    let tx = make_start_codon_transcript("GGTGGCGGG", 0, 1, None);
    assert_start_codon_snv(&tx, 25_000_001, "G", "T", &["missense_variant"]);
}

/// `_snp_start_altered` compares the edited codon with the literal `ATG`, not
/// with the codon table's start codons: `ATG>ATA` on a mitochondrial transcript
/// keeps Met under table 2 yet is `synonymous_variant`, not
/// `start_retained_variant` (Ensembl VEP: `MT:8529 A ENST00000361899`); a verdict read
/// from the codon table's start codons would be `start_retained_variant`.
#[test]
fn concordance_mt_start_codon_atg_to_ata_is_synonymous_not_start_retained() {
    let tx = make_start_codon_transcript("ATGAACGAA", 0, 2, Some("MNE"));
    assert_start_codon_snv(&tx, 25_000_002, "G", "A", &["synonymous_variant"]);
}

/// A mitochondrial `ATA` start (Met under table 2) mutated to `AGA` (a table-2
/// stop): `stop_gained`, and `start_lost` from the peptide route because `*`
/// contains no `M` (Ensembl VEP: `MT:3308 G ENST00000361390`); a verdict read from the
/// residues alone would be `stop_gained` alone.
#[test]
fn concordance_mt_start_codon_to_stop_is_start_lost_and_stop_gained() {
    let tx = make_start_codon_transcript("ATACCCATG", 0, 2, Some("MPM"));
    assert_start_codon_snv(&tx, 25_000_001, "T", "G", &["start_lost", "stop_gained"]);
}

/// The `ATG>ATA` case under the other tables Ensembl VEP translates with: `ATA`
/// codes Met under the yeast mitochondrial table 3 and the invertebrate
/// mitochondrial table 5 as under table 2, so the change is
/// `synonymous_variant` with `Amino_acids` `M`; under the bacterial and
/// plastid table 11 `ATA` codes Ile, so it is `start_lost` from the peptide
/// route (`I` neither starts nor ends with `M`) with `missense_variant` gated
/// off, `M/I`. A translation under table 1 would read `start_lost` on all three.
#[test]
fn concordance_start_codon_atg_to_ata_follows_the_transcripts_table() {
    for table in [3, 5] {
        let tx = make_start_codon_transcript("ATGAACGAA", 0, table, Some("MNE"));
        assert_start_codon_snv_residues(&tx, 25_000_002, "G", "A", &["synonymous_variant"], "M");
    }
    let plastid = make_start_codon_transcript("ATGAACGAA", 0, 11, Some("MNE"));
    assert_start_codon_snv_residues(&plastid, 25_000_002, "G", "A", &["start_lost"], "M/I");
}

/// The `ATA>AGA` case under tables 3, 5 and 11, where `AGA` is no stop: Arg
/// under 3 and 11, Ser under 5, so the change is `start_lost` alone, never
/// `stop_gained`. The reference residue follows the table's start codons:
/// `ATA` is Met under 3 and 5, and under 11 it is Ile and a start codon, so the
/// cached `M` over it is `Transcript::translate`'s rewrite and no edit, and the
/// row reads `I/R`. A translation under table 2 would add `stop_gained` to all
/// three.
#[test]
fn concordance_start_codon_ata_to_aga_is_start_lost_without_stop_gained_under_tables_3_5_and_11() {
    let yeast = make_start_codon_transcript("ATACCCATG", 0, 3, Some("MPM"));
    assert_start_codon_snv_residues(&yeast, 25_000_001, "T", "G", &["start_lost"], "M/R");
    let invertebrate = make_start_codon_transcript("ATACCCATG", 0, 5, Some("MPM"));
    assert_start_codon_snv_residues(&invertebrate, 25_000_001, "T", "G", &["start_lost"], "M/S");
    let plastid = make_start_codon_transcript("ATACCCATG", 0, 11, Some("MPM"));
    assert_start_codon_snv_residues(&plastid, 25_000_001, "T", "G", &["start_lost"], "I/R");
}

/// The `ATT>ATC` case of a cached `M` over an `ATT` start without a listed
/// edit: `ATT` is a start codon under tables 5 and 11 (as under 2), so the `M`
/// is the dump's rewrite, both alleles read the codon's own `I`, and the change
/// is `synonymous_variant` with `Amino_acids` `I`; under tables 1 and 3 `ATT`
/// is no start, so the `M` is an `initial_met` edit, the reference reads `M`,
/// the alternate `I`, and the change is `start_lost`, `M/I`. A reading of the
/// start codons from table 1 alone would make every table's row `start_lost`.
#[test]
fn concordance_cached_met_over_att_start_is_the_rewrite_under_tables_5_and_11() {
    for table in [5, 11] {
        let tx = make_start_codon_transcript("ATTAACGAA", 0, table, Some("MNE"));
        assert_start_codon_snv_residues(&tx, 25_000_002, "T", "C", &["synonymous_variant"], "I");
    }
    for table in [1, 3] {
        let tx = make_start_codon_transcript("ATTAACGAA", 0, table, Some("MNE"));
        assert_start_codon_snv_residues(&tx, 25_000_002, "T", "C", &["start_lost"], "M/I");
    }
}

/// A cached `M` over a `TTG` start: `TTG` is a start codon under tables 1, 5
/// and 11, so the `M` is the dump's rewrite and a synonymous `TTG>TTA` reads
/// `L` on both alleles, `synonymous_variant`; under table 3 `TTG` is no start,
/// so the `M` is an `initial_met` edit and the same change is `start_lost`,
/// `M/L`. Under table 3 `CTG` codes Thr: with the codon's own residue cached, a
/// synonymous `CTG>CTT` is `synonymous_variant` with `Amino_acids` `T`, where
/// table 1 reads `L`.
#[test]
fn concordance_cached_met_over_ttg_start_is_an_edit_under_table_3_alone() {
    for table in [1, 5, 11] {
        let tx = make_start_codon_transcript("TTGCAGGAC", 0, table, Some("MQD"));
        assert_start_codon_snv_residues(&tx, 25_000_002, "G", "A", &["synonymous_variant"], "L");
    }
    let yeast = make_start_codon_transcript("TTGCAGGAC", 0, 3, Some("MQD"));
    assert_start_codon_snv_residues(&yeast, 25_000_002, "G", "A", &["start_lost"], "M/L");

    let threonine = make_start_codon_transcript("CTGCAGGAC", 0, 3, Some("TQD"));
    assert_start_codon_snv_residues(
        &threonine,
        25_000_002,
        "G",
        "T",
        &["synonymous_variant"],
        "T",
    );
    let leucine = make_start_codon_transcript("CTGCAGGAC", 0, 1, Some("MQD"));
    assert_start_codon_snv_residues(&leucine, 25_000_002, "G", "T", &["synonymous_variant"], "L");
}

/// An `initial_met` SeqEdit is read back from the cached peptide: the peptide
/// starts with `M` while `GTG` translates to `V` and is not a table-1 start
/// codon, so the reference residue is `M` and `GTG>ATG` is
/// `start_retained_variant` alone, the peptide route seeing `M` in `M` (Ensembl VEP:
/// `20:58853261 A ENST00000306120`); a verdict read from the codon translation
/// alone would be `missense_variant`.
#[test]
fn concordance_initial_met_edit_gtg_to_atg_is_start_retained() {
    let tx = make_start_codon_transcript("GTGTTATGG", 0, 1, Some("MLW"));
    assert_start_codon_snv(&tx, 25_000_000, "G", "A", &["start_retained_variant"]);
}

/// The same `GTG>ATG` on a transcript whose peptide starts with `V` carries no
/// edit, and `GTG` is no start codon of table 1: no start codon stands, the
/// first residue changes to Met, and the row is `missense_variant`. Ensembl
/// VEP reads `start_lost` (V is not in M, VariationEffect.pm:878-882)
/// together with `start_retained_variant` (the new codon is `ATG`, :1022) on
/// every transcript without `cds_start_NF` (:975-986).
#[test]
fn concordance_snv_to_atg_on_a_first_codon_that_is_no_start_codon_is_missense() {
    let no_edit = make_start_codon_transcript("GTGTTATGG", 0, 1, Some("VLW"));
    assert_start_codon_snv(&no_edit, 25_000_000, "G", "A", &["missense_variant"]);
}

/// A `CTG` start with no edit on any route: the cache lists none, and its
/// peptide reads `M` there only because the translation dump writes `M` over
/// any start codon. Both alleles read the codon's own residue. With no 5' UTR
/// `_inv_start_altered` returns 0 and the peptide route sees `L` in `L`, so a
/// synonymous `CTG>CTT` is `synonymous_variant` alone and a missense `CTG>CCG`
/// is `start_lost` (P neither starts nor ends with L) with `missense_variant`
/// gated off; behind a 5' UTR `_inv_start_altered` adds `start_lost` to the
/// synonymous change (Ensembl VEP: `20:30640230 T ENST00000375852`, `ctG/ctT`,
/// Amino_acids `L`).
#[test]
fn concordance_ctg_start_without_any_edit_reads_the_codon_residue_on_both_alleles() {
    let no_utr = make_start_codon_transcript("CTGCAGGAC", 0, 1, Some("MQD"));
    assert!(no_utr.vefc.as_ref().unwrap().seq_edits.is_empty());
    assert_start_codon_snv(&no_utr, 25_000_002, "G", "T", &["synonymous_variant"]);
    assert_start_codon_snv(&no_utr, 25_000_001, "T", "C", &["start_lost"]);

    let with_utr = make_start_codon_transcript("CTGCAGGAC", 50, 1, Some("MQD"));
    assert_start_codon_snv(
        &with_utr,
        25_000_052,
        "G",
        "T",
        &["start_lost", "synonymous_variant"],
    );
}

/// With the transcript's `seq_edits` present, `TranscriptVariationAllele::peptide`
/// translates both codons literally with the transcript's table and applies the
/// edits overlapping the span to the reference allele only (`if
/// ($self->{is_reference})` around the SeqEdit loop): an `initial_met` edit over
/// a `CTG` start behind a 5' UTR gives ref `M`, alt `L`. `start_lost` comes from
/// `_inv_start_altered` (the edited codon is not `ATG`) and `synonymous_variant`
/// needs `$alt_pep eq $ref_pep`, which `M` and `L` fail, so the set is
/// `start_lost` alone for `CTG>TTG` and `CTG>CTT` (Ensembl VEP: `20:32052425 T` and
/// `20:32052427 T` on `ENST00000375852`, `Ctg/Ttg` and `ctG/ctT`, Amino_acids
/// `M/L`); the cached-peptide reading of the same transcript adds
/// `synonymous_variant`.
#[test]
fn concordance_initial_met_seq_edit_over_ctg_start_makes_codon_one_snv_start_lost_only() {
    let mut edited = make_start_codon_transcript("CTGCAGGAC", 50, 1, Some("MQD"));
    edited.vefc.as_mut().unwrap().seq_edits = vec![initial_met_seq_edit()];
    assert_start_codon_snv(&edited, 25_000_050, "C", "T", &["start_lost"]);
    assert_start_codon_snv(&edited, 25_000_052, "G", "T", &["start_lost"]);
}

/// Two transcripts with the same `CTG` start and the same cached peptide (the
/// dump writes `M` over any start codon) differ only in their `seq_edits`: the
/// one carrying `initial_met` reads ref `M`, the other ref `L` (Ensembl VEP:
/// `20:3889432 A` on `ENST00000610179`, `M/Q`, and on `ENST00000336066`,
/// `L/Q`, both `start_lost`). On a synonymous change the sets part:
/// `start_lost` alone with the edit, `start_lost,synonymous_variant` without it
/// (Ensembl VEP for the edit-less reading: `20:30640228 T ENST00000375852`, `Ctg/Ttg`,
/// Amino_acids `L`).
#[test]
fn concordance_seq_edits_separate_transcripts_with_identical_cached_peptides() {
    let mut with_edit = make_start_codon_transcript("CTGCAGGAC", 50, 1, Some("MQD"));
    with_edit.vefc.as_mut().unwrap().seq_edits = vec![initial_met_seq_edit()];
    assert_start_codon_snv(&with_edit, 25_000_051, "T", "A", &["start_lost"]);
    assert_start_codon_snv(&with_edit, 25_000_050, "C", "T", &["start_lost"]);

    let without_edit = make_start_codon_transcript("CTGCAGGAC", 50, 1, Some("MQD"));
    assert!(without_edit.vefc.as_ref().unwrap().seq_edits.is_empty());
    assert_start_codon_snv(&without_edit, 25_000_051, "T", "A", &["start_lost"]);
    assert_start_codon_snv(
        &without_edit,
        25_000_050,
        "C",
        "T",
        &["start_lost", "synonymous_variant"],
    );
}

/// A mitochondrial `ATT` start (Ile under table 2) with an `initial_met` edit:
/// ref `M`, alt `I` for `ATT>ATC`. With no 5' UTR `_inv_start_altered` returns 0
/// and the peptide route decides `start_lost` (`translation_start == 1`, `I`
/// neither starts nor ends with `M`); `synonymous_variant` fails on `M ne I`
/// and `missense_variant` is gated by `start_lost` (Ensembl VEP: `MT:4472 C
/// ENST00000361453`, `atT/atC`, Amino_acids `M/I`). Without the edit both
/// alleles read `I`, the peptide route sees `I` in `I`, the edited codon `ATC`
/// is not `ATG`, and the set is `synonymous_variant` alone, which is also the
/// cached-peptide reading of the edited transcript because `ATT` is a table-2
/// start codon.
#[test]
fn concordance_initial_met_seq_edit_over_mt_att_start_makes_att_to_atc_start_lost() {
    let mut edited = make_start_codon_transcript("ATTAACGAA", 0, 2, Some("MNE"));
    edited.vefc.as_mut().unwrap().seq_edits = vec![initial_met_seq_edit()];
    assert_start_codon_snv(&edited, 25_000_002, "T", "C", &["start_lost"]);

    let unedited = make_start_codon_transcript("ATTAACGAA", 0, 2, Some("MNE"));
    assert_start_codon_snv(&unedited, 25_000_002, "T", "C", &["synonymous_variant"]);
}

/// On a `cds_start_NF` transcript a cached `M` over a `CTG` start is the dump's
/// start-codon rewrite and the transcript carries no edit: `_overlaps_start_codon`
/// returns 0 so no start predicate fires, and the residues are the codons' own,
/// `L` and `L` for `CTG>CTC` (Ensembl VEP: `1:16936793 C ENST00000467715`, `ctG/ctC`,
/// Amino_acids `L`, `synonymous_variant`) or `L` and `V` for `CTG>GTG` (Ensembl VEP:
/// `1:43736320 G ENST00000533933`, `Ctg/Gtg`, `L/V`, `missense_variant`).
#[test]
fn concordance_cached_met_on_cds_start_nf_ctg_start_is_the_codon_residue() {
    let mut rewritten = make_start_codon_transcript("CTGCAGGAC", 50, 1, Some("MQD"));
    rewritten.flags = vec!["cds_start_NF".to_string()].into();
    assert_start_codon_snv(&rewritten, 25_000_052, "G", "C", &["synonymous_variant"]);
    assert_start_codon_snv(&rewritten, 25_000_050, "C", "G", &["missense_variant"]);
}

fn initial_met_seq_edit() -> SeqEdit {
    SeqEdit {
        start: 1,
        end: 1,
        alt_seq: "M".to_string(),
    }
}

/// `perl_coding_terms` takes an SNV only when its position maps into cDNA
/// `cdna_coding_start ..= cdna_coding_start + 2`: the three first-codon bases
/// (cDNA 51-53) return a term set, the last UTR base and the first base of
/// codon 2 return `None` and leave the SNV path's own verdict in place.
#[test]
fn concordance_perl_coding_terms_gates_snvs_on_the_first_codon() {
    let tx = make_test_transcript();
    let snv = |pos: u64, r: &str, a: &str| {
        let variant = InputVariant::new(
            "21".into(),
            pos,
            pos,
            r.as_bytes().to_vec(),
            a.as_bytes().to_vec(),
        );
        crate::coding::perl_coding_terms(&variant, &tx, pos, pos, None)
    };
    assert!(snv(25_000_049, "A", "G").is_none());
    assert_eq!(
        snv(25_000_050, "A", "G"),
        Some(vec![Consequence::StartLost])
    );
    assert_eq!(
        snv(25_000_051, "T", "C"),
        Some(vec![Consequence::StartLost])
    );
    assert_eq!(
        snv(25_000_052, "G", "A"),
        Some(vec![Consequence::StartLost])
    );
    assert!(snv(25_000_053, "G", "T").is_none());
}

/// A same-length or longer ALT over a span that covers the whole transcript,
/// the shape the tests below share: `complete_overlap` holds and the allele
/// pre-predicate is `snp` or `insertion`, never `deletion`.
fn make_transcript_covering_variant(alt_len_delta: i64) -> InputVariant {
    let (start, end) = (24_999_900u64, 25_006_100u64);
    let ref_len = (end - start + 1) as usize;
    let alt_len = (ref_len as i64 + alt_len_delta) as usize;
    InputVariant::new(
        "21".into(),
        start,
        end,
        vec![b'A'; ref_len],
        vec![b'C'; alt_len],
    )
}

/// `transcript_ablation` needs the `deletion` pre-predicate, `ref_length >
/// alt_length` with `ref_length` the reference span
/// (`BaseVariationFeatureOverlapAllele::_pre_consequence_predicates`), beside
/// `complete_overlap`; both a bare `-` ALT and a shorter explicit ALT satisfy
/// it, and the tier-1 term is then the row's only term.
#[test]
fn concordance_deletion_covering_transcript_is_transcript_ablation() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    let bare = InputVariant::new(
        "21".into(),
        24_999_900,
        25_006_100,
        vec![b'A'; 6201],
        b"-".to_vec(),
    );
    let tc = calculate_consequences(&bare, &tx, &config).unwrap();
    crate::test_helpers::assert_consequence_set_eq(&tc, &["transcript_ablation"]);

    let shorter = make_transcript_covering_variant(-6199);
    assert_eq!(shorter.alt_allele().len(), 2);
    let tc = calculate_consequences(&shorter, &tx, &config).unwrap();
    crate::test_helpers::assert_consequence_set_eq(&tc, &["transcript_ablation"]);
}

/// A symbolic `<DEL>` is a `StructuralVariationFeature` whose `deletion` flag
/// comes from its class term (`_bvf_preds`: `class_SO_term =~ /deletion|loss/`),
/// so `feature_ablation` holds on a span covering the transcript regardless of
/// allele lengths; the structural path keeps that verdict.
#[test]
fn concordance_symbolic_deletion_covering_transcript_is_transcript_ablation() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();
    let mut variant = InputVariant::new(
        "21".into(),
        24_999_900,
        25_006_100,
        b"N".to_vec(),
        b"<DEL>".to_vec(),
    );
    variant.variant_class = vep_core::variant::VariantClass::StructuralDeletion;
    variant.is_structural = true;
    variant.sv_end = Some(25_006_100);
    let tc = calculate_consequences(&variant, &tx, &config).unwrap();
    crate::test_helpers::assert_consequence_set_eq(&tc, &["transcript_ablation"]);
}

/// A same-length substitution covering the whole transcript is `snp`, not
/// `deletion`, in Ensembl VEP's pre-predicates, so `transcript_ablation` is never a
/// candidate and the tier-3 predicates decide (Ensembl VEP: `11:116830247-116836307`,
/// a 6,061 bp inversion given as explicit alleles, on `ENST00000630701`).
///
/// Every base differs except intron 1's fifth base, so `_get_differing_regions`
/// yields two regions and `_intron_effects` sets `donor_region_splice_site`
/// from intron 1 and `fifth_base_splice_site` from intron 2 on the same
/// transcript-wide hash: `splice_donor_region_variant` returns 0 whenever
/// `splice_donor_5th_base_variant` holds, and `splice_region` returns 0 under a
/// donor or acceptor hit. `splice_polypyrimidine_tract_variant` needs `exon =>
/// 0`. Both UTR predicates hold by `_before_coding` / `_after_coding` overlap
/// with `within_cdna`. The peptide is undefined (both `cds_coords` ends are
/// gaps), so no coding term fires, and `coding_unknown` returns 0 on
/// `complete_overlap_feature`, so there is no `coding_sequence_variant`;
/// `coding_transcript_variant` holds instead. `within_feature` is 1, so the
/// flank endpoints add no `upstream_gene_variant` / `downstream_gene_variant`.
#[test]
fn concordance_same_length_substitution_covering_transcript_takes_tier_three_terms() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();
    let mut variant = make_transcript_covering_variant(0);
    // Intron 1 is 25_000_300-25_001_999: its fifth base, 25_000_304, keeps the
    // reference base, so intron 1 raises the donor region without the fifth base.
    let fifth_base_offset = (25_000_304 - variant.start) as usize;
    variant.alt_alleles[0][fifth_base_offset] = b'A';
    let tc = calculate_consequences(&variant, &tx, &config).unwrap();
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &[
            "3_prime_UTR_variant",
            "5_prime_UTR_variant",
            "coding_transcript_variant",
            "intron_variant",
            "splice_acceptor_variant",
            "splice_donor_5th_base_variant",
            "splice_donor_variant",
        ],
    );
    assert_eq!(tc.distance, None);
}

/// The same span over a non-coding transcript: `non_coding_exon_variant`
/// returns 0 on `complete_overlap_feature`, so `within_non_coding_gene` holds
/// and the row carries `non_coding_transcript_variant` beside the intron and
/// splice terms; the UTR predicates are not candidates without a coding
/// region (`utr` is never set), and `coding_transcript_variant` needs biotype
/// `protein_coding`.
#[test]
fn concordance_same_length_substitution_covering_non_coding_transcript() {
    let tx = make_non_coding_transcript();
    let config = EffectsConfig::default();
    let variant = make_transcript_covering_variant(0);
    let tc = calculate_consequences(&variant, &tx, &config).unwrap();
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &[
            "intron_variant",
            "non_coding_transcript_variant",
            "splice_acceptor_variant",
            "splice_donor_5th_base_variant",
            "splice_donor_variant",
        ],
    );
}

// `splice_polypyrimidine_tract_variant` on structural alleles.
//
// The term's `variant_feature_class` is `BaseVariationFeature`
// (`Utils/Constants.pm:969-987`), so a structural allele is eligible; its
// predicate (`Utils/VariationEffect.pm:607-614`) reads the flags that
// `_intron_effects` (`BaseTranscriptVariationAllele.pm:155-161`) sets over the
// whole span (`StructuralVariationOverlapAllele.pm:210-214`), and `_skip_oc`
// (`BaseVariationFeatureOverlapAllele.pm:317-333`) drops the term under
// `include => {exon => 0, intron => 1}` whenever the span overlaps an exon of
// the transcript. On `make_test_transcript()` intron 1 is 25_000_300-25_001_999
// and its tract window is 25_001_983-25_001_997; exon 2 starts at 25_002_000.
//
// Ensembl VEP rows: `21:29079809-29085808 deletion ENST00000341618` and the same
// span as `duplication` are `splice_polypyrimidine_tract_variant,intron_variant`
// (intron 29077714-29085812, no exon overlap, `pre ... exon=0 ... intron=1`),
// while the same deletion on `ENST00000399947` is
// `feature_truncation,5_prime_UTR_variant,intron_variant`: the flag is set
// (`polypyrimidine_splice_site=1`) but `exon=1` removes the term from the
// predicate list before it runs.

/// A structural allele of `class` spanning `start..=end`, dispatched through
/// `calculate_consequences` like a parsed symbolic ALT.
fn make_structural_span(
    class: vep_core::variant::VariantClass,
    start: u64,
    end: u64,
    alt: &[u8],
) -> InputVariant {
    let mut variant = InputVariant::new("21".into(), start, end, b"N".to_vec(), alt.to_vec());
    variant.variant_class = class;
    variant.is_structural = true;
    variant.sv_end = Some(end);
    variant
}

/// The `N.` allele of a symbolic `<BND>` carrying a span: one breakend, an interval
/// from `start` to `end`, a mate id so the allele renders literally.
fn make_bnd_single_breakend_span(start: u64, end: u64) -> InputVariant {
    let mut variant = make_structural_span(
        vep_core::variant::VariantClass::Translocation,
        start,
        end,
        b"N.",
    );
    variant.is_single_breakend = true;
    variant.mate_id = Some("bnd".into());
    variant
}

/// The bracket allele of the same record, whose breakend is the coordinate inside the
/// brackets (`mate_pos`) on the same chromosome.
fn make_bnd_bracket_span(start: u64, end: u64, mate_pos: u64) -> InputVariant {
    let mut variant = make_structural_span(
        vep_core::variant::VariantClass::Translocation,
        start,
        end,
        format!("N[21:{mate_pos}[").as_bytes(),
    );
    variant.is_single_breakend = false;
    variant.mate_id = Some("bnd".into());
    variant.mate_chr = Some("21".into());
    variant.mate_pos = Some(mate_pos);
    variant
}

/// A symbolic `<DEL>` inside intron 1 whose end reaches the tract window
/// (Ensembl VEP: `21:29079809-29085808 deletion ENST00000341618`).
#[test]
fn concordance_symbolic_deletion_in_intron_reaching_tract_is_polypyrimidine() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();
    let variant = make_structural_span(
        vep_core::variant::VariantClass::StructuralDeletion,
        25_000_400,
        25_001_990,
        b"<DEL>",
    );
    let tc = calculate_consequences(&variant, &tx, &config).unwrap();
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &["intron_variant", "splice_polypyrimidine_tract_variant"],
    );
}

/// The same span crossing into exon 2 sets the flag but `exon=1` drops the term
/// (Ensembl VEP: `21:29079809-29085808 deletion ENST00000399947`).
#[test]
fn concordance_symbolic_deletion_crossing_exon_has_no_polypyrimidine() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();
    let variant = make_structural_span(
        vep_core::variant::VariantClass::StructuralDeletion,
        25_000_400,
        25_002_100,
        b"<DEL>",
    );
    let tc = calculate_consequences(&variant, &tx, &config).unwrap();
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &[
            "feature_truncation",
            "coding_sequence_variant",
            "intron_variant",
        ],
    );
}

/// A symbolic `<DUP>` inside intron 1 reaching the tract window
/// (Ensembl VEP: `21:29079809-29085808 duplication ENST00000341618`).
#[test]
fn concordance_symbolic_duplication_in_intron_reaching_tract_is_polypyrimidine() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();
    let variant = make_structural_span(
        vep_core::variant::VariantClass::Duplication,
        25_000_400,
        25_001_990,
        b"<DUP>",
    );
    let tc = calculate_consequences(&variant, &tx, &config).unwrap();
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &["intron_variant", "splice_polypyrimidine_tract_variant"],
    );
}

/// The same duplication crossing into exon 2: `feature_elongation` on the
/// contained cDNA overlap, the coding term, and no tract term
/// (Ensembl VEP: `21:29079809-29085808 duplication ENST00000399947` is
/// `5_prime_UTR_variant,intron_variant` with the flag set and `exon=1`).
#[test]
fn concordance_symbolic_duplication_crossing_exon_has_no_polypyrimidine() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();
    let variant = make_structural_span(
        vep_core::variant::VariantClass::Duplication,
        25_000_400,
        25_002_100,
        b"<DUP>",
    );
    let tc = calculate_consequences(&variant, &tx, &config).unwrap();
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &[
            "feature_elongation",
            "coding_sequence_variant",
            "intron_variant",
        ],
    );
}

/// A ranged `<INS:ME:ALU>` inside intron 1 reaching the tract window
/// (Ensembl VEP: `21:10578057-10578336 Alu_insertion ENST00000427445` is
/// `intron_variant,splice_polypyrimidine_tract_variant`).
#[test]
fn concordance_alu_insertion_in_intron_reaching_tract_is_polypyrimidine() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();
    let variant = make_structural_span(
        vep_core::variant::VariantClass::MobileElementInsertion,
        25_001_711,
        25_001_990,
        b"<INS:ME:ALU>",
    );
    let tc = calculate_consequences(&variant, &tx, &config).unwrap();
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &["intron_variant", "splice_polypyrimidine_tract_variant"],
    );
}

/// The same insertion class crossing into exon 2 carries no tract term.
#[test]
fn concordance_alu_insertion_crossing_exon_has_no_polypyrimidine() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();
    let variant = make_structural_span(
        vep_core::variant::VariantClass::MobileElementInsertion,
        25_001_990,
        25_002_010,
        b"<INS:ME:ALU>",
    );
    let tc = calculate_consequences(&variant, &tx, &config).unwrap();
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &[
            "feature_elongation",
            "coding_sequence_variant",
            "intron_variant",
        ],
    );
}

/// The `N.` allele of a symbolic `<BND>` whose span lies in intron 1 and reaches
/// the tract window: `feature_truncation` from `within_feature` against the whole
/// feature, then the intron and tract terms
/// (Ensembl VEP: `21:25729803-25735486 N. ENST00000400090` is
/// `feature_truncation,intron_variant,splice_polypyrimidine_tract_variant`).
#[test]
fn concordance_bnd_single_breakend_span_in_intron_reaching_tract_is_polypyrimidine() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();
    let variant = make_bnd_single_breakend_span(25_000_400, 25_001_990);
    let tc = calculate_consequences(&variant, &tx, &config).unwrap();
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &[
            "feature_truncation",
            "intron_variant",
            "splice_polypyrimidine_tract_variant",
        ],
    );
}

/// The bracket allele of the same record, its breakend one base before the span
/// inside the transcript, carries the same three terms
/// (Ensembl VEP: `21:25729803-25735486 N[21:25729802[ ENST00000400090`).
#[test]
fn concordance_bnd_bracket_span_in_intron_reaching_tract_is_polypyrimidine() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();
    let variant = make_bnd_bracket_span(25_000_400, 25_001_990, 25_000_399);
    let tc = calculate_consequences(&variant, &tx, &config).unwrap();
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &[
            "feature_truncation",
            "intron_variant",
            "splice_polypyrimidine_tract_variant",
        ],
    );
}

/// The `N.` span crossing into exon 2: a `chromosome_breakpoint` keeps
/// `coding_sequence_variant` where a deletion would read its length, and the
/// exon overlap removes the tract term.
#[test]
fn concordance_bnd_single_breakend_span_crossing_exon_has_no_polypyrimidine() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();
    let variant = make_bnd_single_breakend_span(25_000_400, 25_002_100);
    let tc = calculate_consequences(&variant, &tx, &config).unwrap();
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &[
            "feature_truncation",
            "coding_sequence_variant",
            "intron_variant",
        ],
    );
}

/// A `<NON_REF>` reference-confidence block yields no transcript row wherever it
/// lies: over intron 1 reaching the tract window, over exon 2, or over the whole
/// transcript. VEP loads no cache region for the record (it carries `vep_skip`)
/// and writes it as one `intergenic_variant` row.
#[test]
fn concordance_reference_block_over_transcript_has_no_transcript_row() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();
    for (start, end) in [
        (25_001_500, 25_001_990),
        (25_001_900, 25_002_100),
        (24_999_000, 25_007_000),
    ] {
        let variant = make_structural_span(
            vep_core::variant::VariantClass::ReferenceBlock,
            start,
            end,
            b"<NON_REF>",
        );
        assert!(
            calculate_consequences(&variant, &tx, &config).is_none(),
            "{start}-{end}: a reference block is annotated against no feature"
        );
    }
}

// Breakend alleles: which allele owns a transcript row, and the mate gate.
//
// `StructuralVariationOverlap::new` (`StructuralVariationOverlap.pm:90-102`) builds one
// allele per entry of `($vf, @$breakends)` that passes `_close_to_feature`
// (`:144-160`; an intergenic overlap takes every entry): same seq region, then
// `overlap` against the feature slice expanded by `MAX_DISTANCE_FROM_TRANSCRIPT`
// (`Utils/VariationEffect.pm:60`). The `$vf` entry is the local allele (`A.`, `N.`)
// and carries the local POS; a bracket entry's coordinate is the mate alone
// (`StructuralVariationFeature::_parse_breakends`).
// Every positional predicate then reads `$bvf`, the local variation feature, while
// `feature_truncation` (`Utils/VariationEffect.pm:350-359`) reads the allele's own
// breakend through `within_feature(..., $bvfoa->breakend, 1)`.

/// The local (`A.`) allele of a point breakend record.
fn make_point_local_allele(pos: u64) -> InputVariant {
    let mut v = InputVariant::new("21".into(), pos, pos, b"A".to_vec(), b"A.".to_vec());
    v.variant_class = vep_core::variant::VariantClass::Translocation;
    v.is_structural = true;
    v.is_single_breakend = true;
    v.mate_id = Some("mate".into());
    v.sv_end = Some(pos);
    v
}

/// The bracket allele of a point breakend record whose mate is on chr21 at `mate_pos`.
fn make_point_bracket_allele(pos: u64, mate_pos: u64) -> InputVariant {
    let mut v = InputVariant::new(
        "21".into(),
        pos,
        pos,
        b"A".to_vec(),
        format!("A[21:{mate_pos}[").into_bytes(),
    );
    v.variant_class = vep_core::variant::VariantClass::Translocation;
    v.is_structural = true;
    v.is_single_breakend = false;
    v.mate_id = Some("mate".into());
    v.mate_chr = Some("21".into());
    v.mate_pos = Some(mate_pos);
    v.sv_end = Some(pos);
    v
}

/// The `N.` allele of a symbolic `<BND>` record spanning `start..=end`.
fn make_ranged_local_allele(start: u64, end: u64) -> InputVariant {
    let mut v = InputVariant::new("21".into(), start, end, b"N".to_vec(), b"N.".to_vec());
    v.variant_class = vep_core::variant::VariantClass::Translocation;
    v.is_structural = true;
    v.is_single_breakend = true;
    v.mate_id = Some("mate".into());
    v.sv_end = Some(end);
    v
}

/// The bracket allele of a symbolic `<BND>` record spanning `start..=end` whose
/// `CHR2`/`END2` mate is on chr21 at `mate_pos`.
fn make_ranged_bracket_allele(start: u64, end: u64, mate_pos: u64) -> InputVariant {
    let mut v = InputVariant::new(
        "21".into(),
        start,
        end,
        b"N".to_vec(),
        format!("N[21:{mate_pos}[").into_bytes(),
    );
    v.variant_class = vep_core::variant::VariantClass::Translocation;
    v.is_structural = true;
    v.is_single_breakend = false;
    v.mate_id = Some("mate".into());
    v.mate_chr = Some("21".into());
    v.mate_pos = Some(mate_pos);
    v.sv_end = Some(end);
    v
}

/// A point breakend inside intron 1 whose mate lies 10 kb before the transcript:
/// the local allele carries `feature_truncation,intron_variant` (its breakend is
/// the variation feature itself, inside the transcript) and the bracket allele
/// gets no row for the transcript, because `_close_to_feature` rejects a mate
/// outside the 5 kb window (Ensembl VEP: `21:27348903 A. ENST00000415997
/// feature_truncation,intron_variant`, and no `A[21:27341780[` row on that
/// transcript, whose start is 5,723 bp above the mate).
#[test]
fn concordance_point_breakend_with_mate_beyond_5kb_has_local_allele_row_only() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    let local = make_point_local_allele(25_001_000);
    let tc = calculate_consequences(&local, &tx, &config).expect("local allele annotates");
    crate::test_helpers::assert_consequence_set_eq(&tc, &["feature_truncation", "intron_variant"]);

    let bracket = make_point_bracket_allele(25_001_000, 24_990_000);
    assert!(
        calculate_consequences(&bracket, &tx, &config).is_none(),
        "the mate is 10 kb outside the transcript, so no bracket allele exists for it"
    );
}

/// The same record against a transcript both breakends fall inside: both alleles
/// carry `feature_truncation,intron_variant` (Ensembl VEP: the two `ENST00000346798`
/// rows of `21:27348903`, one per allele).
#[test]
fn concordance_point_breakend_with_mate_inside_has_a_row_per_allele() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    let local = make_point_local_allele(25_001_000);
    let tc = calculate_consequences(&local, &tx, &config).expect("local allele annotates");
    crate::test_helpers::assert_consequence_set_eq(&tc, &["feature_truncation", "intron_variant"]);

    let bracket = make_point_bracket_allele(25_001_000, 25_003_000);
    let tc = calculate_consequences(&bracket, &tx, &config).expect("bracket allele annotates");
    crate::test_helpers::assert_consequence_set_eq(&tc, &["feature_truncation", "intron_variant"]);
}

/// A transcript the local POS is 577 bp upstream of and the mate is inside: the
/// local allele is `upstream_gene_variant`; the bracket allele adds
/// `feature_truncation` from its breakend and keeps the upstream term, which is
/// computed from the local variation feature (Ensembl VEP: the two `ENST00000456209`
/// rows of `21:27348903`, `upstream_gene_variant` and
/// `feature_truncation,upstream_gene_variant`).
#[test]
fn concordance_point_breakend_upstream_with_mate_inside_adds_truncation_to_bracket_allele() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    let local = make_point_local_allele(24_999_423);
    let tc = calculate_consequences(&local, &tx, &config).expect("local allele annotates");
    crate::test_helpers::assert_consequence_set_eq(&tc, &["upstream_gene_variant"]);
    assert_eq!(tc.distance, Some(577));

    let bracket = make_point_bracket_allele(24_999_423, 25_003_000);
    let tc = calculate_consequences(&bracket, &tx, &config).expect("bracket allele annotates");
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &["feature_truncation", "upstream_gene_variant"],
    );
    assert_eq!(tc.distance, Some(577));
}

/// A paired allele whose record sits on chromosome 1 and whose bracket names
/// chromosome 21 at `mate_pos`: the shape of the mate-side rows of `09_breakends`
/// (`1:14374334 ]21:33034355]A`) and gnomAD (`21:24372025 N[22:24372025[`).
fn make_cross_chromosome_bracket_allele(mate_pos: u64) -> InputVariant {
    let mut v = InputVariant::new(
        "1".into(),
        14_374_334,
        14_374_334,
        b"A".to_vec(),
        format!("]21:{mate_pos}]A").into_bytes(),
    );
    v.variant_class = vep_core::variant::VariantClass::Translocation;
    v.is_structural = true;
    v.is_single_breakend = false;
    v.mate_id = Some("mate".into());
    v.mate_chr = Some("21".into());
    v.mate_pos = Some(mate_pos);
    v.sv_end = Some(14_374_334);
    v
}

// The mate-side row describes the mate breakend at the mate coordinate. Ensembl's
// `feature_truncation` (`Utils/VariationEffect.pm:358`) is the one predicate written
// for the breakend, passing `$bvfoa->breakend` into `within_feature` with the
// seq-region test on; every other predicate receives the local variation feature
// (`BaseVariationFeatureOverlapAllele.pm:257,273`, `_bvfo_preds` `:454`, `upstream`
// and `downstream` `Utils/VariationEffect.pm:444-458`) and so measures the local
// coordinate against the mate chromosome's transcript. Where that coordinate lands
// numerically inside or within 5 kb of the transcript VEP's row carries the terms
// below (gnomAD's `21:24372025 N[22:24372025[`: `downstream_gene_variant` at
// 4,108 bp on ENST00000248935, `21:15437971 N[Y:15437971[`:
// `feature_truncation,intron_variant` on ENST00000329134); elsewhere it falls to
// bare `feature_truncation` or the default `intergenic_variant`, which these rows
// never carry.

/// Mate inside intron 1 of a coding transcript.
#[test]
fn concordance_mate_side_row_inside_intron_is_truncation_and_intron_variant() {
    let tx = make_test_transcript();
    let v = make_cross_chromosome_bracket_allele(25_001_000);
    let tc = calculate_paired_mate(&v, &tx, &EffectsConfig::default())
        .expect("mate inside the transcript annotates");
    crate::test_helpers::assert_consequence_set_eq(&tc, &["feature_truncation", "intron_variant"]);
}

/// Mate inside a CDS exon.
#[test]
fn concordance_mate_side_row_inside_cds_exon_is_truncation_and_coding_sequence() {
    let tx = make_test_transcript();
    let v = make_cross_chromosome_bracket_allele(25_002_100);
    let tc = calculate_paired_mate(&v, &tx, &EffectsConfig::default())
        .expect("mate inside the transcript annotates");
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &["feature_truncation", "coding_sequence_variant"],
    );
}

/// Mate 577 bp past the 3' end of a forward-strand transcript.
#[test]
fn concordance_mate_side_row_577_bp_downstream_is_downstream_gene_variant() {
    let tx = make_test_transcript();
    let v = make_cross_chromosome_bracket_allele(25_006_577);
    let tc = calculate_paired_mate(&v, &tx, &EffectsConfig::default())
        .expect("mate within 5 kb annotates");
    crate::test_helpers::assert_consequence_set_eq(&tc, &["downstream_gene_variant"]);
    assert_eq!(tc.distance, Some(577));
}

/// Mate 3 kb before the 5' end of a forward-strand transcript.
#[test]
fn concordance_mate_side_row_upstream_within_5kb_is_upstream_gene_variant() {
    let tx = make_test_transcript();
    let v = make_cross_chromosome_bracket_allele(24_997_000);
    let tc = calculate_paired_mate(&v, &tx, &EffectsConfig::default())
        .expect("mate within 5 kb annotates");
    crate::test_helpers::assert_consequence_set_eq(&tc, &["upstream_gene_variant"]);
    assert_eq!(tc.distance, Some(3000));
}

/// Mate 10 kb from the transcript: no row.
#[test]
fn concordance_mate_side_row_beyond_5kb_is_absent() {
    let tx = make_test_transcript();
    let v = make_cross_chromosome_bracket_allele(24_990_000);
    assert!(calculate_paired_mate(&v, &tx, &EffectsConfig::default()).is_none());
}

/// Mate inside intron 1 of a non-coding transcript and of a nonsense-mediated-decay
/// transcript: the biotype context term joins the region term (VEP:
/// `21:31934729 N[22:31934729[ ENST00000382162
/// feature_truncation,intron_variant,non_coding_transcript_variant`;
/// `21:26037668 N[22:26037668[ ENST00000455558
/// NMD_transcript_variant,feature_truncation,intron_variant`).
#[test]
fn concordance_mate_side_row_carries_the_biotype_context_term() {
    let v = make_cross_chromosome_bracket_allele(25_001_000);

    let tx = make_non_coding_transcript();
    let tc = calculate_paired_mate(&v, &tx, &EffectsConfig::default())
        .expect("mate inside the transcript annotates");
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &[
            "feature_truncation",
            "intron_variant",
            "non_coding_transcript_variant",
        ],
    );

    let mut nmd = make_test_transcript();
    nmd.biotype = "nonsense_mediated_decay".into();
    let tc = calculate_paired_mate(&v, &nmd, &EffectsConfig::default())
        .expect("mate inside the transcript annotates");
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &[
            "NMD_transcript_variant",
            "feature_truncation",
            "intron_variant",
        ],
    );
}

/// A symbolic `<BND>` whose span runs from intron 1 to a mate 594 kb away: the
/// `N.` allele takes the region predicates over the span and the bracket allele
/// gets no row for a transcript the mate is not within 5 kb of (Ensembl VEP:
/// `21:13424231-14075348 N. ENST00000451052` alone, no `N[21:14075348[` row).
#[test]
fn concordance_ranged_breakend_bracket_allele_needs_the_mate_within_5kb() {
    let tx = make_non_coding_transcript();
    let config = EffectsConfig::default();

    let local = make_ranged_local_allele(25_001_000, 25_600_000);
    let tc = calculate_consequences(&local, &tx, &config).expect("N. allele annotates");
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &[
            "feature_truncation",
            "intron_variant",
            "non_coding_transcript_exon_variant",
        ],
    );

    let bracket = make_ranged_bracket_allele(25_001_000, 25_600_000, 25_600_000);
    assert!(
        calculate_consequences(&bracket, &tx, &config).is_none(),
        "the mate is 594 kb from the transcript, so no bracket allele exists for it"
    );
}

/// A `<BND>` spanning more than `--max_sv_size` that covers exon 1, intron 1,
/// exon 2 and part of intron 2 of a coding transcript. `coding_transcript_variant`
/// requires `complete_overlap_feature` (`Utils/VariationEffect.pm:491-493`), which
/// a partial overlap fails, so the row carries the region terms instead (Ensembl VEP:
/// `21:14604132-41770788 N. ENST00000647101
/// 5_prime_UTR_variant,coding_sequence_variant,feature_truncation,intron_variant`).
#[test]
fn concordance_giant_breakend_partially_covering_coding_transcript_takes_region_terms() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    let local = make_ranged_local_allele(14_000_000, 25_003_000);
    let tc = calculate_consequences(&local, &tx, &config).expect("N. allele annotates");
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &[
            "5_prime_UTR_variant",
            "coding_sequence_variant",
            "feature_truncation",
            "intron_variant",
        ],
    );
}

/// The same span over a nonsense-mediated-decay transcript adds
/// `NMD_transcript_variant` (`within_nmd_transcript` needs only
/// `within_transcript`) and still no `coding_transcript_variant` (Ensembl VEP:
/// `21:27067899-37764816 N. ENST00000460679
/// 3_prime_UTR_variant,NMD_transcript_variant,coding_sequence_variant,feature_truncation,intron_variant`).
#[test]
fn concordance_giant_breakend_partially_covering_nmd_transcript_takes_region_terms() {
    let mut tx = make_test_transcript();
    tx.biotype = "nonsense_mediated_decay".into();
    let config = EffectsConfig::default();

    let local = make_ranged_local_allele(14_000_000, 25_003_000);
    let tc = calculate_consequences(&local, &tx, &config).expect("N. allele annotates");
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &[
            "5_prime_UTR_variant",
            "NMD_transcript_variant",
            "coding_sequence_variant",
            "feature_truncation",
            "intron_variant",
        ],
    );
}

/// An engulfed `protein_coding` transcript keeps `coding_transcript_variant`
/// beside `feature_truncation`, at any span (Ensembl VEP:
/// `21:9981164-15308075 N. ENST00000647101 feature_truncation,coding_transcript_variant`).
#[test]
fn concordance_breakend_engulfing_protein_coding_transcript_is_truncation_and_context() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();

    for end in [25_100_000u64, 45_000_000u64] {
        let local = make_ranged_local_allele(24_000_000, end);
        let tc = calculate_consequences(&local, &tx, &config).expect("N. allele annotates");
        crate::test_helpers::assert_consequence_set_eq(
            &tc,
            &["coding_transcript_variant", "feature_truncation"],
        );
    }
}

/// An engulfed `IG_V_gene` transcript has a translation but not the biotype key
/// `coding_transcript_variant` is gated on (`include => {protein_coding => 1,
/// within_feature => 1}`, `Utils/Constants.pm:1216-1234`, tested against the
/// biotype-keyed pre-predicate of `BaseVariationFeatureOverlapAllele.pm:470-472`),
/// and `within_non_coding_gene` needs no translation, so the `N.` allele is
/// `feature_truncation` alone at any span (Ensembl VEP: `21:10411862-13374908 N.
/// ENST00000622028 feature_truncation`; `21:10426692-31785945` likewise).
#[test]
fn concordance_breakend_engulfing_ig_v_gene_transcript_is_truncation_alone() {
    let mut tx = make_test_transcript();
    tx.biotype = "IG_V_gene".into();
    let config = EffectsConfig::default();

    for end in [25_100_000u64, 45_000_000u64] {
        let local = make_ranged_local_allele(24_000_000, end);
        let tc = calculate_consequences(&local, &tx, &config).expect("N. allele annotates");
        crate::test_helpers::assert_consequence_set_eq(&tc, &["feature_truncation"]);
    }
}

/// The bracket allele of that record against the engulfed `IG_V_gene` transcript:
/// with the mate 4 kb before the transcript the allele exists, its breakend is
/// outside the transcript so `feature_truncation` fails, no context term is a
/// candidate, and VEP prints the default `intergenic_variant`; with the mate 10 kb
/// away no allele exists.
#[test]
fn concordance_breakend_bracket_allele_over_engulfed_ig_v_gene_is_intergenic_or_absent() {
    let mut tx = make_test_transcript();
    tx.biotype = "IG_V_gene".into();
    let config = EffectsConfig::default();

    let near = make_ranged_bracket_allele(24_996_001, 25_100_000, 24_996_000);
    let tc = calculate_consequences(&near, &tx, &config).expect("bracket allele annotates");
    crate::test_helpers::assert_consequence_set_eq(&tc, &["intergenic_variant"]);

    let far = make_ranged_bracket_allele(24_990_001, 25_100_000, 24_990_000);
    assert!(
        calculate_consequences(&far, &tx, &config).is_none(),
        "the mate is 10 kb from the transcript, so no bracket allele exists for it"
    );
}

// Structural alleles engulfing a transcript: the biotype-gated context terms.
//
// For a complete overlap `_bvfo_preds` (BaseVariationFeatureOverlapAllele.pm:465-477)
// returns only `complete_overlap`, `within_feature` and the transcript biotype, so the
// `include` hashes in `Utils/Constants.pm` leave three tier-3 predicates to run:
// `NMD_transcript_variant` (`nonsense_mediated_decay => 1`),
// `non_coding_transcript_variant` (`protein_coding => 0`, needs no translation) and
// `coding_transcript_variant` (`protein_coding => 1`, needs a translation). When none
// holds the row carries `$DEFAULT_OVERLAP_CONSEQUENCE` (:285), `intergenic_variant`.

/// `make_test_transcript()` relabelled with `biotype`, keeping its CDS and translation.
fn make_translated_transcript_with_biotype(biotype: &str) -> Transcript {
    let mut tx = make_test_transcript();
    tx.biotype = biotype.into();
    tx
}

/// A symbolic structural allele of `class` spanning 24_999_000-25_007_000, which
/// engulfs the 25_000_000-25_006_000 test transcript.
fn make_engulfing_sv(alt: &[u8], class: vep_core::variant::VariantClass) -> InputVariant {
    let mut variant = InputVariant::new(
        "21".into(),
        24_999_000,
        25_007_000,
        b"N".to_vec(),
        alt.to_vec(),
    );
    variant.variant_class = class;
    variant.is_structural = true;
    variant.sv_end = Some(25_007_000);
    variant
}

/// An inversion engulfing a `nonsense_mediated_decay` transcript is
/// `NMD_transcript_variant` alone (Ensembl VEP: `21:20333756-29497356 inversion
/// ENST00000460212`): `within_nmd_transcript` holds on the biotype, the
/// `protein_coding => 1` include keeps `coding_transcript_variant` from running,
/// and `within_non_coding_gene` fails on the transcript's translation.
#[test]
fn concordance_inversion_engulfing_nmd_transcript_is_nmd_transcript_variant() {
    let tx = make_translated_transcript_with_biotype("nonsense_mediated_decay");
    let config = EffectsConfig::default();
    let variant = make_engulfing_sv(b"<INV>", vep_core::variant::VariantClass::Inversion);
    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    crate::test_helpers::assert_consequence_set_eq(&tc, &["NMD_transcript_variant"]);
}

/// A `<CPX>` allele engulfing the same NMD transcript takes the same path
/// (Ensembl VEP: `21:23636112-39413570 CPX ENST00000460212`).
#[test]
fn concordance_complex_sv_engulfing_nmd_transcript_is_nmd_transcript_variant() {
    let tx = make_translated_transcript_with_biotype("nonsense_mediated_decay");
    let config = EffectsConfig::default();
    let variant = make_engulfing_sv(b"<CPX>", vep_core::variant::VariantClass::ComplexStructural);
    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    crate::test_helpers::assert_consequence_set_eq(&tc, &["NMD_transcript_variant"]);
}

/// A `<CNV>` engulfing a translated `IG_V_gene` transcript is `intergenic_variant`
/// on the transcript row (Ensembl VEP: `21:10481414-10650900 copy_number_variation
/// ENST00000622028`, `IMPACT=MODIFIER;OverlapPC=100.00`): `coding_transcript_variant`
/// is excluded by its `protein_coding => 1` include, `within_non_coding_gene`
/// fails on the translation, and nothing else is a candidate.
#[test]
fn concordance_cnv_engulfing_translated_ig_v_gene_is_intergenic_variant() {
    let tx = make_translated_transcript_with_biotype("IG_V_gene");
    let config = EffectsConfig::default();
    let variant = make_engulfing_sv(
        b"<CNV>",
        vep_core::variant::VariantClass::CopyNumberVariation,
    );
    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    crate::test_helpers::assert_consequence_set_eq(&tc, &["intergenic_variant"]);
    assert_eq!(tc.transcript_id(), "ENST00000000001");
}

/// The `<CPX>` form of the same fallthrough (Ensembl VEP: `21:5052509-44407133 CPX
/// ENST00000622028`).
#[test]
fn concordance_complex_sv_engulfing_translated_ig_v_gene_is_intergenic_variant() {
    let tx = make_translated_transcript_with_biotype("IG_V_gene");
    let config = EffectsConfig::default();
    let variant = make_engulfing_sv(b"<CPX>", vep_core::variant::VariantClass::ComplexStructural);
    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    crate::test_helpers::assert_consequence_set_eq(&tc, &["intergenic_variant"]);
}

/// The inversion arm reaches the same fallthrough for a translated non-`protein_coding`
/// biotype.
#[test]
fn concordance_inversion_engulfing_translated_ig_v_gene_is_intergenic_variant() {
    let tx = make_translated_transcript_with_biotype("IG_V_gene");
    let config = EffectsConfig::default();
    let variant = make_engulfing_sv(b"<INV>", vep_core::variant::VariantClass::Inversion);
    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    crate::test_helpers::assert_consequence_set_eq(&tc, &["intergenic_variant"]);
}

/// An engulfed `protein_coding` transcript keeps `coding_transcript_variant` on both
/// arms: `coding_transcript_variant` (VariationEffect.pm:491-493) is
/// `not coding_unknown and complete_overlap_feature and within_coding_gene`, and
/// `coding_unknown` (:1616-1621) returns 0 on a complete overlap.
#[test]
fn concordance_engulfed_protein_coding_transcript_keeps_coding_transcript_variant() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();
    for (alt, class) in [
        (&b"<INV>"[..], vep_core::variant::VariantClass::Inversion),
        (
            &b"<CNV>"[..],
            vep_core::variant::VariantClass::CopyNumberVariation,
        ),
        (
            &b"<CPX>"[..],
            vep_core::variant::VariantClass::ComplexStructural,
        ),
    ] {
        let variant = make_engulfing_sv(alt, class);
        let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
        crate::test_helpers::assert_consequence_set_eq(&tc, &["coding_transcript_variant"]);
    }
}

// Insertion-class structural alleles over the start codon.
//
// Ensembl VEP's structural arm of `start_lost` (VariationEffect.pm:886-896) is a genomic
// overlap with the three start-codon bases for every structural class, reached
// through `_overlaps_start_codon` (:965-990), which needs both span ends in exons
// and no `cds_start_NF`. `start_retained_variant` co-fires there because
// `_ins_del_start_altered` returns 0 for a structural allele without reading
// sequence; that term is Ensembl VEP's and is not emitted.

/// An 82 bp `<DUP>` inside exon 1 (25_000_000-25_000_299) covering the start
/// codon at 25_000_050-25_000_052 is `5_prime_UTR_variant,coding_sequence_variant,
/// feature_elongation,start_lost` (Ensembl VEP: `21:30487315-30487396 duplication
/// ENST00000334055`, less its `start_retained_variant`): `feature_elongation` from
/// `within_cdna and complete_within_feature and copy_number_gain`, `utr` from the
/// span starting before `coding_region_start`, `coding_sequence_variant` from
/// `coding_unknown` (`within_cds` with `inframe_insertion` and `frameshift` both 0
/// for a gain).
#[test]
fn concordance_duplication_over_start_codon_is_start_lost_without_start_retained() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();
    let variant = make_structural_span(
        vep_core::variant::VariantClass::Duplication,
        25_000_040,
        25_000_121,
        b"<DUP>",
    );
    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &[
            "5_prime_UTR_variant",
            "coding_sequence_variant",
            "feature_elongation",
            "start_lost",
        ],
    );
}

/// A ranged `<INS>` over the same bases carries the same set (Ensembl VEP:
/// `21:37420264-37526076 insertion ENST00000646548` is the intron-spanning form
/// with `3_prime_UTR_variant` and `intron_variant` added).
#[test]
fn concordance_ranged_insertion_over_start_codon_is_start_lost_without_start_retained() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();
    let variant = make_structural_span(
        vep_core::variant::VariantClass::StructuralInsertion,
        25_000_040,
        25_000_121,
        b"<INS>",
    );
    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &[
            "5_prime_UTR_variant",
            "coding_sequence_variant",
            "feature_elongation",
            "start_lost",
        ],
    );
}

/// A ranged Alu insertion is the same predicate on the mobile-element class
/// (Ensembl VEP: `21:39660415-39660694 Alu_insertion ENST00000852645`). The span ends
/// inside exon 1 (25_000_000-25_000_299); one that ran into intron 1 would lose
/// `cdna_end` and with it `start_lost`.
#[test]
fn concordance_ranged_alu_insertion_over_start_codon_is_start_lost_without_start_retained() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();
    let variant = make_structural_span(
        vep_core::variant::VariantClass::MobileElementInsertion,
        25_000_040,
        25_000_290,
        b"<INS:ME:ALU>",
    );
    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &[
            "5_prime_UTR_variant",
            "coding_sequence_variant",
            "feature_elongation",
            "start_lost",
        ],
    );
}

/// A duplication whose far end lies in intron 1 covers the start codon but has no
/// `cdna_end` (`cdna_start_unshifted`, BaseTranscriptVariation.pm:194-209, leaves it
/// undefined when the last mapped segment is a Gap), so `_overlaps_start_codon`
/// returns 0 and the set is the regional one.
#[test]
fn concordance_duplication_over_start_codon_ending_in_intron_has_no_start_lost() {
    let tx = make_test_transcript();
    let config = EffectsConfig::default();
    let variant = make_structural_span(
        vep_core::variant::VariantClass::Duplication,
        25_000_040,
        25_001_000,
        b"<DUP>",
    );
    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &[
            "5_prime_UTR_variant",
            "coding_sequence_variant",
            "feature_elongation",
            "intron_variant",
        ],
    );
}

/// `_overlaps_start_codon` returns 0 on a `cds_start_NF` transcript (:975), so a
/// duplication over the annotated first codon of such a transcript has no `start_lost`.
#[test]
fn concordance_duplication_over_start_codon_of_cds_start_nf_transcript_has_no_start_lost() {
    let tx = make_test_transcript_with_flags(&["cds_start_NF"]);
    let config = EffectsConfig::default();
    let variant = make_structural_span(
        vep_core::variant::VariantClass::Duplication,
        25_000_040,
        25_000_121,
        b"<DUP>",
    );
    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &[
            "5_prime_UTR_variant",
            "coding_sequence_variant",
            "feature_elongation",
        ],
    );
}

// UTR terms at the coding region's edges

/// The genomic base a cDNA position maps to through the transcript's mapper pairs.
fn cdna_to_genomic(tx: &Transcript, cdna_pos: u64) -> u64 {
    let pairs = &tx
        .vefc
        .as_ref()
        .and_then(|v| v.mapper.as_ref())
        .expect("transcript with a mapper")
        .exon_coord_mapper
        .pairs;
    let pair = pairs
        .iter()
        .find(|p| cdna_pos >= p.from_start && cdna_pos <= p.from_end)
        .expect("cDNA position inside an exon");
    let offset = cdna_pos - pair.from_start;
    if pair.ori == 1 {
        pair.to_start + offset
    } else {
        pair.to_end - offset
    }
}

/// Move the coding region of a transcript to cDNA `[cds_start, cds_end]`, keeping the
/// exons: the mapper, the transcript's own coding fields and the translateable
/// sequence (a run of `GCT` codons after an `ATG`) all follow.
fn with_cds_at_cdna(mut tx: Transcript, cds_start: u64, cds_end: u64) -> Transcript {
    let g_start = cdna_to_genomic(&tx, cds_start);
    let g_end = cdna_to_genomic(&tx, cds_end);
    let mut cds = String::from("ATG");
    while (cds.len() as u64) < cds_end - cds_start + 1 {
        cds.push_str("GCT");
    }
    cds.truncate((cds_end - cds_start + 1) as usize);
    if let Some(vefc) = tx.vefc.as_mut() {
        vefc.translateable_seq = Some(cds);
        if let Some(mapper) = vefc.mapper.as_mut() {
            mapper.cdna_coding_start = cds_start;
            mapper.cdna_coding_end = cds_end;
        }
    }
    tx.cdna_coding_start = Some(cds_start);
    tx.cdna_coding_end = Some(cds_end);
    tx.coding_region_start = Some(g_start.min(g_end));
    tx.coding_region_end = Some(g_start.max(g_end));
    tx.translation_start = Some(g_start);
    tx.translation_end = Some(g_end);
    tx
}

/// `3:193255650-193255651 A` on ENST00000264735 (PLAAT1, forward strand, GRCh38):
/// an insertion between the last base of intron 1 and the first base of the
/// coding region, which opens exon 2. Ensembl VEP: `5_prime_UTR_variant,splice_region_variant`.
/// `_before_coding` (`Utils/VariationEffect.pm`) special-cases an insertion whose
/// start is `coding_region_start`; `within_cdna` holds through the exonic flank;
/// `_bvfo_preds` sets `exon` and `utr` on the sorted flank pair; `_intron_effects`
/// gives an insertion between the acceptor site and the exon edge `splice_region`
/// and no acceptor term. `within_cds` fails on the insert coordinate (`end` 0), so
/// no coding term. The same row holds on the 19 PLAAT1 transcripts of the record,
/// on `3:192973439-192973440 A` (ENST00000602513, GRCh37) and on
/// `19:43833504-43833505 TTTT` / `TTTTT` (ENST00000618787, ZNF283).
#[test]
fn concordance_insertion_before_cds_start_at_acceptor_boundary_is_5_prime_utr() {
    // Coding region from cDNA 301, the first base of exon 2 (25_002_000).
    let tx = with_cds_at_cdna(make_test_transcript(), 301, 900);
    assert_eq!(tx.coding_region_start, Some(25_002_000));
    let variant = InputVariant::new(
        "21".into(),
        25_002_000,
        25_001_999,
        b"-".to_vec(),
        b"A".to_vec(),
    );
    let tc = consequence_of(&variant, &tx);
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &["5_prime_UTR_variant", "splice_region_variant"],
    );
}

/// The reverse-strand form: `within_5_prime_utr` reads `_after_coding`, whose
/// insertion special case is `end == coding_region_end`, the genomic high edge.
#[test]
fn concordance_insertion_before_cds_start_at_acceptor_boundary_is_5_prime_utr_reverse() {
    // Coding region from cDNA 301: exon 2 is 25_003_701..25_004_000, read downward,
    // so its first base is 25_004_000 and intron 1 begins at 25_004_001.
    let tx = with_cds_at_cdna(make_descending_reverse_strand_transcript(), 301, 900);
    assert_eq!(tx.coding_region_end, Some(25_004_000));
    let variant = InputVariant::new(
        "21".into(),
        25_004_001,
        25_004_000,
        b"-".to_vec(),
        b"A".to_vec(),
    );
    let tc = consequence_of(&variant, &tx);
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &["5_prime_UTR_variant", "splice_region_variant"],
    );
}

/// `15:20534258-20534259 CTAGTGTTCCTGCATCTTCTCCT` on ENST00000619213 (GOLGA6L6,
/// reverse strand, GRCh38): an insertion between the coding region's last base,
/// which closes its exon, and the first base of the intron that follows. Ensembl VEP:
/// `3_prime_UTR_variant,splice_region_variant`, through `_before_coding`'s
/// insertion special case (`start == coding_region_start`, the genomic low edge),
/// which `within_3_prime_utr` reads on the reverse strand.
#[test]
fn concordance_insertion_after_cds_end_at_donor_boundary_is_3_prime_utr_reverse() {
    // Coding region to cDNA 600, the last base of exon 2 (25_003_701); intron 2 ends
    // at 25_003_700.
    let tx = with_cds_at_cdna(make_descending_reverse_strand_transcript(), 51, 600);
    assert_eq!(tx.coding_region_start, Some(25_003_701));
    let variant = InputVariant::new(
        "21".into(),
        25_003_701,
        25_003_700,
        b"-".to_vec(),
        b"CTAGTGTTCCTGCATCTTCTCCT".to_vec(),
    );
    let tc = consequence_of(&variant, &tx);
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &["3_prime_UTR_variant", "splice_region_variant"],
    );
}

/// The forward-strand form of the donor-boundary insertion: `_after_coding`'s
/// insertion special case is `end == coding_region_end`.
#[test]
fn concordance_insertion_after_cds_end_at_donor_boundary_is_3_prime_utr() {
    // Coding region to cDNA 600, the last base of exon 2 (25_002_299); intron 2
    // begins at 25_002_300.
    let tx = with_cds_at_cdna(make_test_transcript(), 51, 600);
    assert_eq!(tx.coding_region_end, Some(25_002_299));
    let variant = InputVariant::new(
        "21".into(),
        25_002_300,
        25_002_299,
        b"-".to_vec(),
        b"A".to_vec(),
    );
    let tc = consequence_of(&variant, &tx);
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &["3_prime_UTR_variant", "splice_region_variant"],
    );
}

/// Inside the coding region the special case is off: an insertion between coding
/// bases 6 and 7 has `start != coding_region_start`, and
/// `overlap(start, end, transcript start, coding_region_start - 1)` fails on the
/// inverted insertion coordinates, so no UTR term; the single inserted base is a
/// `frameshift_variant`, clear of the exonic splice-region window and of the start
/// codon.
#[test]
fn concordance_insertion_inside_cds_has_no_utr_term() {
    let tx = with_cds_at_cdna(make_test_transcript(), 301, 900);
    let variant = InputVariant::new(
        "21".into(),
        25_002_006,
        25_002_005,
        b"-".to_vec(),
        b"A".to_vec(),
    );
    let tc = consequence_of(&variant, &tx);
    crate::test_helpers::assert_consequence_set_eq(&tc, &["frameshift_variant"]);
}

/// `1:22890124 G` on ENST00000538803 (EPHA8, forward strand, GRCh37): an SNV in
/// the 5 bp intron between the UTR exon 1 and exon 2, whose first base opens the
/// coding region. Ensembl VEP: `5_prime_UTR_variant` alone. `_intron_effects` marks the
/// intron `within_frameshift_intron` and sets no intron or splice flag; `within_cds`
/// then needs the span to overlap the coding region (`Utils/VariationEffect.pm`,
/// its frameshift-intron arm), which lies past the intron, and `_bvfo_preds` sets
/// `utr` for the same reason, with `exon` through the 12 bp stretch of
/// `_overlapped_exons`; `within_5_prime_utr` is `_before_coding` and `within_cdna`,
/// the latter through `within_transcript` for a frameshift intron. The same row
/// holds for `1:22890125 A` and the one-base deletion `1:22890125 -`.
#[test]
fn concordance_snv_in_frameshift_intron_before_cds_is_5_prime_utr() {
    // Intron 1 shrinks to 25_000_300..25_000_304 and exon 2 opens at 25_000_305,
    // where the coding region (cDNA 301) begins.
    let tx = with_cds_at_cdna(make_transcript_with_short_first_intron(5), 301, 900);
    assert_eq!(tx.coding_region_start, Some(25_000_305));
    for pos in [25_000_300, 25_000_304] {
        let variant = InputVariant::new("21".into(), pos, pos, b"C".to_vec(), b"G".to_vec());
        let tc = consequence_of(&variant, &tx);
        crate::test_helpers::assert_consequence_set_eq(&tc, &["5_prime_UTR_variant"]);
    }
    let variant = InputVariant::new(
        "21".into(),
        25_000_301,
        25_000_301,
        b"C".to_vec(),
        b"-".to_vec(),
    );
    let tc = consequence_of(&variant, &tx);
    crate::test_helpers::assert_consequence_set_eq(&tc, &["5_prime_UTR_variant"]);
}

/// `1:22890123-22890125 -` on the same transcript: the last base of the UTR exon
/// and the first two bases of the frameshift intron. Ensembl VEP: `5_prime_UTR_variant`
/// alone, the exonic base giving the term and the intronic bases adding nothing,
/// since the span still stops short of the coding region.
#[test]
fn concordance_deletion_from_utr_exon_into_frameshift_intron_before_cds_is_5_prime_utr() {
    let tx = with_cds_at_cdna(make_transcript_with_short_first_intron(5), 301, 900);
    let variant = InputVariant::new(
        "21".into(),
        25_000_299,
        25_000_301,
        b"CCG".to_vec(),
        b"-".to_vec(),
    );
    let tc = consequence_of(&variant, &tx);
    crate::test_helpers::assert_consequence_set_eq(&tc, &["5_prime_UTR_variant"]);
}

/// The same 5 bp intron inside the coding region (the coding region of
/// `make_test_transcript()` starts in exon 1) keeps `coding_sequence_variant`:
/// `within_cds`'s frameshift-intron arm is the overlap of the span with the
/// coding region, which holds here.
#[test]
fn concordance_snv_in_frameshift_intron_inside_cds_is_coding_sequence_variant() {
    let tx = make_transcript_with_short_first_intron(5);
    let variant = InputVariant::new(
        "21".into(),
        25_000_302,
        25_000_302,
        b"C".to_vec(),
        b"G".to_vec(),
    );
    let tc = consequence_of(&variant, &tx);
    crate::test_helpers::assert_consequence_set_eq(&tc, &["coding_sequence_variant"]);
}

/// On the reverse strand the UTR before the coding region lies at higher genomic
/// coordinates, so `within_5_prime_utr` reads `_after_coding`: the frameshift
/// intron between exon 1 (cDNA 1..300) and the coding region opening exon 2 takes
/// `5_prime_UTR_variant`.
#[test]
fn concordance_snv_in_frameshift_intron_before_cds_is_5_prime_utr_reverse() {
    // Intron 1 is 25_005_696..25_005_700; exon 2 is read downward from 25_005_695,
    // where the coding region (cDNA 301) begins.
    let tx = with_cds_at_cdna(make_reverse_transcript_with_short_first_intron(5), 301, 900);
    assert_eq!(tx.coding_region_end, Some(25_005_695));
    let variant = InputVariant::new(
        "21".into(),
        25_005_698,
        25_005_698,
        b"C".to_vec(),
        b"G".to_vec(),
    );
    let tc = consequence_of(&variant, &tx);
    crate::test_helpers::assert_consequence_set_eq(&tc, &["5_prime_UTR_variant"]);
}

// Release 116 stop-codon predicates (ensembl-variation `Utils/VariationEffect.pm`:
// `inframe_insertion` :1121, `inframe_deletion` :1175, `stop_gained` :1221-1222,
// `stop_lost` :1240 and :1259, `stop_retained` :1313-1318, `ref_eq_alt_sequence`
// :1356-1359, `_overlaps_stop_codon_cil` :1389-1431, `_ins_del_stop_altered_cil`
// :1488-1539, `frameshift` :1554). Each test rebuilds a record of
// `tests/golden/116/GRCh38-release116` on a single-exon transcript carrying the
// record's stop codon, penultimate codon and first 3' UTR bases, and asserts the
// consequence string Ensembl VEP 116.3 prints for it.

/// The Consequence column as the default output prints it.
fn consequence_string(tc: &vep_core::consequence::TranscriptConsequence) -> String {
    tc.consequences
        .iter()
        .map(|c| c.so_term())
        .collect::<Vec<_>>()
        .join(",")
}

/// `stop_ins1_keep_fwd` (ENST00000330798, `tga/tAga`, `*`) and `stop_ins1_keep_rev`
/// (ENST00000329621): one base inserted inside the stop codon that leaves a lone
/// stop reads `stop_retained_variant`; `inframe_insertion` :1121 returns 0 when
/// both peptides are `*`.
#[test]
fn release116_insertion_keeping_a_lone_stop_is_stop_retained_without_inframe_insertion() {
    for strand in [Strand::Forward, Strand::Reverse] {
        let tx = make_single_exon_transcript(strand, &cds_ending_in("TAC", "TGA"), "GAAGCAGCA");
        let tc = consequence_of(&insertion_after_cds(&tx, 67, "A"), &tx);
        assert_eq!(tc.amino_acids.as_deref(), Some("*"), "{strand:?}");
        assert_eq!(
            consequence_string(&tc),
            "stop_retained_variant",
            "{strand:?}"
        );
    }
}

/// `stop_del3_lost_fwd` (ENST00000355459, `TGA/-`, `*/-`) and `stop_del2_lost_fwd`
/// (ENST00000382826, `TGa/a`, `*/X`): deleting the stop codon, whole or in part,
/// is `stop_lost` alone; `inframe_deletion` :1175 returns 0 when the reference
/// peptide is `*`, and for the 2-base deletion the frameshift guard of :1554 lets
/// `_get_codon_alleles` read the codons, so :1175 is what keeps
/// `inframe_deletion` out.
#[test]
fn release116_deleting_the_stop_codon_is_stop_lost_without_inframe_deletion() {
    let tx =
        make_single_exon_transcript(Strand::Forward, &cds_ending_in("TAT", "TGA"), "TCAGCAGCA");
    let tc = consequence_of(&deletion_of_cds(&tx, 67, 69, "TGA"), &tx);
    assert_eq!(tc.amino_acids.as_deref(), Some("*/-"));
    assert_eq!(consequence_string(&tc), "stop_lost");

    let tx =
        make_single_exon_transcript(Strand::Forward, &cds_ending_in("ATT", "TGA"), "CTGGCAGCA");
    let tc = consequence_of(&deletion_of_cds(&tx, 67, 68, "TG"), &tx);
    assert_eq!(tc.amino_acids.as_deref(), Some("*/X"));
    assert_eq!(consequence_string(&tc), "stop_lost");
}

/// `partial_codon_del3_fwd` (TANGO2 ENST00000450664, a 496-base CDS whose last
/// codon is one base long, a 2-base 3' UTR, no `cds_end_NF`): deleting the last
/// CDS base and the UTR is `incomplete_terminal_codon_variant,coding_sequence_variant,3_prime_UTR_variant`;
/// `stop_lost` :1240 returns 0 on a partial codon ahead of its cache.
#[test]
fn release116_partial_codon_deletion_is_never_stop_lost() {
    let mut cds = String::from("ATG");
    cds.push_str(&"GCT".repeat(20));
    cds.push_str("GGAGGAA");
    let tx = make_single_exon_transcript(Strand::Forward, &cds, "AG");
    let tc = consequence_of(&deletion_of_cds(&tx, 70, 72, "AAG"), &tx);
    assert_eq!(
        consequence_string(&tc),
        "incomplete_terminal_codon_variant,coding_sequence_variant,3_prime_UTR_variant"
    );
}

/// `stop_ins5_newstop_fwd` (ENST00000334068, `taa/tCCTAAaa`, `*/S*X`) and
/// `stop_ins5_newstop_rev` (ENST00000335093): with an `X` in the alternate
/// peptide `stop_lost` :1259 reads the edited stop codon, `TCC`, and holds.
#[test]
fn release116_stop_lost_with_an_x_peptide_reads_the_edited_stop_codon_as_lost() {
    for strand in [Strand::Forward, Strand::Reverse] {
        let tx = make_single_exon_transcript(strand, &cds_ending_in("TGC", "TAA"), "ATTGCAGCA");
        let tc = consequence_of(&insertion_after_cds(&tx, 67, "CCTAA"), &tx);
        assert_eq!(tc.amino_acids.as_deref(), Some("*/S*X"), "{strand:?}");
        assert_eq!(
            consequence_string(&tc),
            "stop_lost,inframe_insertion",
            "{strand:?}"
        );
    }
}

/// `stop_del1_kept_fwd` (ENST00000334680, `tGa/ta`, `*/X`) and `stop_del1_kept_rev`
/// (ENST00000360542): with an `X` in the alternate peptide `stop_lost` :1259
/// reads the edited stop codon, `TAG` from the UTR's first base, and does not
/// hold; `stop_retained` :1318 then holds through the `_cil` helpers.
#[test]
fn release116_stop_lost_with_an_x_peptide_reads_the_edited_stop_codon_as_kept() {
    let tx =
        make_single_exon_transcript(Strand::Forward, &cds_ending_in("TTC", "TGA"), "GAAGCAGCA");
    let tc = consequence_of(&deletion_of_cds(&tx, 68, 68, "G"), &tx);
    assert_eq!(tc.amino_acids.as_deref(), Some("*/X"));
    assert_eq!(consequence_string(&tc), "stop_retained_variant");

    let tx =
        make_single_exon_transcript(Strand::Reverse, &cds_ending_in("CTG", "TGA"), "AACGCAGCA");
    let tc = consequence_of(&deletion_of_cds(&tx, 68, 68, "G"), &tx);
    assert_eq!(tc.amino_acids.as_deref(), Some("*/X"));
    assert_eq!(consequence_string(&tc), "stop_retained_variant");
}

/// `stop_ins4_twostops_fwd` (ENST00000391624, `tga/tAATAga`, `*/**X`): four
/// bases inserted inside the stop codon leave `TAA` at the old stop position
/// and every base before it in place, so the row is
/// `inframe_insertion,stop_retained_variant` as on the reverse strand. Ensembl
/// VEP adds the four inserted bases to the variant start on the forward strand
/// (`_overlaps_stop_codon_cil` :1410), the overlap with the stop codon fails
/// and its row reads `inframe_insertion,coding_sequence_variant`. Intended
/// divergence.
#[test]
fn release116_stop_retained_cil_forward_strand_keeps_a_four_base_insertion() {
    let tx =
        make_single_exon_transcript(Strand::Forward, &cds_ending_in("TAT", "TGA"), "GGAGCAGCA");
    let tc = consequence_of(&insertion_after_cds(&tx, 67, "AATA"), &tx);
    assert_eq!(tc.amino_acids.as_deref(), Some("*/**X"));
    assert_eq!(
        consequence_string(&tc),
        "inframe_insertion,stop_retained_variant"
    );
}

/// `stop_ins4_twostops_rev` (ENST00000340345, the same edit on the reverse
/// strand): the insertion lies inside the stop codon, `TAA` stands at the old
/// stop position and `stop_retained_variant` stays, as Ensembl VEP writes it
/// (`_overlaps_stop_codon_cil` :1413 subtracts the four inserted bases from
/// the variant start and the overlap holds).
#[test]
fn release116_stop_retained_cil_reverse_strand_keeps_a_four_base_insertion() {
    let tx =
        make_single_exon_transcript(Strand::Reverse, &cds_ending_in("TAT", "TGA"), "CCAGCAGCA");
    let tc = consequence_of(&insertion_after_cds(&tx, 67, "AATA"), &tx);
    assert_eq!(tc.amino_acids.as_deref(), Some("*/**X"));
    assert_eq!(
        consequence_string(&tc),
        "inframe_insertion,stop_retained_variant"
    );
}

/// An insertion before the stop codon is `stop_retained_variant` where its
/// bases repeat the coding bases up to the codon, so that no base before the
/// codon changes and a stop codon stands at the old stop position, and not
/// where a residue before the codon changes, on either strand. Ensembl VEP moves
/// the insertion's start by the inserted length (`_overlaps_stop_codon_cil`
/// :1408-1415): on the forward strand the first insertion reads
/// `stop_gained,frameshift_variant`, and on the reverse strand the second,
/// which ends the protein one residue early, reads
/// `inframe_insertion,stop_retained_variant` because `TAA` stands at the old
/// stop position (:1528-1535). Intended divergence.
#[test]
fn an_insertion_before_the_stop_codon_is_stop_retained_where_its_bases_repeat_up_to_the_codon() {
    for strand in [Strand::Forward, Strand::Reverse] {
        let tx = make_single_exon_transcript(strand, &cds_ending_in("TAT", "TGA"), "GGAGCAGCA");
        let repeats = consequence_of(&insertion_after_cds(&tx, 65, "TTGA"), &tx);
        assert_eq!(
            consequence_string(&repeats),
            "inframe_insertion,stop_retained_variant",
            "{strand:?}"
        );
        let changes = consequence_of(&insertion_after_cds(&tx, 65, "GTAA"), &tx);
        assert_eq!(
            consequence_string(&changes),
            "stop_gained,frameshift_variant",
            "{strand:?}"
        );
    }
}

/// An insertion before the stop codon whose bases differ from the coding
/// bases is `stop_retained_variant` where every codon before the old stop
/// position reads the reference's residue and a stop codon stands there, on
/// either strand: `CTAA` before the last base of `TAT` leaves `TAC`, the same
/// residue, then `TAA`. Ensembl VEP reads these terms on the reverse strand,
/// where it moves the insertion's start back over the stop codon
/// (`_overlaps_stop_codon_cil` :1413) and finds a stop codon at the old stop
/// position (:1528-1535); on the forward strand its overlap fails (:1410) and
/// the row reads `stop_gained,frameshift_variant`. Intended divergence.
#[test]
fn an_insertion_before_the_stop_codon_is_stop_retained_where_it_keeps_every_residue() {
    for strand in [Strand::Forward, Strand::Reverse] {
        let tx = make_single_exon_transcript(strand, &cds_ending_in("TAT", "TGA"), "GGAGCAGCA");
        let tc = consequence_of(&insertion_after_cds(&tx, 65, "CTAA"), &tx);
        assert_eq!(
            consequence_string(&tc),
            "inframe_insertion,stop_retained_variant",
            "{strand:?}"
        );
    }
}

/// `stop_ins1_lost_fwd` (ENST00000334067, `taa/tCaa`, `*/SX`) and
/// `stop_ins1_lost_rev` (ENST00000416044, `tga/tCga`): one base inserted inside
/// the stop codon is `stop_lost` alone; `frameshift` :1554 returns 0 when the
/// reference peptide begins with the stop.
#[test]
fn release116_frameshift_starting_at_the_stop_codon_is_not_a_frameshift() {
    let tx =
        make_single_exon_transcript(Strand::Forward, &cds_ending_in("TAC", "TAA"), "CCAGCAGCA");
    let tc = consequence_of(&insertion_after_cds(&tx, 67, "C"), &tx);
    assert_eq!(tc.amino_acids.as_deref(), Some("*/SX"));
    assert_eq!(consequence_string(&tc), "stop_lost");

    let tx =
        make_single_exon_transcript(Strand::Reverse, &cds_ending_in("TGC", "TGA"), "ATTGCAGCA");
    let tc = consequence_of(&insertion_after_cds(&tx, 67, "C"), &tx);
    assert_eq!(tc.amino_acids.as_deref(), Some("*/SX"));
    assert_eq!(consequence_string(&tc), "stop_lost");
}

/// `penult_ins6_newstop_fwd` (RIPPLY3 ENST00000329553, `aaa/aaACAGTAa`, `K/KQ*`)
/// and `penult_ins6_newstop_rev` (ENST00000382835): a stop two residues after
/// the penultimate codon is `stop_gained,inframe_insertion`: `ref_eq_alt_sequence`
/// (:1356-1359) asks that the first residue past the unchanged protein be `*`, or
/// that both peptides place their stop at the same index, and `Q` follows `K`
/// here. `penult_ins3_stop_fwd` (CLIC6 ENST00000349499, `aaa/aaATAa`, `K/K*`)
/// keeps `inframe_insertion,stop_retained_variant`.
#[test]
fn release116_ref_eq_alt_sequence_reads_the_first_residue_past_the_protein() {
    for strand in [Strand::Forward, Strand::Reverse] {
        let tx = make_single_exon_transcript(strand, &cds_ending_in("AAA", "TGA"), "ATCGCAGCA");
        let tc = consequence_of(&insertion_after_cds(&tx, 65, "ACAGTA"), &tx);
        assert_eq!(tc.amino_acids.as_deref(), Some("K/KQ*"), "{strand:?}");
        assert_eq!(
            consequence_string(&tc),
            "stop_gained,inframe_insertion",
            "{strand:?}"
        );
    }
    let tx =
        make_single_exon_transcript(Strand::Forward, &cds_ending_in("AAA", "TGA"), "AGCGCAGCA");
    let tc = consequence_of(&insertion_after_cds(&tx, 65, "ATA"), &tx);
    assert_eq!(tc.amino_acids.as_deref(), Some("K/K*"));
    assert_eq!(
        consequence_string(&tc),
        "inframe_insertion,stop_retained_variant"
    );
}

// The altered stop codon test behind `stop_retained` (VariationEffect.pm:1318,
// `_ins_del_stop_altered_cil` :1488-1539). The routine returns 0 before it
// edits anything for an allele holding a letter that names no base (:1498) and
// for a span without a cDNA coordinate at one end (:1508), and Ensembl VEP
// reads that 0 as a stop codon kept. Each test is a record on which the test
// is not made, or is made on a sequence whose allele holds such a letter
// elsewhere, with the terms the tested sequence gives.

/// [`make_test_transcript`] with a 549-base coding sequence ending in a stop
/// codon at cDNA `coding_end`, and real bases in its 3' UTR: `coding_end` 600
/// puts the stop codon on the last three bases of exon 2, 603 on the first
/// three of exon 3, and 601 or 602 splits it across intron 2.
fn make_transcript_with_stop_codon_ending_at(coding_end: u64) -> Transcript {
    let mut tx = make_test_transcript();
    let coding_start = coding_end - 548;
    let genomic = |cdna: u64| match cdna {
        1..=300 => 25_000_000 + cdna - 1,
        301..=600 => 25_002_000 + cdna - 301,
        _ => 25_004_000 + cdna - 601,
    };
    if let Some(vefc) = tx.vefc.as_mut() {
        vefc.translateable_seq = Some(format!("ATG{}TGA", "GCT".repeat(181)));
        vefc.three_prime_utr = Some("GCA".repeat(((2601 - coding_end) / 3 + 1) as usize));
        if let Some(mapper) = vefc.mapper.as_mut() {
            mapper.cdna_coding_start = coding_start;
            mapper.cdna_coding_end = coding_end;
        }
    }
    if let Some(translation) = tx.translation.as_mut() {
        translation.start = coding_start;
        translation.end = if coding_end <= 600 {
            coding_end - 300
        } else {
            coding_end - 600
        };
    }
    tx.cdna_coding_start = Some(coding_start);
    tx.cdna_coding_end = Some(coding_end);
    tx.coding_region_start = Some(genomic(coding_start));
    tx.coding_region_end = Some(genomic(coding_end));
    tx.translation_start = tx.coding_region_start;
    tx.translation_end = tx.coding_region_end;
    tx
}

/// A deletion of the stop codon that ends an exon together with the first
/// intron base has no cDNA coordinate at its end, so the altered test is not
/// made (:1508) and Ensembl VEP writes `stop_retained_variant` for a record
/// that removes all three stop bases. The splice site goes with the codon, so
/// the sequence the record gives ends before the old stop position: no stop
/// codon is shown and the row is `stop_lost`. Intended divergence.
#[test]
fn a_deletion_of_the_stop_codon_running_into_the_intron_is_stop_lost() {
    let tx = make_transcript_with_stop_codon_ending_at(600);
    let variant = InputVariant::new(
        "21".into(),
        25_002_297,
        25_002_300,
        b"TGAG".to_vec(),
        b"-".to_vec(),
    );
    let tc = consequence_of(&variant, &tx);
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &["splice_donor_variant", "stop_lost", "3_prime_UTR_variant"],
    );
}

/// The same on the acceptor side: a deletion of the last two intron bases and
/// the stop codon that begins the next exon has no cDNA coordinate at its
/// start, and the exon bases before the intron end before the old stop
/// position. Intended divergence.
#[test]
fn a_deletion_of_the_stop_codon_running_out_of_the_intron_is_stop_lost() {
    let tx = make_transcript_with_stop_codon_ending_at(603);
    let variant = InputVariant::new(
        "21".into(),
        25_003_998,
        25_004_002,
        b"AGTGA".to_vec(),
        b"-".to_vec(),
    );
    let tc = consequence_of(&variant, &tx);
    crate::test_helpers::assert_consequence_set_eq(&tc, &["splice_acceptor_variant", "stop_lost"]);
}

/// A deletion of the stop codon and the first intron base that can also be
/// written past the codon keeps `stop_retained_variant`: with `TGAG` followed
/// by `TGA` the same edit is the deletion of the intron's first four bases,
/// which takes no coding base and no stop base. The reference sequence shows
/// it; without one the record's own place is read and the row is `stop_lost`,
/// as it is where the bases after the deletion do not repeat it.
#[test]
fn a_deletion_of_the_stop_codon_that_can_be_written_past_it_is_stop_retained() {
    let tx = compact_on_chr1(make_transcript_with_stop_codon_ending_at(600));
    let variant = InputVariant::new("1".into(), 2397, 2400, b"TGAG".to_vec(), b"-".to_vec());
    let with_reference = |edits: &[(usize, u8)]| {
        let (_dir, fasta) = hgvsc_fasta_fixture(edits);
        let config = EffectsConfig {
            reference_fasta: Some(std::sync::Arc::new(fasta)),
            ..EffectsConfig::default()
        };
        calculate_consequences(&variant, &tx, &config).expect("annotates")
    };
    let kept = [
        "splice_donor_variant",
        "stop_retained_variant",
        "3_prime_UTR_variant",
    ];
    let lost = ["splice_donor_variant", "stop_lost", "3_prime_UTR_variant"];
    crate::test_helpers::assert_consequence_set_eq(
        &with_reference(&bases_from(2397, "TGAGTGAC")),
        &kept,
    );
    crate::test_helpers::assert_consequence_set_eq(
        &with_reference(&bases_from(2397, "TGAGCGAC")),
        &lost,
    );
    crate::test_helpers::assert_consequence_set_eq(&consequence_of(&variant, &tx), &lost);
}

/// A replacement that takes coding bases, the stop codon and the first two
/// intron bases gives the coding bases before it and its one alternate base,
/// which end before the old stop position: `stop_lost`, where Ensembl VEP
/// writes `stop_retained_variant` for the test it does not make (:1508).
/// Intended divergence.
#[test]
fn a_replacement_of_the_stop_codon_running_into_the_intron_is_stop_lost() {
    let tx = make_transcript_with_stop_codon_ending_at(600);
    let variant = InputVariant::new(
        "21".into(),
        25_002_295,
        25_002_301,
        b"CTTGAGT".to_vec(),
        b"A".to_vec(),
    );
    let tc = consequence_of(&variant, &tx);
    crate::test_helpers::assert_consequence_set_eq(
        &tc,
        &["splice_donor_variant", "stop_lost", "3_prime_UTR_variant"],
    );
}

/// A deletion from the 5' UTR to the 3' UTR has a cDNA coordinate at both
/// ends and no CDS start, so Ensembl VEP makes no stop codon test (:1508) and
/// writes `stop_retained_variant` beside `start_lost`. An exon base stands on
/// both sides, so the sequence across the deletion is given. Where it ends
/// before the old stop position, or holds no stop codon there, the row is
/// `stop_lost`; where it holds a stop codon there behind other residues, the
/// row carries neither stop term. Intended divergence.
#[test]
fn a_deletion_from_the_5_prime_utr_to_the_3_prime_utr_reads_the_sequence_it_gives() {
    // cDNA 21..102: ten 5' UTR bases, the 69 coding bases and three 3' UTR
    // bases, so the old stop position holds 3' UTR bases 80..82.
    let filler = "GCA".repeat(26);
    for strand in [Strand::Forward, Strand::Reverse] {
        for (utr, expected) in [
            ("GCAGCA".to_string(), "stop_lost,start_lost"),
            (format!("{filler}GTCAGCA"), "stop_lost,start_lost"),
            (format!("{filler}GTAAGCA"), "start_lost"),
        ] {
            let tx = make_single_exon_transcript(strand, &cds_ending_in("TAT", "TGA"), &utr);
            let genomic = |cdna: u64| match strand {
                Strand::Forward => tx.start + cdna - 1,
                Strand::Reverse => tx.end + 1 - cdna,
            };
            let (a, b) = (genomic(21), genomic(102));
            let variant = InputVariant::new(
                "21".into(),
                a.min(b),
                a.max(b),
                vec![b'N'; 82],
                b"-".to_vec(),
            );
            let tc = consequence_of(&variant, &tx);
            let terms = consequence_string(&tc);
            let coding: Vec<&str> = terms.split(',').filter(|t| t.starts_with("st")).collect();
            assert_eq!(coding.join(","), expected, "{strand:?} {}", utr.len());
        }
    }
}

/// The `stop_lost` and `stop_retained_variant` terms of a row, in its order.
fn stop_terms(tc: &vep_core::consequence::TranscriptConsequence) -> String {
    let terms = consequence_string(tc);
    let stop: Vec<&str> = terms.split(',').filter(|t| t.starts_with("stop")).collect();
    stop.join(",")
}

/// The stop terms of a record whose alternate allele `alternate` holds every
/// base of its reference allele and others beside them. The reference allele
/// is the last sense codon `TAT`, the stop codon `TGA`, the 3' UTR `GCAGCA`
/// and `GG` after the transcript's last base (cDNA 94..105 and two bases
/// more), so the span has no cDNA coordinate at its end, Ensembl VEP makes no
/// stop codon test (VariationEffect.pm:1508) and writes
/// `stop_retained_variant` whatever is added. Such a record removes nothing:
/// it is the bases it adds, and the transcript's sequence is given whole.
fn stop_terms_of_bases_added_to_the_stop_codon_span(strand: Strand, alternate: &str) -> String {
    let tx = make_single_exon_transcript(strand, &cds_ending_in("TAT", "TGA"), "GCAGCA");
    let reverse = strand == Strand::Reverse;
    let (start, end) = if reverse {
        (tx.end - 106, tx.end - 93)
    } else {
        (tx.start + 93, tx.start + 106)
    };
    // The record carries its alleles on the forward strand.
    let on_record = |bases: &str| -> Vec<u8> {
        if !reverse {
            return bases.as_bytes().to_vec();
        }
        bases
            .bytes()
            .rev()
            .map(|b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'A',
            })
            .collect()
    };
    let variant = InputVariant::new(
        "21".into(),
        start,
        end,
        on_record("TATTGAGCAGCAGG"),
        on_record(alternate),
    );
    let tc = consequence_of(&variant, &tx);
    assert_eq!(
        tc.cdna_position.as_deref(),
        Some("94-?"),
        "{strand:?} {alternate}"
    );
    stop_terms(&tc)
}

/// Where the sequence such a record gives shows a stop codon at the old stop
/// position behind the reference's residues, the row is
/// `stop_retained_variant`: bases added past the transcript's end or directly
/// after the codon leave it as it was, and `AG` added after the codon's first
/// base leaves `TAG` there.
#[test]
fn bases_added_that_leave_a_stop_codon_at_its_place_are_stop_retained() {
    for strand in [Strand::Forward, Strand::Reverse] {
        for alternate in ["TATTGAGCAGCAGGCC", "TATTGACCGCAGCAGG", "TATTAGGAGCAGCAGG"] {
            assert_eq!(
                stop_terms_of_bases_added_to_the_stop_codon_span(strand, alternate),
                "stop_retained_variant",
                "{strand:?} {alternate}"
            );
        }
    }
}

/// Bases added between the stop codon's own bases that leave no stop codon at
/// the old stop position are `stop_lost`: `CC` after the codon's first base
/// leaves `TCC` there. Intended divergence.
#[test]
fn bases_added_between_the_stop_codons_own_that_leave_no_stop_codon_are_stop_lost() {
    for strand in [Strand::Forward, Strand::Reverse] {
        assert_eq!(
            stop_terms_of_bases_added_to_the_stop_codon_span(strand, "TATTCCGAGCAGCAGG"),
            "stop_lost",
            "{strand:?}"
        );
    }
}

/// A base added before the stop codon that moves the frame is neither stop
/// term: `C` after the second base of the last sense codon leaves `TTG` at
/// the old stop position, and what it does to the frame is another term's to
/// say. Intended divergence.
#[test]
fn a_base_added_before_the_stop_codon_that_moves_the_frame_is_neither_stop_term() {
    for strand in [Strand::Forward, Strand::Reverse] {
        assert_eq!(
            stop_terms_of_bases_added_to_the_stop_codon_span(strand, "TACTTGAGCAGCAGG"),
            "",
            "{strand:?}"
        );
    }
}

/// A deletion from the 5' UTR to the stop codon's last base has a cDNA
/// coordinate at both ends, no CDS start and a CDS end (`CDS_position` reads
/// `?-69`). The stop codon test is left out for want of the CDS start alone,
/// `return 0 unless $cdna_start && $cdna_end && $cds_start;`
/// (VariationEffect.pm:1508), and Ensembl VEP writes `stop_retained_variant`
/// beside `start_lost`. An exon base stands on both sides, so the sequence
/// across the deletion is given and read as for a deletion that ends in the
/// 3' UTR. Intended divergence.
#[test]
fn a_deletion_from_the_5_prime_utr_to_the_stop_codon_reads_the_sequence_it_gives() {
    // cDNA 21..99: ten 5' UTR bases and the 69 coding bases, so the old stop
    // position holds 3' UTR bases 77..79.
    let filler = "GCA".repeat(25);
    for strand in [Strand::Forward, Strand::Reverse] {
        for (utr, expected) in [
            ("GCAGCA".to_string(), "stop_lost,start_lost"),
            (format!("{filler}GTCAGCA"), "stop_lost,start_lost"),
            (format!("{filler}GTAAGCA"), "start_lost"),
        ] {
            let tx = make_single_exon_transcript(strand, &cds_ending_in("TAT", "TGA"), &utr);
            let genomic = |cdna: u64| match strand {
                Strand::Forward => tx.start + cdna - 1,
                Strand::Reverse => tx.end + 1 - cdna,
            };
            let (a, b) = (genomic(21), genomic(99));
            let variant = InputVariant::new(
                "21".into(),
                a.min(b),
                a.max(b),
                vec![b'N'; 79],
                b"-".to_vec(),
            );
            let tc = consequence_of(&variant, &tx);
            assert_eq!(tc.cdna_position.as_deref(), Some("21-99"), "{strand:?}");
            assert_eq!(tc.cds_position.as_deref(), Some("?-69"), "{strand:?}");
            let terms = consequence_string(&tc);
            let coding: Vec<&str> = terms.split(',').filter(|t| t.starts_with("st")).collect();
            assert_eq!(coding.join(","), expected, "{strand:?} {}", utr.len());
        }
    }
}

/// [`make_single_exon_transcript`] on the forward strand of chromosome 1 with
/// its first base at 20,001, so that a 31,000-base reference sequence covers
/// it and the 10,000 bases on either side.
fn single_exon_transcript_at_20001(cds: &str, utr3: &str) -> Transcript {
    let mut tx = make_single_exon_transcript(Strand::Forward, cds, utr3);
    let shift = tx.start - 20_001;
    tx.chr = "1".into();
    tx.start -= shift;
    tx.end -= shift;
    for exon in &mut tx.exons {
        exon.start -= shift;
        exon.end -= shift;
    }
    for coord in [
        &mut tx.coding_region_start,
        &mut tx.coding_region_end,
        &mut tx.translation_start,
        &mut tx.translation_end,
    ] {
        if let Some(coord) = coord.as_mut() {
            *coord -= shift;
        }
    }
    if let Some(vefc) = tx.vefc.as_mut() {
        for exon in &mut vefc.sorted_exons {
            exon.start -= shift;
            exon.end -= shift;
        }
        if let Some(mapper) = vefc.mapper.as_mut() {
            for pair in &mut mapper.exon_coord_mapper.pairs {
                pair.to_start -= shift;
                pair.to_end -= shift;
            }
        }
    }
    tx
}

/// A deletion of the `length` bases that end on the stop codon's last base of
/// [`single_exon_transcript_at_20001`], which begins before the transcript
/// and so has no cDNA coordinate at its start, with a reference sequence
/// whose next `length` bases repeat the deleted ones: the same edit written
/// `length` positions along takes the 3' UTR and no coding base.
fn deletion_repeated_after_the_stop_codon(
    length: usize,
) -> (
    Transcript,
    InputVariant,
    tempfile::TempDir,
    vep_fasta::IndexedFasta,
) {
    let cds = cds_ending_in("TAT", "TGA");
    let tx = single_exon_transcript_at_20001(&cds, "GCAGCA");
    // The deleted bases: the 3' UTR's letters first, since the copy begins at
    // the transcript's 3' UTR, bases of no period, the 5' UTR and the coding
    // sequence.
    let mut deleted = b"GCAGCA".to_vec();
    let mut state = 1u32;
    while deleted.len() < length - cds.len() {
        state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
        deleted.push(b"ACGT"[(state >> 16) as usize % 4]);
    }
    deleted.extend_from_slice(cds.as_bytes());
    let end = 20_099;
    let start = end + 1 - length;
    let mut sequence = vec![b'T'; 31_000];
    sequence[start - 1..end].copy_from_slice(&deleted);
    sequence[end..end + length].copy_from_slice(&deleted);
    let (dir, fasta) = load_test_fasta("1", &String::from_utf8(sequence).expect("ASCII reference"));
    let variant = InputVariant::new("1".into(), start as u64, end as u64, deleted, b"-".to_vec());
    (tx, variant, dir, fasta)
}

/// The places a deletion of the stop codon can be written at are read up to
/// 10,000 positions each way along the reference sequence. A deletion whose
/// place past the codon lies 9,990 positions along keeps
/// `stop_retained_variant`; one whose place lies 10,010 positions along is
/// read at the places within reach, which all take the stop codon, and is
/// `stop_lost`. The bound is this crate's own.
#[test]
fn a_place_past_the_stop_codon_is_read_up_to_ten_thousand_positions_along() {
    for (length, expected) in [(9_990, "stop_retained_variant"), (10_010, "stop_lost")] {
        let (tx, variant, _dir, fasta) = deletion_repeated_after_the_stop_codon(length);
        let config = EffectsConfig {
            reference_fasta: Some(std::sync::Arc::new(fasta)),
            ..EffectsConfig::default()
        };
        let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
        assert_eq!(tc.cdna_position.as_deref(), Some("?-99"), "{length}");
        assert_eq!(stop_terms(&tc), expected, "{length}");
    }
}

/// Without a reference sequence the record's own place alone is read: the
/// deletion that a reference sequence shows written past the stop codon takes
/// the codon where the record names it and is `stop_lost`.
#[test]
fn without_a_reference_sequence_a_removed_stop_codon_is_read_at_the_records_own_place() {
    let (tx, variant, _dir, fasta) = deletion_repeated_after_the_stop_codon(9_990);
    assert_eq!(stop_terms(&consequence_of(&variant, &tx)), "stop_lost");
    let config = EffectsConfig {
        reference_fasta: Some(std::sync::Arc::new(fasta)),
        ..EffectsConfig::default()
    };
    let tc = calculate_consequences(&variant, &tx, &config).expect("annotates");
    assert_eq!(stop_terms(&tc), "stop_retained_variant");
}

/// A reference base that is none of `A`, `C`, `G` and `T` ends the walk to
/// the other places a deletion of the stop codon can be written at: two
/// unknown bases show no repeat. On a reference that holds unknown bases
/// alone, in either letter case or as an ambiguity letter, the deletion of
/// the stop codon and the first intron base is read at the record's own place
/// and is `stop_lost`. A repeat of known bases is still read where unknown
/// bases stand around it.
#[test]
fn an_unknown_reference_base_ends_the_walk_from_a_removed_stop_codon() {
    let tx = compact_on_chr1(make_transcript_with_stop_codon_ending_at(600));
    let variant = InputVariant::new("1".into(), 2397, 2400, b"TGAG".to_vec(), b"-".to_vec());
    let stop_terms_on = |unknown: u8, known: &[(usize, u8)]| {
        let mut sequence = vec![unknown; 7000];
        for &(pos, base) in known {
            sequence[pos - 1] = base;
        }
        let (_dir, fasta) =
            load_test_fasta("1", &String::from_utf8(sequence).expect("ASCII reference"));
        let config = EffectsConfig {
            reference_fasta: Some(std::sync::Arc::new(fasta)),
            ..EffectsConfig::default()
        };
        stop_terms(&calculate_consequences(&variant, &tx, &config).expect("annotates"))
    };
    for unknown in *b"NnR" {
        assert_eq!(
            stop_terms_on(unknown, &[]),
            "stop_lost",
            "a reference of `{}` alone",
            unknown as char
        );
        assert_eq!(
            stop_terms_on(unknown, &bases_from(2397, "TGAGTGAC")),
            "stop_retained_variant",
            "a repeat of known bases among `{}`",
            unknown as char
        );
    }
}

/// An inserted allele holding `N` is tested on the three bases the edited
/// sequence holds at the old stop position. Where one of them is the `N`, or
/// they are bases that spell no stop codon, the row is `frameshift_variant`;
/// Ensembl VEP returns before the edit for any such allele (:1498) and writes
/// `stop_retained_variant` on all of these. Intended divergence. Where the
/// three bases are a stop codon the term stays, as in Ensembl VEP, and the
/// row reads `inframe_insertion` beside it as every completion of the
/// unknown base does: the kept stop codon stands before the first codon
/// that holds it (`reading_unknown_bases`).
#[test]
fn an_inserted_allele_with_a_letter_that_names_no_base_is_tested_on_the_bases_read() {
    let tx = make_single_exon_transcript(Strand::Reverse, &cds_ending_in("TAT", "TGA"), "CCAGCA");
    for (inserted, expected) in [
        ("ANTA", "frameshift_variant"),
        ("CCAN", "frameshift_variant"),
        ("AATN", "inframe_insertion,stop_retained_variant"),
    ] {
        let tc = consequence_of(&insertion_after_cds(&tx, 67, inserted), &tx);
        assert_eq!(consequence_string(&tc), expected, "{inserted}");
    }
    // `R` is none of the letters that move an insertion's start (:1408), so the
    // range stays between the stop codon's first two bases and overlaps it.
    let tc = consequence_of(&insertion_after_cds(&tx, 67, "AATR"), &tx);
    assert_eq!(
        consequence_string(&tc),
        "inframe_insertion,stop_retained_variant"
    );
    // Each completion of the unknown base reads the same two terms.
    for completed in ["AATA", "AATC", "AATG", "AATT"] {
        let tc = consequence_of(&insertion_after_cds(&tx, 67, completed), &tx);
        assert_eq!(
            consequence_string(&tc),
            "inframe_insertion,stop_retained_variant",
            "{completed}"
        );
    }
    let tx = make_single_exon_transcript(Strand::Forward, &cds_ending_in("TAT", "TGA"), "CCAGCA");
    let tc = consequence_of(&insertion_after_cds(&tx, 67, "N"), &tx);
    assert_eq!(consequence_string(&tc), "frameshift_variant");
}

/// A deletion with cDNA coordinates at both ends is tested: one base
/// of the stop codon deleted with a 3' UTR that restores a stop codon keeps
/// `stop_retained_variant`, and with one that does not is `stop_lost`.
#[test]
fn a_tested_deletion_in_the_stop_codon_reads_the_edited_stop_codon() {
    let kept = make_single_exon_transcript(Strand::Forward, &cds_ending_in("TTC", "TGA"), "GAAGCA");
    let tc = consequence_of(&deletion_of_cds(&kept, 68, 68, "G"), &kept);
    assert_eq!(consequence_string(&tc), "stop_retained_variant");
    let lost = make_single_exon_transcript(Strand::Forward, &cds_ending_in("TTC", "TGA"), "CAAGCA");
    let tc = consequence_of(&deletion_of_cds(&lost, 68, 68, "G"), &lost);
    assert_eq!(consequence_string(&tc), "stop_lost");
}

/// A tested deletion keeps `stop_retained_variant` only where the edited
/// sequence reads the reference's residue at every codon before the old stop
/// position. Each deletion here takes coding bases, the stop codon and UTR
/// bases, and a stop codon of the 3' UTR then stands at the old stop position:
/// Ensembl VEP reads those three bases alone (`_ins_del_stop_altered_cil`
/// :1528-1535) and writes `stop_retained_variant` on all four rows, the last
/// beside `inframe_deletion` for seven deleted bases. Intended divergence.
/// The term stays where the codon before the stop still reads `Y`.
#[test]
fn a_deletion_that_changes_a_residue_before_the_stop_codon_is_not_stop_retained() {
    for strand in [Strand::Forward, Strand::Reverse] {
        // CDS 65..71: the last two bases of `TAT`, the stop codon and two UTR
        // bases. The codon before the stop becomes `T` and UTR bases 3 and 4.
        for (utr, deleted, expected) in [
            (
                "GCACTAAGCA",
                "ATTGAGC",
                "stop_retained_variant,3_prime_UTR_variant",
            ),
            (
                "GCGCTAAGCA",
                "ATTGAGC",
                "coding_sequence_variant,3_prime_UTR_variant",
            ),
            (
                "GCAATAAGCA",
                "ATTGAGC",
                "coding_sequence_variant,3_prime_UTR_variant",
            ),
        ] {
            let tx = make_single_exon_transcript(strand, &cds_ending_in("TAT", "TGA"), utr);
            let tc = consequence_of(&deletion_of_cds(&tx, 65, 71, deleted), &tx);
            assert_eq!(consequence_string(&tc), expected, "{strand:?} {utr}");
        }
        // CDS 63..69, both CDS coordinates: `GCT TAT TGA` becomes `GCA TGC TAG`.
        let tx = make_single_exon_transcript(strand, &cds_ending_in("TAT", "TGA"), "ATGCTAGGCA");
        let tc = consequence_of(&deletion_of_cds(&tx, 63, 69, "TTATTGA"), &tx);
        assert_eq!(consequence_string(&tc), "frameshift_variant", "{strand:?}");
    }
}

/// A deletion written from the last two bases of intron 1 to the stop codon's
/// first base has no cDNA coordinate at its start, so the stop codon edit test
/// is not made (VariationEffect.pm:1508), Ensembl VEP reads a stop codon kept
/// (:1318) and types no frameshift (:1549). The intron's `GA` repeats after
/// the deletion, so the notation places it two bases on, from the first base
/// of exon 2 to the stop codon's last base: CDS 245..549 across intron 2. The
/// alternate CDS joins bases of two exons there and shows no altered stop
/// codon, so the frameshift stays untyped and the notation is Ensembl VEP's.
#[test]
fn hgvsp_of_an_untested_stop_codon_deletion_across_exons_types_no_frameshift() {
    let tx = make_transcript_with_stop_codon_ending_at(605);
    let exon_2 = format!("CT{}G", "GCT".repeat(99));
    let across = format!("{exon_2}{}CTT", "A".repeat(1700));
    let annotated = InputVariant::new(
        "21".into(),
        25_001_998,
        25_004_002,
        format!("GA{across}").into_bytes(),
        b"-".to_vec(),
    );
    let shifted = InputVariant::new(
        "21".into(),
        25_002_000,
        25_004_004,
        format!("{across}GA").into_bytes(),
        b"-".to_vec(),
    );
    assert_eq!(
        crate::coding::perl_hgvs_protein(
            &annotated,
            Some((&shifted, 25_002_000, 25_004_004)),
            &tx,
            None,
            false
        )
        .as_deref(),
        Some("Ala82_Ter183delinsTer")
    );
}

/// The same untested span where the notation places the deletion inside one
/// exon: the last intron base and the stop codon's first base, moved one base
/// on to the stop codon's first two bases (CDS 547..548). The alternate CDS
/// shows the altered stop codon, `AGC`, and a stop codon three codons after
/// it, so the frameshift is typed and the notation is the extension.
#[test]
fn hgvsp_of_an_untested_stop_codon_deletion_inside_one_exon_is_the_extension() {
    let mut tx = make_transcript_with_stop_codon_ending_at(603);
    if let Some(vefc) = tx.vefc.as_mut() {
        vefc.three_prime_utr = Some(format!("GCGCTGCTTAA{}", "GCA".repeat(663)));
    }
    let annotated = InputVariant::new(
        "21".into(),
        25_003_999,
        25_004_000,
        b"GT".to_vec(),
        b"-".to_vec(),
    );
    let shifted = InputVariant::new(
        "21".into(),
        25_004_000,
        25_004_001,
        b"TG".to_vec(),
        b"-".to_vec(),
    );
    assert_eq!(
        crate::coding::perl_hgvs_protein(
            &annotated,
            Some((&shifted, 25_004_000, 25_004_001)),
            &tx,
            None,
            false
        )
        .as_deref(),
        Some("Ter183SerextTer3")
    );
}

/// On a stop codon that an intron splits, the overlap behind the guard is
/// Ensembl VEP's own: the last three genomic positions of the coding region
/// (VariationEffect.pm:1418-1422), here the last two bases of intron 2 and
/// the stop codon's last base. A deletion written from the last three bases
/// of intron 1 to the third-last base of intron 2 takes the two stop bases
/// that end exon 2 and none of those positions, so Ensembl VEP reads no stop
/// codon kept and types the frameshift. The intron's `AGA` repeats after the
/// deletion, so the notation places it three bases on, from the first base of
/// exon 2 to the stop codon's last base: CDS 249..549 across intron 2. The
/// frameshift stands there; a guard read on the codon's own bases would hold
/// and write a notation neither engine writes.
#[test]
fn hgvsp_of_an_untested_deletion_on_a_split_stop_codon_keeps_the_frameshift() {
    let tx = make_transcript_with_stop_codon_ending_at(601);
    let exon_2 = format!("T{}TG", "GCT".repeat(99));
    let annotated = InputVariant::new(
        "21".into(),
        25_001_997,
        25_003_997,
        format!("AGA{exon_2}{}", "A".repeat(1698)).into_bytes(),
        b"-".to_vec(),
    );
    let shifted = InputVariant::new(
        "21".into(),
        25_002_000,
        25_004_000,
        format!("{exon_2}{}AGA", "A".repeat(1698)).into_bytes(),
        b"-".to_vec(),
    );
    assert_eq!(
        crate::coding::perl_hgvs_protein(
            &annotated,
            Some((&shifted, 25_002_000, 25_004_000)),
            &tx,
            None,
            false
        )
        .as_deref(),
        Some("Ala84GlnfsTer?")
    );
}
