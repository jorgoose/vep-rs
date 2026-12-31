// Copyright (c) 2026-present Natera, Inc.
// Licensed under the Apache License, Version 2.0 (see LICENSE).

//! The five display columns of a transcript row, rendered as Ensembl VEP
//! renders them: `cDNA_position`, `CDS_position`, `Protein_position`,
//! `Amino_acids` and `Codons`.
//!
//! This is a port of the path Ensembl VEP takes for those columns and nothing
//! else; consequence terms come from [`crate::consequences`] and are never read
//! here. The pieces, with their Ensembl VEP sources:
//!
//! * `genomic2cdna`, `genomic2cds`, `genomic2pep`: `TranscriptMapper.pm`
//!   over the cached exon mapper pairs, with `Mapper.pm`'s `map_coordinates`
//!   and `map_insert` (an insertion maps the two flanking bases and swaps the
//!   result, so it prints as `end-start`). Each returns the mapped segments in
//!   transcript orientation; a `Gap` is a part of the variant that lies in an
//!   intron, outside the transcript, or (for CDS and peptide) in a UTR.
//! * Position strings: `format_coords` in `Utils.pm` over the first segment's
//!   start and the last segment's end (`BaseTranscriptVariation.pm`), so an
//!   end that falls in a gap prints `?`.
//! * Which columns a row carries: the `within_feature`, `exon` and `coding`
//!   predicates of `BaseVariationFeatureOverlapAllele.pm`
//!   (`_pre_consequence_predicates`), read by `OutputFactory.pm`.
//! * `Amino_acids` and `Codons`: `pep_allele_string`, `display_codon_allele_string`,
//!   `codon`, `display_codon`, `peptide` and `_get_alternate_cds` in
//!   `TranscriptVariationAllele.pm`, including the partial codon marker `X`.
//!   The alternate codon is cut from the alternate coding sequence alone, as
//!   the reference codon is cut from the reference one. Ensembl VEP cuts it
//!   from another string (lines 2422-2433 and 877): the alternate coding
//!   sequence, emptied by `_trim_incomplete_codon` where it is shorter than
//!   one codon, with the 3' UTR joined on. Its alternate codon so holds UTR
//!   bases where the coding sequence ends inside the codon, and UTR bases
//!   alone where a deletion leaves fewer than three coding bases.
//!
//! Ensembl VEP source citations name modules of ensembl-variation release/116
//! (`Bio/EnsEMBL/Variation/...`), except `TranscriptMapper.pm`, `Mapper.pm`,
//! `Transcript.pm` and `SeqEdit.pm` (ensembl core release/116, `Bio/EnsEMBL/`)
//! and `Utils.pm`, `OutputFactory.pm` and `OutputFactory/*.pm` (ensembl-vep
//! release/116.3, `Bio/EnsEMBL/VEP/`).

use crate::coding::{is_perl_unambiguous_dna, perl_translate_codon};
use smallvec::SmallVec;
use vep_core::consequence::{OwnSpanPositions, TranscriptConsequence};
use vep_core::transcript::{ExonCoordMapper, MapperPair, SeqEdit, Transcript, TranscriptMapper};
use vep_core::variant::InputVariant;

/// One mapped piece of a genomic range, in the target coordinate system.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Segment {
    /// A part that maps; `start > end` marks an insertion point.
    Coord { start: i64, end: i64, strand: i8 },
    /// A part with no counterpart in the target system.
    Gap { start: i64, end: i64 },
}

/// The mapped pieces of one range; a variant rarely crosses more than one
/// exon boundary, so the list lives inline.
pub(crate) type Segments = SmallVec<[Segment; 4]>;

impl Segment {
    fn is_gap(&self) -> bool {
        matches!(self, Segment::Gap { .. })
    }

    fn start(&self) -> i64 {
        match self {
            Segment::Coord { start, .. } | Segment::Gap { start, .. } => *start,
        }
    }

    fn end(&self) -> i64 {
        match self {
            Segment::Coord { end, .. } | Segment::Gap { end, .. } => *end,
        }
    }
}

/// Calls `f` on each pair overlapping `[start, end]`, in ascending genomic
/// order. Exon intervals are disjoint, so sorted by start they are sorted by
/// end too and the overlapping pairs are one contiguous run of the prebuilt
/// index; without a valid index the pairs are sorted and filtered here.
fn for_each_overlapping_pair<'a>(
    ecm: &'a ExonCoordMapper,
    start: i64,
    end: i64,
    mut f: impl FnMut(&'a MapperPair),
) {
    let pairs = &ecm.pairs;
    let idx = ecm.by_genomic_start();
    if idx.len() == pairs.len() {
        let lo = idx.partition_point(|&i| (pairs[i as usize].to_end as i64) < start);
        let hi = idx.partition_point(|&i| (pairs[i as usize].to_start as i64) <= end);
        for &i in &idx[lo.min(hi)..hi] {
            f(&pairs[i as usize]);
        }
        return;
    }
    let mut sorted: Vec<&MapperPair> = pairs.iter().collect();
    sorted.sort_by_key(|p| p.to_start);
    for pair in sorted {
        if (pair.to_start as i64) <= end && (pair.to_end as i64) >= start {
            f(pair);
        }
    }
}

/// `Mapper::map_coordinates` from the genomic side of the exon mapper.
fn map_coordinates(ecm: &ExonCoordMapper, start: i64, end: i64, strand: i8) -> Segments {
    if start == end + 1 {
        return map_insert(ecm, start, end, strand);
    }
    let mut result = Segments::new();
    let mut cur = start;
    let mut last_used: Option<&MapperPair> = None;
    for_each_overlapping_pair(ecm, start, end, |pair| {
        let (gs, ge) = (pair.to_start as i64, pair.to_end as i64);
        if cur < gs {
            result.push(Segment::Gap {
                start: cur,
                end: gs - 1,
            });
            cur = gs;
        }
        let (cs, ce) = (pair.from_start as i64, pair.from_end as i64);
        let (target_start, target_end) = if pair.ori == 1 {
            (cs + (cur - gs), if end > ge { ce } else { cs + (end - gs) })
        } else {
            (if end > ge { cs } else { ce - (end - gs) }, ce - (cur - gs))
        };
        result.push(Segment::Coord {
            start: target_start,
            end: target_end,
            strand: pair.ori * strand,
        });
        last_used = Some(pair);
        cur = ge + 1;
    });
    match last_used {
        None => result.push(Segment::Gap { start, end }),
        Some(p) if (p.to_end as i64) < end => result.push(Segment::Gap {
            start: p.to_end as i64 + 1,
            end,
        }),
        Some(_) => {}
    }
    if strand == -1 {
        result.reverse();
    }
    result
}

/// `Mapper::map_insert`: map the two bases flanking the insertion point and
/// turn the result back into a zero-length coordinate.
fn map_insert(ecm: &ExonCoordMapper, start: i64, end: i64, strand: i8) -> Segments {
    let (start, end) = (end, start);
    let coords = map_coordinates(ecm, start, end, strand);
    if coords.len() == 1 {
        let seg = match coords[0] {
            Segment::Coord { start, end, strand } => Segment::Coord {
                start: end,
                end: start,
                strand,
            },
            Segment::Gap { start, end } => Segment::Gap {
                start: end,
                end: start,
            },
        };
        return Segments::from_slice(&[seg]);
    }
    if coords.len() != 2 {
        return coords;
    }
    let (c1, c2) = if strand == -1 {
        (coords[1], coords[0])
    } else {
        (coords[0], coords[1])
    };
    let mut out = Segments::new();
    if let Segment::Coord {
        mut start,
        mut end,
        strand: cstrand,
    } = c1
    {
        if cstrand * strand == -1 {
            end -= 1;
        } else {
            start += 1;
        }
        out.push(Segment::Coord {
            start,
            end,
            strand: cstrand,
        });
    }
    if let Segment::Coord {
        mut start,
        mut end,
        strand: cstrand,
    } = c2
    {
        if cstrand * strand == -1 {
            start += 1;
        } else {
            end -= 1;
        }
        let seg = Segment::Coord {
            start,
            end,
            strand: cstrand,
        };
        if strand == -1 {
            out.insert(0, seg);
        } else {
            out.push(seg);
        }
    }
    out
}

/// Genomic range to cDNA segments, in transcript orientation.
pub(crate) fn genomic2cdna(
    mapper: &TranscriptMapper,
    start: i64,
    end: i64,
    strand: i8,
) -> Segments {
    map_coordinates(&mapper.exon_coord_mapper, start, end, strand)
}

/// Genomic range to CDS segments: cDNA segments with the UTR parts turned into
/// gaps and the coding parts renumbered from the coding start.
#[cfg(test)]
pub(crate) fn genomic2cds(mapper: &TranscriptMapper, start: i64, end: i64, strand: i8) -> Segments {
    cds_from_cdna(
        mapper,
        &genomic2cdna(mapper, start, end, strand),
        start,
        end,
    )
}

/// `genomic2cds` over already-mapped cDNA segments of the range `start..end`.
fn cds_from_cdna(mapper: &TranscriptMapper, cdna: &[Segment], start: i64, end: i64) -> Segments {
    let cstart = mapper.cdna_coding_start as i64;
    let cend = mapper.cdna_coding_end as i64;
    if mapper.cdna_coding_start == 0 {
        return Segments::from_slice(&[Segment::Gap { start, end }]);
    }
    let mut out = Segments::new();
    for &seg in cdna {
        match seg {
            Segment::Gap { .. } => out.push(seg),
            Segment::Coord {
                start: s,
                end: e,
                strand: cs,
            } => {
                if cs == -1 || e < cstart || s > cend {
                    out.push(Segment::Gap { start: s, end: e });
                    continue;
                }
                let mut cds_start = s - cstart + 1;
                let mut cds_end = e - cstart + 1;
                if s < cstart {
                    out.push(Segment::Gap {
                        start: s,
                        end: cstart - 1,
                    });
                    cds_start = 1;
                }
                let mut end_gap = None;
                if e > cend {
                    end_gap = Some(Segment::Gap {
                        start: cend + 1,
                        end: e,
                    });
                    cds_end = cend - cstart + 1;
                }
                out.push(Segment::Coord {
                    start: cds_start,
                    end: cds_end,
                    strand: cs,
                });
                if let Some(g) = end_gap {
                    out.push(g);
                }
            }
        }
    }
    out
}

/// Genomic range to peptide segments, allowing for an incomplete first codon.
#[cfg(test)]
pub(crate) fn genomic2pep(mapper: &TranscriptMapper, start: i64, end: i64, strand: i8) -> Segments {
    pep_from_cds(mapper, &genomic2cds(mapper, start, end, strand))
}

/// `genomic2pep` over already-mapped CDS segments.
fn pep_from_cds(mapper: &TranscriptMapper, cds: &[Segment]) -> Segments {
    let shift = if mapper.start_phase > 0 {
        mapper.start_phase as i64
    } else {
        0
    };
    cds.iter()
        .map(|seg| match *seg {
            Segment::Coord { start, end, strand } => Segment::Coord {
                start: (start + shift + 2).div_euclid(3),
                end: (end + shift + 2).div_euclid(3),
                strand,
            },
            gap => gap,
        })
        .collect()
}

/// The start of the first segment unless it is a gap.
fn first_start(segs: &[Segment]) -> Option<i64> {
    segs.first().filter(|s| !s.is_gap()).map(Segment::start)
}

/// The end of the last segment unless it is a gap.
fn last_end(segs: &[Segment]) -> Option<i64> {
    segs.last().filter(|s| !s.is_gap()).map(Segment::end)
}

/// The text of a position or number column, written from its last byte to its
/// first, so each number's digits land in place as they are divided off.
struct ColumnText {
    /// Room for three 64-bit integers with their signs and two separators.
    bytes: [u8; 64],
    start: usize,
}

impl ColumnText {
    fn new() -> Self {
        ColumnText {
            bytes: [0; 64],
            start: 64,
        }
    }

    fn prepend(&mut self, byte: u8) {
        self.start -= 1;
        self.bytes[self.start] = byte;
    }

    fn prepend_integer(&mut self, value: i64) {
        let mut rest = value.unsigned_abs();
        loop {
            self.prepend(b'0' + (rest % 10) as u8);
            rest /= 10;
            if rest == 0 {
                break;
            }
        }
        if value < 0 {
            self.prepend(b'-');
        }
    }

    /// One end of a range: its coordinate, or `?` where it is undefined.
    fn prepend_end(&mut self, end: Option<i64>) {
        match end {
            Some(coordinate) => self.prepend_integer(coordinate),
            None => self.prepend(b'?'),
        }
    }

    fn into_string(self) -> String {
        std::str::from_utf8(&self.bytes[self.start..])
            .expect("digits and separators are ASCII")
            .to_owned()
    }
}

/// `Utils::format_coords`: `start-end`, a single value when equal, the two
/// swapped when start exceeds end, `?` for an undefined end, `-` for neither.
pub(crate) fn format_coords(start: Option<i64>, end: Option<i64>) -> String {
    let (first, last) = match (start, end) {
        (None, None) => return "-".to_string(),
        (Some(s), Some(e)) if s > e => (end, start),
        _ => (start, end),
    };
    let mut text = ColumnText::new();
    text.prepend_end(last);
    if first != last {
        text.prepend(b'-');
        text.prepend_end(first);
    }
    text.into_string()
}

/// `format_coords` as a column value: `None` where it would print `-`.
fn coords_column(start: Option<i64>, end: Option<i64>) -> Option<String> {
    if start.is_none() && end.is_none() {
        return None;
    }
    Some(format_coords(start, end))
}

fn overlap(a_start: i64, a_end: i64, b_start: i64, b_end: i64) -> bool {
    a_end >= b_start && a_start <= b_end
}

/// The bases each exon stretches by when the transcript has a frameshift
/// intron: a variant in such an intron, up to 12 bases long, counts as exonic.
fn exon_stretch(transcript: &Transcript) -> i64 {
    if transcript.facts().has_frameshift_intron {
        12
    } else {
        0
    }
}

/// Whether the variant overlaps an exon, each stretched by [`exon_stretch`].
fn overlaps_an_exon(transcript: &Transcript, min_vf: i64, max_vf: i64) -> bool {
    let stretch = exon_stretch(transcript);
    transcript.exons.iter().any(|e| {
        overlap(
            min_vf,
            max_vf,
            e.start as i64 - stretch,
            e.end as i64 + stretch,
        )
    })
}

/// `a-b/total` for the 1-based ordinals of the features that the span
/// `fetched` overlaps once each is stretched by `reach` bases and the span
/// `placed` strictly overlaps, or `None` when there is none.
fn number_string(
    features: &[(i64, i64)],
    fetched: (i64, i64),
    reach: i64,
    placed: (i64, i64),
) -> Option<String> {
    // Both overlaps at once: the later of the two starts and the earlier of
    // the two ends bound every feature that passes the two tests.
    let from = placed.0.max(fetched.0 - reach);
    let to = placed.1.min(fetched.1 + reach);
    let (mut first, mut last) = (0, 0);
    for (number, &(start, end)) in (1..).zip(features) {
        if start <= to && end >= from {
            if first == 0 {
                first = number;
            }
            last = number;
        }
    }
    if first == 0 {
        return None;
    }
    let mut text = ColumnText::new();
    text.prepend_integer(features.len() as i64);
    text.prepend(b'/');
    text.prepend_integer(last);
    if first != last {
        text.prepend(b'-');
        text.prepend_integer(first);
    }
    Some(text.into_string())
}

/// `EXON` and `INTRON` of a row as VEP prints them with `--numbers`
/// (`BaseTranscriptVariation::exon_number`, `intron_number`), as a range of
/// ordinals over the total, once `variant` lies within the transcript.
///
/// `variant` is the span the consequences were called on and `placed` the span
/// the input gave; they differ only under `--shift_3prime 1`. VEP fetches the
/// overlapped exons and introns while it evaluates the predicates, at the
/// shifted span (`_bvfo_preds`, BaseVariationFeatureOverlapAllele.pm:454-516),
/// each exon stretched by 12 bases on a transcript with a frameshift intron
/// and each intron reaching 3 bases past its ends, and keeps that list on the
/// overlap; `exon_number` and `intron_number` then number the fetched features
/// the placed span strictly overlaps (BaseTranscriptVariation.pm:679-760), so
/// a shift across an exon boundary leaves both columns empty.
pub(crate) fn exon_intron_numbers(
    variant: &InputVariant,
    placed: &InputVariant,
    transcript: &Transcript,
) -> (Option<String>, Option<String>) {
    let (vf_start, vf_end) = (variant.start as i64, variant.end as i64);
    let (tx_start, tx_end) = (transcript.start as i64, transcript.end as i64);
    let (min_vf, max_vf) = if vf_start > vf_end {
        (vf_end, vf_start)
    } else {
        (vf_start, vf_end)
    };
    if !overlap(vf_start, vf_end, tx_start, tx_end) {
        return (None, None);
    }
    if variant.is_structural && vf_start <= tx_start && vf_end >= tx_end {
        return (None, None);
    }
    let stretch = exon_stretch(transcript);
    let placed = (placed.start as i64, placed.end as i64);
    let ordinals = transcript.feature_ordinals();
    let fetched = (min_vf, max_vf);
    let exon = number_string(&ordinals.exons, fetched, stretch, placed);
    let intron = number_string(&ordinals.introns, fetched, 3, placed);
    (exon, intron)
}

// ---------------------------------------------------------------------------
// Alleles.

/// A codon window or peptide: a handful of bases, inline.
type Bases = SmallVec<[u8; 16]>;

/// One allele of the variant, as given on the variant's strand
/// (`variation_feature_seq`).
struct Allele<'a> {
    vf_seq: &'a [u8],
    is_reference: bool,
}

/// Everything the codon and peptide rules read for one (variant, transcript).
struct CodingContext<'a> {
    cds: &'a [u8],
    /// The cached translation, SeqEdits applied, for the reference peptide of a
    /// cache without `seq_edits`.
    pep_seq: &'a [u8],
    /// The translation's SeqEdits, applied to the reference peptide.
    seq_edits: &'a [SeqEdit],
    codon_table: u8,
    /// The transcript's cDNA coding start, for the codon position.
    cdna_coding_start: Option<i64>,
    phase_offset: i64,
    cdna_start: Option<i64>,
    cds_start: Option<i64>,
    cds_end: Option<i64>,
    pep_start: Option<i64>,
    pep_end: Option<i64>,
    reverse: bool,
    /// Whether the row reads a peptide for an alternate allele that holds
    /// unknown bases; `false` for an allele of known bases.
    unknown_alt_translated: bool,
}

/// Perl's rvalue `substr($s, $offset, $len)`: the empty string when the offset
/// is at or beyond the end (Perl gives undef there, which the callers treat as
/// empty), a truncated slice when the length runs past the end.
fn substr(s: &[u8], offset: i64, len: i64) -> &[u8] {
    if offset < 0 || len <= 0 || offset as usize >= s.len() {
        return &[];
    }
    let start = offset as usize;
    let end = (start + len as usize).min(s.len());
    &s[start..end]
}

/// The alternate coding sequence as pieces, read without joining them:
/// reference CDS up to the variant, the allele, the reference CDS after the
/// variant. Ensembl VEP's `_get_alternate_cds` empties the three where they
/// hold fewer than three bases and joins the 3' UTR on after them
/// (TranscriptVariationAllele.pm:2422-2433); here a codon window holds the
/// bases of the alternate coding sequence and ends where it ends.
struct AltCds<'a> {
    pieces: [&'a [u8]; 3],
}

impl<'a> AltCds<'a> {
    fn substr(&self, offset: i64, len: i64) -> Bases {
        let total: usize = self.pieces.iter().map(|p| p.len()).sum();
        if offset < 0 || len <= 0 || offset as usize >= total {
            return Bases::new();
        }
        let mut out = Bases::with_capacity(len as usize);
        let mut skip = offset as usize;
        let mut want = len as usize;
        for piece in self.pieces {
            if want == 0 {
                break;
            }
            if skip >= piece.len() {
                skip -= piece.len();
                continue;
            }
            let take = (piece.len() - skip).min(want);
            out.extend_from_slice(&piece[skip..skip + take]);
            want -= take;
            skip = 0;
        }
        out
    }
}

/// `TranscriptVariationAllele::codon`: the codon window of one allele. An
/// empty window is Perl's undefined substr, which prints `-` for both the codon
/// and the peptide.
fn codon(ctx: &CodingContext, allele: &Allele) -> Option<Bases> {
    let (Some(tr_start), Some(tr_end)) = (ctx.pep_start, ctx.pep_end) else {
        return None;
    };
    if tr_start == 0 || tr_end == 0 || !vep_core::codon::seq_is_dna(allele.vf_seq) {
        return None;
    }
    let codon_cds_start = tr_start * 3 - 2;
    let codon_cds_end = tr_end * 3;
    let codon_len = codon_cds_end - codon_cds_start + 1;
    let (Some(cds_start), Some(cds_end)) = (ctx.cds_start, ctx.cds_end) else {
        return None;
    };
    let vf_nt_len = cds_end - cds_start + 1;
    // `seq_length` of a DNA allele: `-` counts as 0.
    let allele_len = if allele.vf_seq == b"-" {
        0
    } else {
        allele.vf_seq.len() as i64
    };

    if allele.is_reference {
        return Some(Bases::from_slice(substr(
            ctx.cds,
            codon_cds_start - 1,
            codon_len,
        )));
    }
    // _get_alternate_cds
    if cds_end as usize > ctx.cds.len() {
        return None;
    }
    let upstream = &ctx.cds[..((cds_start - 1).max(0) as usize).min(ctx.cds.len())];
    let downstream = &ctx.cds[(cds_end.max(0) as usize).min(ctx.cds.len())..];
    let mut alt = Bases::from_slice(allele.vf_seq);
    if let Some(i) = alt.iter().position(|b| *b == b'-') {
        alt.remove(i);
    }
    // An allele given on the strand opposite the transcript's is read
    // reverse-complemented, IUPAC letters included (`_get_alternate_cds`,
    // TranscriptVariationAllele.pm:2413-2417, through Ensembl's `reverse_comp`).
    if !alt.is_empty() && ctx.reverse {
        alt.reverse();
        for b in &mut alt {
            *b = vep_core::codon::complement_base(*b);
        }
    }
    let alt_cds = AltCds {
        pieces: [upstream, alt.as_slice(), downstream],
    };
    Some(alt_cds.substr(codon_cds_start - 1, codon_len + (allele_len - vf_nt_len)))
}

/// `TranscriptVariationAllele::peptide` over the allele's codon window.
fn peptide(ctx: &CodingContext, allele: &Allele, window: Option<&Bases>) -> Option<Bases> {
    // An alternate allele that holds unknown bases is translated on a row
    // that reads its peptide (`coding::unknown_bases_allele_is_translated`).
    if !is_perl_unambiguous_dna(allele.vf_seq)
        && (allele.is_reference || !ctx.unknown_alt_translated)
    {
        return None;
    }
    let codon = window?;
    if codon.is_empty() {
        return Some(Bases::from_slice(b"-"));
    }
    let whole_len = codon.len() / 3 * 3;
    let mut pep: Bases = codon[..whole_len]
        .chunks(3)
        .map(|c| perl_translate_codon(c, ctx.codon_table))
        .collect();
    // SeqEdits apply to the reference peptide only, as `coding::peptide` applies them.
    if allele.is_reference {
        if let (Some(a), Some(b)) = (ctx.pep_start, ctx.pep_end) {
            let mut edited = pep.to_vec();
            if !crate::coding::edit_reference_peptide(
                &mut edited,
                ctx.seq_edits,
                ctx.pep_seq,
                ctx.cds,
                ctx.codon_table,
                a.min(b),
                a.max(b),
            ) {
                return None;
            }
            pep = Bases::from_slice(&edited);
        }
    }
    if whole_len < codon.len() && pep.as_slice() != b"*" {
        pep.push(b'X');
    }
    if pep.is_empty() {
        pep.push(b'-');
    }
    Some(pep)
}

/// `TranscriptVariation::codon_position`: 1-based position of the variant's
/// first base within its codon.
fn codon_position(ctx: &CodingContext) -> Option<i64> {
    let (Some(cdna_start), Some(coding_start)) = (ctx.cdna_start, ctx.cdna_coding_start) else {
        return None;
    };
    Some((cdna_start - coding_start + ctx.phase_offset).rem_euclid(3) + 1)
}

/// `TranscriptVariationAllele::display_codon`: the codon window in lower case
/// with this allele's own bases in upper case. The allele on the transcript's
/// strand has the length of the given one, so the window is read off `vf_seq`.
fn display_codon(ctx: &CodingContext, allele: &Allele, window: Option<&Bases>) -> Option<Bases> {
    let codon = window?;
    if codon.is_empty() {
        return Some(Bases::from_slice(b"-"));
    }
    let mut display: Bases = codon.iter().map(|b| b.to_ascii_lowercase()).collect();
    if let Some(pos) = codon_position(ctx) {
        if allele.vf_seq != b"-" {
            let from = ((pos - 1).max(0) as usize).min(display.len());
            let to = (from + allele.vf_seq.len()).min(display.len());
            for b in &mut display[from..to] {
                *b = b.to_ascii_uppercase();
            }
        }
    }
    Some(display)
}

/// The codon windows of both alleles, each computed once; the peptide and
/// display-codon rules read them.
struct AlleleWindows {
    reference: Option<Bases>,
    alt: Option<Bases>,
}

impl AlleleWindows {
    fn new(ctx: &CodingContext, reference: &Allele, alt: &Allele) -> Self {
        AlleleWindows {
            reference: codon(ctx, reference),
            alt: codon(ctx, alt),
        }
    }

    /// `pep_allele_string`: the reference peptide, then `/` and the alternate
    /// when it differs.
    fn pep_allele_string(
        &self,
        ctx: &CodingContext,
        reference: &Allele,
        alt: &Allele,
    ) -> Option<String> {
        let pep = peptide(ctx, alt, self.alt.as_ref())?;
        let ref_pep = peptide(ctx, reference, self.reference.as_ref())?;
        let mut s = String::with_capacity(ref_pep.len() + 1 + pep.len());
        s.push_str(&String::from_utf8_lossy(&ref_pep));
        if ref_pep != pep {
            s.push('/');
            s.push_str(&String::from_utf8_lossy(&pep));
        }
        Some(s)
    }

    /// `display_codon_allele_string`: `ref/alt` display codons.
    fn display_codon_allele_string(
        &self,
        ctx: &CodingContext,
        reference: &Allele,
        alt: &Allele,
    ) -> Option<String> {
        let alt_codon = display_codon(ctx, alt, self.alt.as_ref())?;
        let ref_codon = display_codon(ctx, reference, self.reference.as_ref())?;
        let mut s = String::with_capacity(ref_codon.len() + 1 + alt_codon.len());
        s.push_str(&String::from_utf8_lossy(&ref_codon));
        s.push('/');
        s.push_str(&String::from_utf8_lossy(&alt_codon));
        Some(s)
    }
}

// ---------------------------------------------------------------------------
// Row assembly.

/// The five display columns of one row; `None` prints as `-`. The three
/// totals are the lengths `--total_length` appends to the positions
/// (`OutputFactory.pm` `TranscriptVariationAllele_to_output_hash`): the
/// transcript's cDNA length (`cdna_length`: its exon length sum with its
/// `_rna_edit` attributes applied) whenever the variant overlaps an exon, the
/// cached coding sequence's length and the cached peptide's length whenever the
/// variant lies in the coding region and the sequence is present; each is set
/// whether or not its position is, so the writers print `-/<total>` where
/// Ensembl VEP appends to its placeholder.
#[derive(Debug, Default, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub struct DisplayFields {
    pub cdna_position: Option<String>,
    pub cds_position: Option<String>,
    pub protein_position: Option<String>,
    pub cdna_total: Option<u32>,
    pub cds_total: Option<u32>,
    pub protein_total: Option<u32>,
    pub amino_acids: Option<String>,
    pub codons: Option<String>,
    /// The residues the variant maps to, as `BaseTranscriptVariation`'s
    /// `translation_start` and `translation_end` give them before the column
    /// orders them: an insertion's start is one past its end. `None` when
    /// either end is unmapped.
    pub translation_span: Option<(i64, i64)>,
    /// `translation_start` alone, set whenever the start residue is mapped,
    /// the end mapped or not: [`TranscriptConsequence::protein_start`].
    pub protein_start: Option<i64>,
    /// The span's own positions once `Self::record_span_positions` has put
    /// another span's in the three position columns; `None` while the columns
    /// are the span's own.
    pub own_span_positions: Option<Box<OwnSpanPositions>>,
    /// [`TranscriptConsequence::record_span_in_cds`]: whether the record's span
    /// maps to a CDS coordinate once `Self::record_span_positions` has mapped
    /// it.
    pub record_span_in_cds: bool,
    /// The span's `exon` predicate (`_bvfo_preds`,
    /// BaseVariationFeatureOverlapAllele.pm:511-516), which admits
    /// `cDNA_position`.
    exon: bool,
    /// The span's `coding` predicate
    /// (BaseVariationFeatureOverlapAllele.pm:540-557), which admits
    /// `CDS_position` and `Protein_position`.
    coding: bool,
    /// Whether the span's `cds_coords` hold a Coordinate, the test `within_cds`
    /// makes (VariationEffect.pm:645-651); false for a span `coding` admits on
    /// Gaps alone.
    has_cds_coordinate: bool,
}

impl DisplayFields {
    /// Writes the five columns, the three totals and the own-span positions
    /// onto `tc`.
    pub(crate) fn write_to(self, tc: &mut TranscriptConsequence) {
        tc.cdna_position = self.cdna_position;
        tc.cds_position = self.cds_position;
        tc.protein_position = self.protein_position;
        tc.cdna_total = self.cdna_total;
        tc.cds_total = self.cds_total;
        tc.protein_total = self.protein_total;
        tc.protein_start = self
            .protein_start
            .and_then(|start| u32::try_from(start).ok())
            .filter(|start| *start > 0);
        tc.amino_acids = self.amino_acids;
        tc.codons = self.codons;
        tc.own_span_positions = self.own_span_positions;
        tc.record_span_in_cds = self.record_span_in_cds;
    }

    /// An allele of a `--minimal` split prints the positions of the record's
    /// span ([`InputVariant::original_start`] to `original_end`) in the columns
    /// its own span admits: Ensembl VEP clears every merged allele's cached
    /// positions (`clear_shifting_variables`, TranscriptVariationAllele.pm:502-517)
    /// and recomputes them from the feature the rejoin pointed it at, the record
    /// (OutputFactory.pm:2300-2302, 2323), while the `exon` and `coding`
    /// predicates that gate the columns (OutputFactory.pm:1733-1750) were cached
    /// on the allele before the rejoin (BaseVariationFeatureOverlapAllele.pm:340,
    /// 394), as its codons and consequences were; the allele's own positions
    /// move to `own_span_positions` for the VCF and JSON formats, which clear the
    /// cached positions before the rejoin (OutputFactory/VCF.pm:305-308,
    /// OutputFactory/JSON.pm:217-220). Whether the record span maps to a CDS
    /// coordinate is kept as [`Self::record_span_in_cds`], the `within_cds` the
    /// `--coding_only` filter asks of the rejoined row
    /// (`Utils/VariationEffect.pm:642-652`). Any other allele keeps the
    /// positions of its own span.
    pub(crate) fn record_span_positions(
        &mut self,
        variant: &InputVariant,
        transcript: &Transcript,
    ) {
        let (Some(start), Some(end)) = (variant.original_start, variant.original_end) else {
            return;
        };
        let (record, _) =
            span_positions(variant.is_structural, transcript, start as i64, end as i64);
        self.record_span_in_cds = record.has_cds_coordinate;
        let own = OwnSpanPositions {
            cdna: self.cdna_position.take(),
            cds: self.cds_position.take(),
            protein: self.protein_position.take(),
        };
        if self.exon {
            self.cdna_position = record.cdna_position;
        }
        if self.coding {
            self.cds_position = record.cds_position;
            self.protein_position = record.protein_position;
            self.protein_start = record.protein_start;
        }
        self.own_span_positions = Some(Box::new(own));
    }
}

/// What the coding part of the display columns reads once the span's positions
/// are mapped: the span's cDNA coordinates and its CDS and peptide bounds.
struct CodingSpan {
    cdna: Segments,
    cds_start: Option<i64>,
    cds_end: Option<i64>,
    pep_start: Option<i64>,
    pep_end: Option<i64>,
}

/// The length of the transcript's cDNA: its exons and its `_rna_edit`
/// attributes together, each edit replacing cDNA `start..=end` by its bases
/// (`Transcript::length` with the edits applied, Transcript.pm:1670-1678;
/// `SeqEdit::length_diff`, SeqEdit.pm:297 after :144). Ensembl VEP prints the
/// exons' length alone on an edited transcript: the transcript its cache
/// stores carries no `edits_enabled`, the test of Transcript.pm:1675.
fn cdna_length(transcript: &Transcript) -> u32 {
    let exons = transcript.spliced_length();
    if transcript.refseq_alignment().is_none() {
        return exons;
    }
    let edits: i128 = transcript
        .attributes
        .iter()
        .filter(|attribute| &*attribute.code == "_rna_edit")
        .filter_map(|attribute| {
            let mut fields = attribute.value.split_whitespace();
            let start: i64 = fields.next()?.parse().ok()?;
            let end: i64 = fields.next()?.parse().ok()?;
            let bases = fields.next().map_or(0, str::len) as i128;
            Some(bases - (i128::from(end) - i128::from(start) + 1))
        })
        .sum();
    u32::try_from(i128::from(exons) + edits).unwrap_or(exons)
}

/// The position columns and totals of the span `vf_start..=vf_end` against
/// `transcript` (`cDNA_position`, `CDS_position`, `Protein_position`), with the
/// coding coordinates the codon columns read when the span reaches the coding
/// sequence. `is_structural` is the variant's class: a structural variant
/// covering the whole transcript carries no exon predicate and so no positions.
fn span_positions(
    is_structural: bool,
    transcript: &Transcript,
    vf_start: i64,
    vf_end: i64,
) -> (DisplayFields, Option<CodingSpan>) {
    let mut out = DisplayFields::default();
    let (tx_start, tx_end) = (transcript.start as i64, transcript.end as i64);
    let (min_vf, max_vf) = if vf_start > vf_end {
        (vf_end, vf_start)
    } else {
        (vf_start, vf_end)
    };

    // within_feature; a structural variant covering the whole transcript
    // carries no exon predicate and so no positions.
    if !overlap(vf_start, vf_end, tx_start, tx_end) {
        return (out, None);
    }
    if is_structural && vf_start <= tx_start && vf_end >= tx_end {
        return (out, None);
    }
    if !overlaps_an_exon(transcript, min_vf, max_vf) {
        return (out, None);
    }
    let Some(mapper) = transcript.vefc.as_ref().and_then(|v| v.mapper.as_ref()) else {
        return (out, None);
    };
    let strand = transcript.strand.as_i8();
    let mut cdna = genomic2cdna(mapper, vf_start, vf_end, strand);
    // An insertion on bases the model holds and the genome lacks stands at
    // the point after the base 5' of it where the genome is the model's
    // reference, the span `coding::perl_span` gives the row's terms.
    let spans_model_bases = matches!(
        cdna.as_slice(),
        [Segment::Coord { start, .. }, Segment::Coord { end, .. }] if start <= end
    );
    if vf_start == vf_end + 1 && spans_model_bases && crate::coding::genome_is_reference(transcript)
    {
        cdna.truncate(1);
    }
    out.exon = true;
    out.cdna_position = coords_column(first_start(&cdna), last_end(&cdna));
    out.cdna_total = Some(cdna_length(transcript));

    // coding
    let (Some(coding_start), Some(coding_end)) =
        (transcript.coding_region_start, transcript.coding_region_end)
    else {
        return (out, None);
    };
    if coding_start == 0 || coding_end == 0 {
        return (out, None);
    }
    if !overlap(min_vf, max_vf, coding_start as i64, coding_end as i64) {
        return (out, None);
    }
    let cds = cds_from_cdna(mapper, &cdna, vf_start, vf_end);
    // The `coding` predicate holds for any non-empty `cds_coords`, a lone Gap
    // included (BaseVariationFeatureOverlapAllele.pm:543-557), so an insertion
    // between a UTR and the CDS prints `-/<total>` in the CDS and protein
    // columns; `within_cds` asks for a Coordinate (VariationEffect.pm:645-651).
    if cds.is_empty() {
        return (out, None);
    }
    out.has_cds_coordinate = cds.iter().any(|segment| !segment.is_gap());
    let phase_offset = transcript.facts().start_phase_offset as i64;
    let cds_start = first_start(&cds).map(|s| s + phase_offset);
    let cds_end = last_end(&cds).map(|e| e + phase_offset);
    let vefc = transcript.vefc.as_ref();
    let cached_length =
        |sequence: Option<&str>| sequence.filter(|s| !s.is_empty()).map(|s| s.len() as u32);
    out.coding = true;
    out.cds_position = coords_column(cds_start, cds_end);
    out.cds_total = cached_length(vefc.and_then(|v| v.translateable_seq.as_deref()));
    let pep = pep_from_cds(mapper, &cds);
    let (pep_start, pep_end) = (first_start(&pep), last_end(&pep));
    out.protein_position = coords_column(pep_start, pep_end);
    out.protein_total = cached_length(vefc.and_then(|v| v.peptide.as_deref()));
    out.translation_span = pep_start.zip(pep_end);
    out.protein_start = pep_start;
    (
        out,
        Some(CodingSpan {
            cdna,
            cds_start,
            cds_end,
            pep_start,
            pep_end,
        }),
    )
}

/// Computes the display columns for `variant` against `transcript`.
pub fn display_fields(variant: &InputVariant, transcript: &Transcript) -> DisplayFields {
    let (mut out, coding) = span_positions(
        variant.is_structural,
        transcript,
        variant.start as i64,
        variant.end as i64,
    );
    let Some(coding) = coding else {
        return out;
    };
    if variant.is_structural {
        return out;
    }
    let strand = transcript.strand.as_i8();
    let vefc = transcript.vefc.as_ref();
    let cds_seq = vefc
        .and_then(|v| v.translateable_seq.as_deref())
        .unwrap_or("")
        .as_bytes();
    let pep_seq = vefc
        .and_then(|v| v.peptide.as_deref())
        .unwrap_or("")
        .as_bytes();
    let seq_edits: &[SeqEdit] = vefc.map_or(&[], |v| v.seq_edits.as_slice());
    let phase_offset = transcript.facts().start_phase_offset as i64;
    let ctx = CodingContext {
        cds: cds_seq,
        pep_seq,
        seq_edits,
        codon_table: crate::coding::codon_table_for(transcript),
        cdna_coding_start: transcript
            .cdna_coding_start
            .filter(|s| *s > 0)
            .map(|s| s as i64),
        phase_offset,
        cdna_start: first_start(&coding.cdna),
        cds_start: coding.cds_start,
        cds_end: coding.cds_end,
        pep_start: coding.pep_start,
        pep_end: coding.pep_end,
        reverse: variant.strand.as_i8() != strand,
        unknown_alt_translated: !variant.reference_allele_row
            && !is_perl_unambiguous_dna(variant.alt_allele())
            && crate::coding::unknown_bases_allele_is_translated(variant, transcript),
    };
    let reference = Allele {
        vf_seq: &variant.ref_allele,
        is_reference: true,
    };
    // The reference row of `--process_ref_homs` is Ensembl VEP's reference
    // allele object itself, whose codon and peptide are read as the reference's
    // (TranscriptVariationAllele.pm:716, 742-770, 868), so its two alleles print
    // the one edited peptide.
    let alt = Allele {
        vf_seq: variant.alt_allele(),
        is_reference: variant.reference_allele_row,
    };
    let windows = AlleleWindows::new(&ctx, &reference, &alt);
    out.amino_acids = windows.pep_allele_string(&ctx, &reference, &alt);
    out.codons = windows.display_codon_allele_string(&ctx, &reference, &alt);
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use vep_core::transcript::Exon;

    fn mapper_for(
        exons: &[(u64, u64)],
        strand: i8,
        coding: (u64, u64),
        phase: i8,
    ) -> TranscriptMapper {
        // Pairs in cDNA order: exons in transcript orientation.
        let mut ordered: Vec<(u64, u64)> = exons.to_vec();
        ordered.sort_unstable();
        if strand == -1 {
            ordered.reverse();
        }
        let mut pairs = Vec::new();
        let mut cdna = 1u64;
        for (gs, ge) in ordered {
            let len = ge - gs + 1;
            pairs.push(MapperPair {
                from_start: cdna,
                from_end: cdna + len - 1,
                to_start: gs,
                to_end: ge,
                ori: strand,
            });
            cdna += len;
        }
        TranscriptMapper {
            start_phase: phase,
            cdna_coding_start: coding.0,
            cdna_coding_end: coding.1,
            exon_coord_mapper: ExonCoordMapper::new(pairs),
        }
    }

    /// Forward-strand transcript 1000-1999 with exons 1000-1199, 1500-1699,
    /// 1900-1999; CDS from cDNA 51 to 350 (genomic 1050 .. 1649).
    fn forward_transcript() -> Transcript {
        let exons = [(1000, 1199), (1500, 1699), (1900, 1999)];
        let mut tx = crate::test_helpers::make_test_transcript();
        tx.start = 1000;
        tx.end = 1999;
        tx.strand = vep_core::coordinate::Strand::Forward;
        tx.exons = exons
            .iter()
            .enumerate()
            .map(|(i, (s, e))| Exon {
                start: *s,
                end: *e,
                rank: i as u32 + 1,
                phase: if i == 0 { -1 } else { 0 },
                end_phase: 0,
            })
            .collect();
        tx.introns = vec![
            vep_core::transcript::Intron {
                start: 1200,
                end: 1499,
                rank: 1,
            },
            vep_core::transcript::Intron {
                start: 1700,
                end: 1899,
                rank: 2,
            },
        ];
        tx.coding_region_start = Some(1050);
        tx.coding_region_end = Some(1649);
        tx.cdna_coding_start = Some(51);
        tx.cdna_coding_end = Some(350);
        let cds: String = "ATG".to_string() + &"GCT".repeat(98) + "TAA";
        assert_eq!(cds.len(), 300);
        let vefc = {
            let mut sequences = tx.vefc.take().unwrap_or_default();
            sequences.spliced_seq = None;
            sequences.translateable_seq = Some(cds);
            sequences.three_prime_utr = Some("GGGCCC".repeat(20));
            sequences.mapper = Some(mapper_for(&exons, 1, (51, 350), -1));
            sequences.sorted_exons = tx.exons.clone();
            sequences
        };
        tx.vefc = Some(vefc);
        tx
    }

    fn snv(pos: u64, r: &str, a: &str) -> InputVariant {
        InputVariant::new(
            "1".into(),
            pos,
            pos,
            r.as_bytes().to_vec(),
            a.as_bytes().to_vec(),
        )
    }

    fn deletion(start: u64, end: u64, r: &str) -> InputVariant {
        InputVariant::new("1".into(), start, end, r.as_bytes().to_vec(), b"-".to_vec())
    }

    fn insertion(after: u64, a: &str) -> InputVariant {
        InputVariant::new(
            "1".into(),
            after + 1,
            after,
            b"-".to_vec(),
            a.as_bytes().to_vec(),
        )
    }

    #[test]
    fn snv_in_the_first_codon_reports_single_positions() {
        let tx = forward_transcript();
        // Genomic 1052 is CDS base 3 (the G of ATG): cDNA 53, CDS 3, protein 1.
        let d = display_fields(&snv(1052, "G", "A"), &tx);
        assert_eq!(d.cdna_position.as_deref(), Some("53"));
        assert_eq!(d.cds_position.as_deref(), Some("3"));
        assert_eq!(d.protein_position.as_deref(), Some("1"));
        assert_eq!(d.amino_acids.as_deref(), Some("M/I"));
        assert_eq!(d.codons.as_deref(), Some("atG/atA"));
    }

    #[test]
    fn non_atg_start_codon_reads_the_cached_initial_methionine() {
        // A GTG start codon translates as V, but the cached peptide begins with M through
        // the `initial_met` SeqEdit, which applies to the reference peptide only: VEP
        // prints `M` for GTG -> ATG (`start_retained_variant`), never `V/M`.
        let mut tx = forward_transcript();
        let mut vefc = tx.vefc.take().unwrap();
        vefc.translateable_seq = Some("GTG".to_string() + &"GCT".repeat(98) + "TAA");
        vefc.peptide = Some("M".to_string() + &"A".repeat(98));
        tx.vefc = Some(vefc);
        let d = display_fields(&snv(1050, "G", "A"), &tx);
        assert_eq!(d.codons.as_deref(), Some("Gtg/Atg"));
        assert_eq!(d.amino_acids.as_deref(), Some("M"));
        // Without a cached peptide the edit cannot be seen, and the codon translates.
        let mut tx = forward_transcript();
        let mut vefc = tx.vefc.take().unwrap();
        vefc.translateable_seq = Some("GTG".to_string() + &"GCT".repeat(98) + "TAA");
        tx.vefc = Some(vefc);
        let d = display_fields(&snv(1050, "G", "A"), &tx);
        assert_eq!(d.amino_acids.as_deref(), Some("V/M"));
    }

    #[test]
    fn seq_edits_decide_the_reference_residue_over_a_start_codon() {
        // Two transcripts with the same CTG start and the same cached peptide `M...`
        // (the dump writes `M` over any start codon): the one carrying the
        // `initial_met` edit prints the edited reference, the one without it the
        // codon's own residue, so a synonymous `CTG>TTG` collapses to `L` there.
        let edited = |edits: Vec<SeqEdit>| {
            let mut tx = forward_transcript();
            let mut vefc = tx.vefc.take().unwrap();
            vefc.translateable_seq = Some("CTG".to_string() + &"GCT".repeat(98) + "TAA");
            vefc.peptide = Some("M".to_string() + &"A".repeat(98));
            vefc.seq_edits = edits;
            tx.vefc = Some(vefc);
            tx
        };
        let with_edit = edited(vec![SeqEdit {
            start: 1,
            end: 1,
            alt_seq: "M".to_string(),
        }]);
        let d = display_fields(&snv(1050, "C", "T"), &with_edit);
        assert_eq!(d.codons.as_deref(), Some("Ctg/Ttg"));
        assert_eq!(d.amino_acids.as_deref(), Some("M/L"));
        let without_edit = edited(Vec::new());
        let d = display_fields(&snv(1050, "C", "T"), &without_edit);
        assert_eq!(d.amino_acids.as_deref(), Some("L"));
    }

    #[test]
    fn synonymous_change_collapses_the_peptide_string() {
        let tx = forward_transcript();
        // CDS base 6 is the T of the first GCT (Ala); GCC is also Ala.
        let d = display_fields(&snv(1055, "T", "C"), &tx);
        assert_eq!(d.amino_acids.as_deref(), Some("A"));
        assert_eq!(d.codons.as_deref(), Some("gcT/gcC"));
    }

    /// An allele given on the strand opposite the transcript's enters the
    /// alternate coding sequence through Ensembl's `reverse_comp`
    /// (`_get_alternate_cds`, TranscriptVariationAllele.pm:2413-2417), so an
    /// IUPAC letter is complemented too: `A/R` written on the reverse strand at
    /// the T of the first GCT reads `T/Y`. The peptide stays undefined for an
    /// ambiguous allele (`peptide`, :701).
    #[test]
    fn opposite_strand_allele_is_read_through_the_iupac_complement() {
        let tx = forward_transcript();
        let mut given = snv(1055, "A", "R");
        given.strand = vep_core::coordinate::Strand::Reverse;
        let d = display_fields(&given, &tx);
        assert_eq!(d.codons.as_deref(), Some("gcT/gcY"));
        assert_eq!(d.amino_acids, None);
    }

    #[test]
    fn deletion_spans_print_ranges_and_whole_codon_deletion_gives_dash_peptide() {
        let tx = forward_transcript();
        // Delete CDS bases 4-6 (one whole codon): cDNA 54-56, protein 2.
        let d = display_fields(&deletion(1053, 1055, "GCT"), &tx);
        assert_eq!(d.cdna_position.as_deref(), Some("54-56"));
        assert_eq!(d.cds_position.as_deref(), Some("4-6"));
        assert_eq!(d.protein_position.as_deref(), Some("2"));
        assert_eq!(d.amino_acids.as_deref(), Some("A/-"));
        assert_eq!(d.codons.as_deref(), Some("GCT/-"));
    }

    #[test]
    fn frameshift_deletion_reads_a_partial_codon() {
        let tx = forward_transcript();
        // Delete CDS base 3 (the G of ATG).
        let d = display_fields(&deletion(1052, 1052, "G"), &tx);
        assert_eq!(d.amino_acids.as_deref(), Some("M/X"));
        assert_eq!(d.codons.as_deref(), Some("atG/at"));
    }

    /// A codon byte outside the IUPAC alphabet, here the `-` left after the
    /// allele's first is removed, expands to nothing and reads `X`
    /// (`Bio::Tools::CodonTable::_translate_ambiguous_codon`), as the
    /// consequence terms read it.
    #[test]
    fn a_codon_with_a_non_iupac_byte_translates_as_x() {
        let tx = forward_transcript();
        // Between codons 2 and 3 (CDS bases 6 and 7).
        let d = display_fields(&insertion(1055, "GC--"), &tx);
        assert_eq!(d.amino_acids.as_deref(), Some("-/XX"));
        assert_eq!(d.codons.as_deref(), Some("-/GC-G"));
    }

    #[test]
    fn insertion_positions_are_the_flanking_bases_and_ref_codon_is_dash() {
        let tx = forward_transcript();
        // Insert CAC between CDS bases 3 and 4 (between codons 1 and 2).
        let d = display_fields(&insertion(1052, "CAC"), &tx);
        assert_eq!(d.cdna_position.as_deref(), Some("53-54"));
        assert_eq!(d.cds_position.as_deref(), Some("3-4"));
        assert_eq!(d.protein_position.as_deref(), Some("1-2"));
        assert_eq!(d.amino_acids.as_deref(), Some("-/H"));
        assert_eq!(d.codons.as_deref(), Some("-/CAC"));
    }

    #[test]
    fn one_base_insertion_inside_a_codon_appends_x() {
        let tx = forward_transcript();
        // Insert T after CDS base 4 (inside codon 2, GCT -> GTCT).
        let d = display_fields(&insertion(1053, "T"), &tx);
        assert_eq!(d.protein_position.as_deref(), Some("2"));
        assert_eq!(d.amino_acids.as_deref(), Some("A/VX"));
        assert_eq!(d.codons.as_deref(), Some("gct/gTct"));
    }

    /// `forward_transcript` with its coding sequence ended after `kept` bases
    /// of its last codon, `TAA`; the bases cut off open the 3' UTR.
    fn transcript_ending_inside_a_codon(kept: usize) -> Transcript {
        let exons = [(1000, 1199), (1500, 1699), (1900, 1999)];
        let mut tx = forward_transcript();
        let mut vefc = tx.vefc.take().unwrap();
        let cds = vefc.translateable_seq.take().unwrap();
        let coding_bases = 297 + kept;
        let utr = vefc.three_prime_utr.take().unwrap();
        vefc.three_prime_utr = Some(format!("{}{utr}", &cds[coding_bases..]));
        vefc.translateable_seq = Some(cds[..coding_bases].to_string());
        let cdna_coding_end = 50 + coding_bases as u64;
        vefc.mapper = Some(mapper_for(&exons, 1, (51, cdna_coding_end), -1));
        tx.vefc = Some(vefc);
        tx.cdna_coding_end = Some(cdna_coding_end);
        // cDNA 201-400 is the second exon, genomic 1500-1699.
        tx.coding_region_end = Some(1299 + cdna_coding_end);
        tx
    }

    #[test]
    fn a_deletion_that_leaves_under_three_coding_bases_reads_those_bases() {
        // A coding sequence of two codons, `ATG` and `TAA`, at cDNA 51-56 (genomic
        // 1050-1055); the 3' UTR opens with `G`.
        let exons = [(1000, 1199), (1500, 1699), (1900, 1999)];
        let mut tx = forward_transcript();
        let mut vefc = tx.vefc.take().unwrap();
        vefc.translateable_seq = Some("ATGTAA".to_string());
        vefc.mapper = Some(mapper_for(&exons, 1, (51, 56), -1));
        tx.vefc = Some(vefc);
        tx.cdna_coding_end = Some(56);
        tx.coding_region_end = Some(1055);
        // One coding base is left, the last: it is the alternate codon.
        let d = display_fields(&deletion(1050, 1054, "ATGTA"), &tx);
        assert_eq!(d.cds_position.as_deref(), Some("1-5"));
        assert_eq!(d.protein_position.as_deref(), Some("1-2"));
        assert_eq!(d.amino_acids.as_deref(), Some("M*/X"));
        assert_eq!(d.codons.as_deref(), Some("ATGTAa/a"));
        // Two are left, the first and the last.
        let d = display_fields(&deletion(1051, 1054, "TGTA"), &tx);
        assert_eq!(d.cds_position.as_deref(), Some("2-5"));
        assert_eq!(d.amino_acids.as_deref(), Some("M*/X"));
        assert_eq!(d.codons.as_deref(), Some("aTGTAa/aa"));
    }

    #[test]
    fn a_substitution_in_a_partial_last_codon_keeps_the_alternate_codon_partial() {
        // The coding sequence ends on the second base of codon 100 and the 3' UTR
        // opens with `A`. Each allele's codon holds the two coding bases, so neither
        // names a residue.
        let tx = transcript_ending_inside_a_codon(2);
        let d = display_fields(&snv(1647, "T", "A"), &tx);
        assert_eq!(d.cdna_position.as_deref(), Some("348"));
        assert_eq!(d.cds_position.as_deref(), Some("298"));
        assert_eq!(d.protein_position.as_deref(), Some("100"));
        assert_eq!(d.amino_acids.as_deref(), Some("X"));
        assert_eq!(d.codons.as_deref(), Some("Ta/Aa"));
        // With the UTR's first base the alternate bases would spell a stop codon.
        let d = display_fields(&snv(1648, "A", "G"), &tx);
        assert_eq!(d.cds_position.as_deref(), Some("299"));
        assert_eq!(d.amino_acids.as_deref(), Some("X"));
        assert_eq!(d.codons.as_deref(), Some("tA/tG"));
    }

    #[test]
    fn a_substitution_in_a_one_base_last_codon_reads_no_utr_base() {
        let tx = transcript_ending_inside_a_codon(1);
        let d = display_fields(&snv(1647, "T", "C"), &tx);
        assert_eq!(d.cds_position.as_deref(), Some("298"));
        assert_eq!(d.protein_position.as_deref(), Some("100"));
        assert_eq!(d.amino_acids.as_deref(), Some("X"));
        assert_eq!(d.codons.as_deref(), Some("T/C"));
    }

    #[test]
    fn an_indel_in_a_partial_last_codon_reads_the_alternate_coding_bases_alone() {
        let tx = transcript_ending_inside_a_codon(2);
        // The deletion of the last coding base leaves one base of codon 100.
        let d = display_fields(&deletion(1648, 1648, "A"), &tx);
        assert_eq!(d.cds_position.as_deref(), Some("299"));
        assert_eq!(d.amino_acids.as_deref(), Some("X"));
        assert_eq!(d.codons.as_deref(), Some("tA/t"));
        // An inserted base between the two coding bases completes the codon.
        let d = display_fields(&insertion(1647, "C"), &tx);
        assert_eq!(d.cds_position.as_deref(), Some("298-299"));
        assert_eq!(d.protein_position.as_deref(), Some("100"));
        assert_eq!(d.amino_acids.as_deref(), Some("X/S"));
        assert_eq!(d.codons.as_deref(), Some("ta/tCa"));
    }

    #[test]
    fn deletion_crossing_an_exon_boundary_prints_question_marks() {
        let tx = forward_transcript();
        // 1195..1205 covers the last 5 bases of exon 1 and 6 intronic bases.
        let d = display_fields(&deletion(1195, 1205, "AAAAAAAAAAA"), &tx);
        assert_eq!(d.cdna_position.as_deref(), Some("196-?"));
        assert_eq!(d.cds_position.as_deref(), Some("146-?"));
        assert_eq!(d.protein_position.as_deref(), Some("49-?"));
        assert_eq!(d.amino_acids, None);
        assert_eq!(d.codons, None);
    }

    #[test]
    fn deletion_starting_in_an_intron_prints_a_leading_question_mark() {
        let tx = forward_transcript();
        let d = display_fields(&deletion(1495, 1505, "AAAAAAAAAAA"), &tx);
        assert_eq!(d.cdna_position.as_deref(), Some("?-206"));
        assert_eq!(d.cds_position.as_deref(), Some("?-156"));
        assert_eq!(d.protein_position.as_deref(), Some("?-52"));
    }

    #[test]
    fn utr_variant_has_cdna_but_no_cds_columns() {
        let tx = forward_transcript();
        let d = display_fields(&snv(1010, "A", "G"), &tx);
        assert_eq!(d.cdna_position.as_deref(), Some("11"));
        assert_eq!(d.cds_position, None);
        assert_eq!(d.amino_acids, None);
    }

    /// The totals `--total_length` appends (`OutputFactory.pm`
    /// `TranscriptVariationAllele_to_output_hash`): the transcript's length (the
    /// exon sum of a transcript without an edit, `Transcript::length`) beside
    /// the cDNA position of a variant overlapping an exon, the length of the cached `translateable_seq` beside
    /// the CDS position and the length of the cached `peptide` beside the protein
    /// position of a coding variant, the sequence totals only when the cache
    /// carries the sequence; the positions themselves stay numeric. On the
    /// fixture the exons sum to 500, the CDS is 300 bases and the peptide 99
    /// residues.
    #[test]
    fn total_length_appends_cdna_cds_and_peptide_lengths() {
        let mut tx = forward_transcript();
        let mut vefc = tx.vefc.take().unwrap();
        vefc.peptide = Some("M".to_string() + &"A".repeat(98));
        tx.vefc = Some(vefc);
        let d = display_fields(&snv(1052, "G", "A"), &tx);
        assert_eq!(d.cdna_position.as_deref(), Some("53"));
        assert_eq!(d.cds_position.as_deref(), Some("3"));
        assert_eq!(d.protein_position.as_deref(), Some("1"));
        assert_eq!(
            (d.cdna_total, d.cds_total, d.protein_total),
            (Some(500), Some(300), Some(99))
        );
        assert_eq!(d.amino_acids.as_deref(), Some("M/I"));
        let d = display_fields(&deletion(1053, 1055, "GCT"), &tx);
        assert_eq!(d.cdna_position.as_deref(), Some("54-56"));
        assert_eq!(
            (d.cdna_total, d.cds_total, d.protein_total),
            (Some(500), Some(300), Some(99))
        );
        let d = display_fields(&snv(1010, "A", "G"), &tx);
        assert_eq!(d.cdna_position.as_deref(), Some("11"));
        assert_eq!(d.cdna_total, Some(500));
        assert_eq!((d.cds_position, d.cds_total), (None, None));
        assert_eq!((d.protein_position, d.protein_total), (None, None));
        assert_eq!(
            display_fields(&snv(1300, "A", "G"), &tx),
            DisplayFields::default()
        );
        // Without a cached peptide the protein position gets no total.
        let d = display_fields(&snv(1052, "G", "A"), &forward_transcript());
        assert_eq!((d.cds_total, d.protein_total), (Some(300), None));
    }

    /// The cDNA total counts the transcript's `_rna_edit` attributes with its
    /// exons: an insertion adds its bases, a deletion removes its span, a
    /// replacement adds its bases less the span it replaces, and a replacement
    /// of equal length changes nothing. On the fixture, whose exons sum to 500,
    /// three bases inserted, three deleted and one base replaced by three
    /// leave a cDNA of 502; an attribute of another code is not an edit, one
    /// whose code `_rna_edit` only begins included. An edit whose span ends at
    /// the largest integer, alone or beside a second one, is read without a
    /// failure: a total below zero is no length, and the exons' length stands.
    #[test]
    fn the_cdna_total_counts_the_rna_edits() {
        let attribute = |code: &str, value: &str| vep_core::transcript::Attribute {
            code: code.into(),
            value: value.to_string(),
        };
        let total = |attributes: Vec<vep_core::transcript::Attribute>| {
            let mut tx = forward_transcript();
            tx.attributes = attributes;
            tx.derived = Default::default();
            display_fields(&snv(1010, "A", "G"), &tx).cdna_total
        };
        assert_eq!(total(vec![]), Some(500));
        assert_eq!(total(vec![attribute("_rna_edit", "10 9 AAA")]), Some(503));
        assert_eq!(total(vec![attribute("_rna_edit", "50 52 ")]), Some(497));
        assert_eq!(total(vec![attribute("_rna_edit", "50 52")]), Some(497));
        assert_eq!(
            total(vec![attribute("_rna_edit", "500 500 TAA")]),
            Some(502)
        );
        assert_eq!(total(vec![attribute("_rna_edit", "70 70 T")]), Some(500));
        assert_eq!(
            total(vec![
                attribute("_rna_edit", "10 9 AAA"),
                attribute("rseq_mrna_match", "1"),
                attribute("_rna_edit", "50 52 "),
                attribute("_rna_edit", "500 500 TAA"),
            ]),
            Some(502)
        );
        assert_eq!(
            total(vec![attribute("rseq_mrna_match", "10 9 AAA")]),
            Some(500)
        );
        assert_eq!(
            total(vec![attribute("_rna_edit_note", "10 9 AAA")]),
            Some(500)
        );
        let range_end = format!("0 {}", i64::MAX);
        assert_eq!(total(vec![attribute("_rna_edit", &range_end)]), Some(500));
        assert_eq!(
            total(vec![
                attribute("_rna_edit", &format!("1 {}", i64::MAX)),
                attribute("_rna_edit", &format!("1 {}", i64::MAX)),
            ]),
            Some(500)
        );
    }

    /// An insertion between the 5' UTR and the first coding base maps to one
    /// CDS Gap, which the `coding` predicate admits as "partly in coding region"
    /// (BaseVariationFeatureOverlapAllele.pm:555-556), so the CDS and protein
    /// columns carry their totals behind the `-` of their unmapped positions
    /// (OutputFactory.pm:1746-1752) and no codon or peptide: Ensembl VEP 116.3
    /// prints `26-27/1648 -/765 -/254` for `21 31655250 T TG` against
    /// ENST00000340345 on GRCh37, a `5_prime_UTR_variant`. On the fixture the
    /// insertion after 1049 maps to cDNA 50-51 and CDS Gap alone. The span holds
    /// no CDS coordinate, so a `--minimal` split over it is not within the CDS
    /// (`within_cds`, VariationEffect.pm:645-651).
    #[test]
    fn utr_to_cds_boundary_insertion_prints_totals_behind_the_dash() {
        let mut tx = forward_transcript();
        let mut vefc = tx.vefc.take().unwrap();
        vefc.peptide = Some("M".to_string() + &"A".repeat(98));
        tx.vefc = Some(vefc);
        let boundary = insertion(1049, "G");
        let d = display_fields(&boundary, &tx);
        assert_eq!(d.cdna_position.as_deref(), Some("50-51"));
        assert_eq!(d.cdna_total, Some(500));
        assert_eq!((d.cds_position, d.cds_total), (None, Some(300)));
        assert_eq!((d.protein_position, d.protein_total), (None, Some(99)));
        assert_eq!((d.amino_acids, d.codons), (None, None));
        assert_eq!(d.translation_span, None);
        let mut split = boundary.clone();
        split.original_start = Some(1050);
        split.original_end = Some(1049);
        let mut fields = display_fields(&split, &tx);
        fields.record_span_positions(&split, &tx);
        assert!(!fields.record_span_in_cds);
        // An insertion wholly inside the UTR admits the cDNA column alone.
        let d = display_fields(&insertion(1040, "G"), &tx);
        assert_eq!(d.cdna_position.as_deref(), Some("41-42"));
        assert_eq!((d.cds_position, d.cds_total), (None, None));
        assert_eq!((d.protein_position, d.protein_total), (None, None));
    }

    #[test]
    fn intronic_and_upstream_variants_have_no_positions() {
        let tx = forward_transcript();
        assert_eq!(
            display_fields(&snv(1300, "A", "G"), &tx),
            DisplayFields::default()
        );
        assert_eq!(
            display_fields(&snv(900, "A", "G"), &tx),
            DisplayFields::default()
        );
    }

    /// A `--minimal` split allele's columns print the record's span where its own
    /// span admits the column, the own positions kept aside: Ensembl VEP 116.3
    /// prints `?-418`, `?-66` and `?-22` for the exonic allele of a record over an
    /// intron-exon boundary and `-` three times for its intronic allele, whose
    /// cached `exon` predicate is false. On the fixture a record 1198-1200 (the
    /// last two coding bases of exon 1 and the first intronic base) maps to cDNA
    /// `199-?`, CDS `149-?` and protein `50-?`; an allele in the 5' UTR of a
    /// record reaching the CDS prints the record's cDNA span alone.
    #[test]
    fn a_split_allele_prints_the_record_span_in_the_columns_its_own_span_admits() {
        let tx = forward_transcript();
        let split = |pos: u64, original: (u64, u64)| {
            let mut variant = snv(pos, "G", "A");
            variant.original_start = Some(original.0);
            variant.original_end = Some(original.1);
            let mut fields = display_fields(&variant, &tx);
            fields.record_span_positions(&variant, &tx);
            fields
        };
        let exonic = split(1198, (1198, 1200));
        assert_eq!(
            (
                exonic.cdna_position.as_deref(),
                exonic.cds_position.as_deref(),
                exonic.protein_position.as_deref()
            ),
            (Some("199-?"), Some("149-?"), Some("50-?"))
        );
        assert_eq!(
            exonic.own_span_positions.as_deref(),
            Some(&OwnSpanPositions {
                cdna: Some("199".into()),
                cds: Some("149".into()),
                protein: Some("50".into()),
            })
        );
        let intronic = split(1200, (1198, 1200));
        assert_eq!(
            (
                intronic.cdna_position,
                intronic.cds_position,
                intronic.protein_position
            ),
            (None, None, None)
        );
        assert_eq!(
            intronic.own_span_positions.as_deref(),
            Some(&OwnSpanPositions {
                cdna: None,
                cds: None,
                protein: None,
            })
        );
        let utr = split(1049, (1049, 1051));
        assert_eq!(utr.cdna_position.as_deref(), Some("50-52"));
        assert_eq!((utr.cds_position, utr.protein_position), (None, None));
        let mut unsplit = display_fields(&snv(1198, "G", "A"), &tx);
        unsplit.record_span_positions(&snv(1198, "G", "A"), &tx);
        assert_eq!(unsplit.cdna_position.as_deref(), Some("199"));
        assert_eq!(unsplit.own_span_positions, None);
    }

    #[test]
    fn reverse_strand_mapping_reads_from_the_transcript_5_prime_end() {
        let exons = [(1000, 1199), (1500, 1699), (1900, 1999)];
        let mapper = mapper_for(&exons, -1, (51, 350), -1);
        // Genomic 1999 is cDNA 1 on the reverse strand; 1990-1999 is cDNA 1-10.
        let segs = genomic2cdna(&mapper, 1990, 1999, -1);
        assert_eq!(
            segs.as_slice(),
            &[Segment::Coord {
                start: 1,
                end: 10,
                strand: 1
            }]
        );
        // A span from the intron into exon 3 lists the exonic part first.
        let segs = genomic2cdna(&mapper, 1895, 1905, -1);
        assert!(!segs[0].is_gap() && segs[1].is_gap());
        assert_eq!(format_coords(first_start(&segs), last_end(&segs)), "95-?");
    }

    /// The index-bounded walk over the exon pairs must visit exactly the pairs
    /// the sorted linear filter visits, on both strands, for every span shape:
    /// inside an exon, across a boundary, across a whole intron, wholly
    /// intronic, outside the transcript, and the insertion flank pairs.
    #[test]
    fn indexed_pair_walk_matches_the_linear_filter_on_both_strands() {
        let exons = [(1000, 1199), (1500, 1699), (1900, 1999), (2300, 2310)];
        for strand in [1i8, -1] {
            let indexed = mapper_for(&exons, strand, (51, 350), -1);
            let mut linear = indexed.clone();
            // The index, rebuilt over no pairs, is empty; the pair count stays as cloned.
            let pairs = std::mem::take(&mut linear.exon_coord_mapper.pairs);
            linear.exon_coord_mapper.rebuild_genomic_index();
            linear.exon_coord_mapper.pairs = pairs;
            assert!(
                linear.exon_coord_mapper.by_genomic_start().len()
                    != linear.exon_coord_mapper.pairs.len()
            );
            let points = [
                900, 999, 1000, 1001, 1100, 1199, 1200, 1350, 1499, 1500, 1699, 1700, 1899, 1900,
                1999, 2000, 2299, 2300, 2305, 2310, 2311, 2500,
            ];
            for &a in &points {
                for &b in &points {
                    for (start, end) in [(a, b), (b + 1, b)] {
                        if start > end + 1 {
                            continue;
                        }
                        assert_eq!(
                            genomic2cdna(&indexed, start, end, strand),
                            genomic2cdna(&linear, start, end, strand),
                            "strand {strand} span {start}-{end}"
                        );
                        assert_eq!(
                            genomic2pep(&indexed, start, end, strand),
                            genomic2pep(&linear, start, end, strand),
                            "strand {strand} span {start}-{end}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn exon_and_intron_numbers_follow_vep() {
        let tx = forward_transcript();
        // Exonic SNV: exon 1 of 3, no intron.
        assert_eq!(
            exon_intron_numbers(&snv(1052, "G", "A"), &snv(1052, "G", "A"), &tx),
            (Some("1/3".to_string()), None)
        );
        // Intronic SNV deep in intron 1.
        assert_eq!(
            exon_intron_numbers(&snv(1300, "A", "G"), &snv(1300, "A", "G"), &tx),
            (None, Some("1/2".to_string()))
        );
        // A deletion from exon 1 across intron 1 into exon 2 numbers both.
        let big = deletion(1190, 1510, "A");
        assert_eq!(
            exon_intron_numbers(&big, &big, &tx),
            (Some("1-2/3".to_string()), Some("1/2".to_string()))
        );
        // Two bases into the intron: the intron predicate fires (3-base reach)
        // and the intron is strictly overlapped; the exon is not.
        assert_eq!(
            exon_intron_numbers(&snv(1201, "A", "G"), &snv(1201, "A", "G"), &tx),
            (None, Some("1/2".to_string()))
        );
        // An insertion exactly at the exon/intron boundary touches neither.
        assert_eq!(
            exon_intron_numbers(&insertion(1199, "T"), &insertion(1199, "T"), &tx),
            (None, None)
        );
    }

    /// On a reverse-strand transcript the first exon is the one of the highest
    /// coordinates, and a span over ten exons or more prints every digit of its
    /// ordinals.
    #[test]
    fn exon_and_intron_numbers_count_from_the_five_prime_end() {
        let mut tx = forward_transcript();
        tx.strand = vep_core::coordinate::Strand::Reverse;
        tx.end = 12_099;
        tx.introns.clear();
        tx.exons = (1..=12)
            .map(|i| Exon {
                start: i * 1000,
                end: i * 1000 + 99,
                rank: 13 - i as u32,
                phase: -1,
                end_phase: -1,
            })
            .collect();
        let last_intron = snv(1500, "A", "G");
        assert_eq!(
            exon_intron_numbers(&last_intron, &last_intron, &tx),
            (None, Some("11/11".to_string()))
        );
        let over_ten_exons = deletion(1050, 10_050, "A");
        assert_eq!(
            exon_intron_numbers(&over_ten_exons, &over_ten_exons, &tx),
            (Some("3-12/12".to_string()), Some("3-11/11".to_string()))
        );
    }

    /// Abutting exons are parted by an empty intron, which a deletion over the
    /// junction overlaps and an insertion at it does not; a one-base intron is
    /// numbered for the variant on its base alone.
    #[test]
    fn exon_and_intron_numbers_count_empty_and_one_base_introns() {
        let mut tx = forward_transcript();
        tx.introns.clear();
        tx.exons = [(1000, 1199), (1200, 1399), (1401, 1999)]
            .into_iter()
            .zip(1..)
            .map(|((start, end), rank)| Exon {
                start,
                end,
                rank,
                phase: -1,
                end_phase: -1,
            })
            .collect();
        let numbers = |variant: InputVariant| exon_intron_numbers(&variant, &variant, &tx);
        assert_eq!(
            numbers(deletion(1199, 1200, "AA")),
            (Some("1-2/3".to_string()), Some("1/2".to_string()))
        );
        assert_eq!(numbers(insertion(1199, "T")), (None, None));
        assert_eq!(
            numbers(snv(1400, "A", "G")),
            (None, Some("2/2".to_string()))
        );
        assert_eq!(numbers(insertion(1400, "T")), (None, None));
    }

    /// Under `--shift_3prime 1` the fetch runs at the shifted span and the
    /// numbering at the placed span: a deletion placed at the last base of exon
    /// 1 and shifted two bases into intron 1 fetches the intron alone, which the
    /// placed span never overlaps, so both columns stay empty; shifted within
    /// the exon it keeps its number; shifted past the transcript it has none.
    #[test]
    fn exon_and_intron_numbers_fetch_at_the_shifted_span_and_number_at_the_placed_one() {
        let tx = forward_transcript();
        let placed = deletion(1199, 1199, "A");
        assert_eq!(
            exon_intron_numbers(&deletion(1201, 1201, "A"), &placed, &tx),
            (None, None)
        );
        assert_eq!(
            exon_intron_numbers(&deletion(1198, 1198, "A"), &deletion(1196, 1196, "A"), &tx),
            (Some("1/3".to_string()), None)
        );
        assert_eq!(
            exon_intron_numbers(&deletion(2001, 2001, "A"), &deletion(1999, 1999, "A"), &tx),
            (None, None)
        );
        // Shifted from intron 1 into exon 1, the intron is fetched within three
        // bases of its start and no further.
        assert_eq!(
            exon_intron_numbers(&deletion(1197, 1197, "A"), &deletion(1201, 1201, "A"), &tx),
            (None, Some("1/2".to_string()))
        );
        assert_eq!(
            exon_intron_numbers(&deletion(1196, 1196, "A"), &deletion(1201, 1201, "A"), &tx),
            (None, None)
        );
    }

    #[test]
    fn format_coords_follows_vep() {
        assert_eq!(format_coords(Some(3), Some(5)), "3-5");
        assert_eq!(format_coords(Some(5), Some(3)), "3-5");
        assert_eq!(format_coords(Some(4), Some(4)), "4");
        assert_eq!(format_coords(Some(4), None), "4-?");
        assert_eq!(format_coords(None, Some(4)), "?-4");
        assert_eq!(format_coords(None, None), "-");
        assert_eq!(format_coords(Some(0), Some(-12)), "-12-0");
        assert_eq!(
            format_coords(Some(i64::MIN), Some(i64::MAX)),
            "-9223372036854775808-9223372036854775807"
        );
    }

    #[test]
    fn ambiguous_codons_translate_like_bioperl() {
        assert_eq!(perl_translate_codon(b"GCN", 1), b'A');
        assert_eq!(perl_translate_codon(b"RAY", 1), b'B');
        assert_eq!(perl_translate_codon(b"SAR", 1), b'Z');
        assert_eq!(perl_translate_codon(b"NNN", 1), b'X');
    }

    #[test]
    fn structural_variant_rows_carry_positions_but_no_codons() {
        let tx = forward_transcript();
        let mut sv = InputVariant::new("1".into(), 1040, 1060, b"N".to_vec(), b"<DEL>".to_vec());
        sv.is_structural = true;
        let d = display_fields(&sv, &tx);
        assert_eq!(d.cdna_position.as_deref(), Some("41-61"));
        assert_eq!(d.cds_position.as_deref(), Some("?-11"));
        assert_eq!(d.amino_acids, None);
        assert_eq!(d.codons, None);
        // Covering the whole transcript prints nothing.
        let mut whole = InputVariant::new("1".into(), 900, 2100, b"N".to_vec(), b"<DEL>".to_vec());
        whole.is_structural = true;
        assert_eq!(display_fields(&whole, &tx), DisplayFields::default());
    }
}
