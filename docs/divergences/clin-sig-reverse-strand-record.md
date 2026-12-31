# The `CLIN_SIG` of a record given on the reverse strand

A record can state its alleles on the reverse strand, and the two engines then read ClinVar's terms for different alleles.

**The defect in one sentence.** Under `--check_existing` with `--clin_sig_allele` at its default 1, Ensembl VEP 116.3 complements a known variant's ClinVar entries only where the cache stores ClinVar's reference allele and the record's differs from it. It does not read the record's strand. A record given on the reverse strand therefore prints another allele's terms, or none, in two cases: the cache stores no reference for the variant, or the reference is its own reverse complement, such as the `-` of an insertion or `AT`.

**Why this is a defect.** The record states its strand, and Ensembl VEP reads it when it matches the record with the known variant. It lists the variant because the inserted `T` of the reverse strand is the variant's `A`. When it prints `CLIN_SIG` on the same row it looks up `T`. The same change written on the forward strand prints the right terms.

**What vep-rs does instead.** ClinVar's entries stand on the forward strand. vep-rs reads them reverse-complemented for every record given on the reverse strand. A record on the forward strand is read as Ensembl VEP reads it.

**Where it is in Ensembl VEP's source** (`Bio/EnsEMBL/VEP/` of `ensembl-vep` at release/116.3; `Bio/EnsEMBL/Variation/` of `ensembl-variation` at release/116):

- `OutputFactory.pm`, `add_colocated_variant_info`, lines 1100-1103: the entries count as standing on the other strand when `clin_sig_ref_allele` is set and differs from the record's reference allele. The record's strand is not read.
- The same function, lines 1105-1120: each entry allele is reverse-complemented in that case alone, and the row's allele is looked up among them.
- `AnnotationType/Variation.pm`, lines 168-179, and `Utils/Sequence.pm`, `get_matched_variant_alleles`, lines 1175-1196: the match of the record with the known variant, which does read both strands.

**What correcting it would change.** Testing the record's strand at line 1101 would give both spellings of a change the same `CLIN_SIG`. VCF, SPDI and genomic HGVS records stand on the forward strand, so no run on them would change.

**The class it produces.** `clin_sig_reverse_strand_record`: the `CLIN_SIG` value of a row whose record was given on the reverse strand, where the two engines' values differ or Ensembl VEP writes none. No comparison names a class for it: no committed corpus or comparison case runs a reverse-strand record under `--check_existing`, so no comparator meets such a row. One that did would report it as a difference.

**How often the shape occurs.** Tier 3 of [the index's order](../intended-divergences.md#differences-outside-the-classes): the shape is a record given on the reverse strand, and the measured datasets are VCF files, which hold none. An Ensembl-format line and a region state the strand. An HGVS `c.`, `n.` or `p.` notation on a reverse-strand transcript also becomes a reverse-strand record in both engines. Of the 217 Ensembl-format lines of the committed corpora, 107 are on the reverse strand, in two corpora; one corpus of regions and one of HGVS notations hold such records too. 52 committed flag sets switch `--check_existing` on and leave `--clin_sig_allele` at 1.

Which rows then differ depends on the cache. The table counts the known variants with ClinVar entries in the chromosome 21 variation file of Ensembl's GRCh38 cache of release 116:

| Known variants with `clin_sig_allele` | Number |
| --- | --- |
| All | 34,044 |
| No `clin_sig_ref_allele` stored | 247 |
| Of them, substitutions of one base | 0 |

Each alternate allele of those variants was written as an Ensembl-format record on each strand and run through both engines, vep-rs on a cache of those variants alone. Both annotate 45,410 such pairs. On 175 of them Ensembl VEP lists the known variant on the reverse-strand row and prints no `CLIN_SIG`, where its forward-strand row prints one. The variant stores no reference on any of the 175. 99 are insertions, 18 have another reference that is its own reverse complement, and 58 have neither. vep-rs prints the forward-strand row's terms on all of them.

## 1. Three changes, each on both strands

**In short.** A known variant at `21:501-500` carries ClinVar entries for two insertions, `A` as `pathogenic` and `T` as `benign`. The record `21 501 500 -/T -` inserts `T` on the reverse strand, which is `A` on the forward. Ensembl VEP 116.3 prints `CLIN_SIG=benign` and vep-rs `CLIN_SIG=pathogenic`. For `21 501 500 -/A +`, the same change on the forward strand, both print `pathogenic`.

### 1.1 The records

The identifiers and positions are invented. The third variant has the cells of a real one, `rs2146237965` (section 2). The cache holds three known variants:

| Cell | Insertion | Own complement | No reference |
| --- | --- | --- | --- |
| `variation_name` | `rs9930000001` | `rs9930000002` | `rs9930000003` |
| `start` and `end` | `501`, `500` | `600`, `601` | `800`, `801` |
| `allele_string` | `-/A/T` | `AT/CC` | `TC/CA` |
| `clin_sig_allele` | `A:pathogenic;T:benign` | `CC:pathogenic` | `CA:pathogenic` |
| `clin_sig_ref_allele` | `-` | `AT` | unset |

The input is in the Ensembl format, whose fifth column is the strand. Each change stands twice, once on each strand:

```
21	501	500	-/A	+	insertion_forward
21	501	500	-/T	-	insertion_reverse
21	600	601	AT/CC	+	two_bases_forward
21	600	601	AT/GG	-	two_bases_reverse
21	800	801	TC/CA	+	no_reference_forward
21	800	801	GA/TG	-	no_reference_reverse
```

### 1.2 What each engine writes

Both engines ran with `--check_existing`. Each record has one row, an intergenic one, since the cache holds no transcript. Both engines list the same known variant on both rows of a pair.

| Record | `CLIN_SIG`, Ensembl VEP 116.3 | `CLIN_SIG`, vep-rs |
| --- | --- | --- |
| `insertion_forward` | `pathogenic` | `pathogenic` |
| `insertion_reverse` | `benign` | `pathogenic` |
| `two_bases_forward` | `pathogenic` | `pathogenic` |
| `two_bases_reverse` | none | `pathogenic` |
| `no_reference_forward` | `pathogenic` | `pathogenic` |
| `no_reference_reverse` | none | `pathogenic` |

The values are the same in the default, tab and VCF formats, and the rows agree in every other column. In the VCF format both engines write the forward-strand alleles, so Ensembl VEP's two insertion lines carry one ALT and one `Allele`, `A`, and two different significances. The region records `21:501-500:-1/T` and `21:600-601:-1/GG` give the values of `insertion_reverse` and `two_bases_reverse`.

A JSON record has no such cell. Its `colocated_variants` carry `clin_sig` and `clin_sig_allele` as the cache holds them, the same in both engines. Under `--clin_sig_allele 0` the two engines agree as well, since every term is printed whatever the allele.

### 1.3 Why vep-rs's row is the correct one

Inserting `T` between two bases of the reverse strand inserts its complement, `A`, on the forward strand. ClinVar's entry for that insertion is `A:pathogenic`. `T:benign` is the entry of a different insertion, which the record does not make. In the same way `AT` to `GG` on the reverse strand is `AT` to `CC` on the forward, read backwards and complemented, and `GA` to `TG` is `TC` to `CA`. ClinVar's entries for both are `pathogenic`.

A reverse-strand substitution of one base shows that Ensembl VEP means to complement. For a known `C/T` with the entry `T:pathogenic` and the stored reference `C`, the record `G/A -` prints `pathogenic` from both engines, because `G` differs from `C`. None of the four bases is its own complement, so the test works wherever such a variant's reference is stored.

### 1.4 Under `--no_check_alleles`

`--no_check_alleles` lists a known variant by its position alone, so the record's reference can be ClinVar's while its strand is the other one. The record `21 700 700 C/T -` states `G` to `A` on the forward strand, over a known variant `C/T` with the entry `T:pathogenic`. Ensembl VEP reads equal references as equal strands and prints `pathogenic`, the term of a change the record does not make. vep-rs prints no `CLIN_SIG`. Without the flag neither engine lists the variant.

### 1.5 Try it yourself

One test builds the three known variants, and a one-base substitution, in a cache of its own and holds vep-rs to the rows above:

```
cargo test -p vep-cli --test colocated_list_fields reverse_strand
```

The reproduction `scripts/divergences/reproductions/clin_sig_reverse_strand_record.toml` builds a cache of the three variants for each engine and runs the six records on both. It needs Docker, `bgzip` and `tabix`, and no Ensembl cache:

```
cargo run --release --locked \
  --manifest-path tools/vep-divergence-reevaluate/Cargo.toml -- \
  --entry clin_sig_reverse_strand_record --vep target/release/vep \
  --image ensemblorg/ensembl-vep:release_116.3
```

## 2. A pathogenic substitution in APP

**In short.** `rs2146237965` replaces `TC` with `CA` at `21:25891787-25891788`, in APP. ClinVar's entry is `CA:pathogenic`, and Ensembl's GRCh38 cache of release 116 stores no reference allele for it. APP lies on the reverse strand, so a reader who takes the change from the transcript writes it as `GA` to `TG`.

```
21	25891787	25891788	TC/CA	+	fwd
21	25891787	25891788	GA/TG	-	rev
```

Ensembl VEP 116.3 writes 41 rows for each record on that cache under `--check_existing`, with the same transcripts, consequences and codons (`gtGAtc/gtTGtc` on `ENST00000346798`). Every row lists `rs2146237965`. Every row of `fwd` carries `CLIN_SIG=pathogenic` and no row of `rev` carries a `CLIN_SIG`. vep-rs, run on that variant's cache line without the transcripts, prints `CLIN_SIG=pathogenic` for both.
