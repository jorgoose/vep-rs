# LoFTEE's ancestral-allele filter on a record given on the reverse strand

LoFTEE's `ANC_ALLELE` filter on a substitution given on the reverse strand: Ensembl VEP tests the written base, vep-rs its complement.

**The defect in one sentence.** Under `human_ancestor_fa`, the LoF plugin Ensembl VEP runs for LoFTEE compares the allele as the input wrote it with the ancestral base, which its FASTA holds on the forward strand. A one-base substitution given on the reverse strand is therefore filtered `ANC_ALLELE`, or spared, by the wrong base.

**Why this is a defect.** The filter marks a loss-of-function allele that is the ancestral state. An allele written on the reverse strand names the same change as its complement on the forward strand, and the ancestral sequence is on the forward strand. In the GRCh38 LoFTEE golden corpus the ancestral FASTA and the reference both hold a base at 87,946 positions; the two are equal at 87,327 and complementary at 80. The two spellings of one substitution can thus get two different calls, and the plugin gives the filter to an allele that is not ancestral.

**What vep-rs does instead.** vep-rs compares the record's forward-strand allele with the ancestral base. A reverse-strand record gets the filter and the call of its forward-strand twin.

**Where it is in Ensembl VEP's source** (`LoF.pm` of the LOFTEE repository; `ensembl-variation` at release/116 and `ensembl-vep` at release/116.3):

| The same statement of `LoF.pm` | On the `grch38` branch | On the `master` branch, which Ensembl VEP runs on GRCh37 |
| --- | --- | --- |
| `run` pushes `ANC_ALLELE` | line 313 | line 327 |
| `check_for_ancestral_allele` reads the allele | line 535 | line 549 |
| It reads the ancestral base with `samtools faidx` | line 539 | line 553 |
| It compares the two as strings | line 544 | line 558 |

- The allele is read through `variation_feature_seq`, which returns it as the record writes it (`VariationFeatureOverlapAllele.pm` lines 276-281). `feature_seq` alone reverse-complements (lines 246-264). The `samtools faidx` call asks for no strand, so the base is the forward one.
- `Parser/VEP_input.pm` line 131 and `Parser/Region.pm` line 183 keep the strand an Ensembl-format or region record states. A transcript HGVS notation is built with its transcript's strand (`VariationFeatureAdaptor.pm` line 2132).

**What correcting it would change.** Complementing the allele of a reverse-strand record before the comparison would give both spellings of a substitution one call.

**The class it produces.** `loftee_anc_allele_reverse_strand_record`: on a stop-gained or essential-splice row of a one-base substitution given on the reverse strand, a `LoF_filter` (JSON `lof_filter`) whose two values differ by the `ANC_ALLELE` item alone, and with it the row's `LoF` (`lof`), which reads `HC` where no other filter stands. Either engine may be the side with the item. A VCF record is always on the forward strand, so the shape has no row on the comparison cases or on the committed corpora that run the plugin, and no comparator codes the class.

Against the `ensemblorg/ensembl-vep` image, which ships no `samtools`, the plugin applies the filter to no record at all. The rows below come from a run with `samtools` on the container's `PATH`.

**How often the shape occurs.** Tier 3 of [Intended divergences from Ensembl VEP](../intended-divergences.md): the shape is a one-base substitution on a reverse-strand line of an input format other than VCF, which no cut uses. 97 of the 217 Ensembl-format lines of the committed corpora are such a line, in two corpora, and 10 flag sets run the plugin. A multi-allelic record is outside the class, since Ensembl VEP's plugin filters none of its alleles ([section 4 of the LoFTEE page](../plugins/loftee.md#4-the-ancestral-allele-filter-withheld-from-every-allele-of-a-multi-allelic-record)).

## 1. Two stop gains, each written on both strands

**In short.** On GRCh38, `21:32314600 C>T` is a stop gain on `ENST00000339944` whose base is the ancestral one, and `21:46326358 T>A` a stop gain on `ENST00000652508` whose base is not: the ancestral FASTA reads `T` at both positions. Written on the reverse strand, Ensembl VEP spares the first the filter and filters the second. vep-rs filters the first and spares the second on either strand.

### 1.1 The records

The input is in Ensembl VEP's default format. Both transcripts are on the forward strand.

```
21	32314600	32314600	C/T	+	ancestral_plus
21	32314600	32314600	G/A	-	ancestral_minus
21	46326358	46326358	T/A	+	derived_plus
21	46326358	46326358	A/T	-	derived_minus
```

### 1.2 What each engine writes

The `LoF` and `LoF_filter` values of each record's row on its stop-gained transcript:

| Record | Ensembl VEP 116.3 | vep-rs |
| --- | --- | --- |
| `ancestral_plus` | `LC`, `END_TRUNC,ANC_ALLELE` | `LC`, `END_TRUNC,ANC_ALLELE` |
| `ancestral_minus` | `LC`, `END_TRUNC` | `LC`, `END_TRUNC,ANC_ALLELE` |
| `derived_plus` | `HC`, no filter | `HC`, no filter |
| `derived_minus` | `LC`, `ANC_ALLELE` | `HC`, no filter |

`LoF_flags` and `LoF_info` are the same on both engines. The call itself differs on `derived_minus`, where no other filter stands. `END_TRUNC` keeps `ancestral_minus` at `LC` on both sides.

### 1.3 Why vep-rs's rows are the correct ones

`A/T` on the reverse strand at `21:46326358` replaces a forward-strand `T` with `A`: the codon `tTg` becomes `tAg` in both spellings. The ancestral base there is `T`, the reference base, so the allele is the derived one. Ensembl VEP compares the written `T` with the ancestral `T`, reads them as equal and filters the row.

`G/A` at `21:32314600` replaces a forward-strand `C` with `T`, the ancestral base. Ensembl VEP compares the written `A` with `T` and leaves the filter off.

The substitutions the plugin filters wrongly are common ones: at a position where the ancestral base is the reference base, every reverse-strand `A/T`, `T/A`, `C/G` and `G/C` that is a loss of function is filtered, since the written base is the forward-strand reference base.

On GRCh37 the `master` branch does the same. Over the GRCh37 LoFTEE golden corpus's data files, the stop gain `21:45924725 A>T` on `ENST00000323084`, where the ancestral base is `A`, is `HC` from both engines when written `A/T` on the forward strand. Written `T/A` on the reverse strand, Ensembl VEP writes `LC` with `ANC_ALLELE` and vep-rs `HC`.

### 1.4 The same change named by its transcript

`ENST00000674895.3:c.331-1G>C` names a splice-acceptor change of a reverse-strand transcript, `C>G` at `21:36938995` on the forward strand, where the ancestral base is `C`. The notation gives a reverse-strand record, `G/C`. vep-rs writes `LoF=HC` on that transcript, the call of `21 36938995 C G`. Ensembl VEP resolves such a notation through its database alone ([HGVS transcript notation](hgvs-transcript-input.md)). Given the same record as the region `21:36938995-36938995:-1/C`, it writes `LoF=LC` with `LoF_filter=ANC_ALLELE`, and `HC` for `21:36938995-36938995:1/G`.

### 1.5 Try it yourself

```
C=tests/golden/116/GRCh38-plugin-loftee
vep -i records.txt -o out.txt --offline --json_cache $C/json_cache \
  --format ensembl --species homo_sapiens --assembly GRCh38 \
  --fasta $C/reference.fa.gz \
  --plugin LoF,human_ancestor_fa:$C/plugin_data/human_ancestor.fa.gz,\
gerp_bigwig:$C/plugin_data/gerp_conservation_scores.homo_sapiens.GRCh38.bw
```

Ensembl VEP 116.3 takes its own cache, the same `--plugin` flag with `loftee_path:` added, `--dir_plugins` naming a checkout of the LOFTEE `grch38` branch, and a `samtools` on its `PATH` ([Reproducing the plugin concordance](../plugins/reproducing-concordance.md)). The reproduction is `scripts/divergences/reproductions/loftee_anc_allele_reverse_strand_record.toml`.
