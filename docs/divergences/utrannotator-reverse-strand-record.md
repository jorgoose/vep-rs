# A record given on the reverse strand that UTRAnnotator reads as written

**The defect in one sentence.** For a record whose alleles are given on the reverse strand, Ensembl VEP's UTRAnnotator plugin splices the complement of the changed bases into the 5' UTR, so it misses the upstream start or stop codon the record makes, or reports one it does not make. vep-rs splices the bases the record describes, and the row carries the two fields of the record's forward-strand twin.

**Why this is a defect.** `C/A` on the reverse strand and `G/T` on the forward strand name one substitution. A transcript holds one changed sequence for it, however the record is written. The plugin turns the alternate allele by the transcript's strand and leaves out the record's own strand, so the two spellings of one substitution get two answers.

Four inputs give such a record: an Ensembl-format line whose strand column is `-`, a region whose strand is `-1`, an HGVS notation on a reverse-strand transcript, and an identifier of a variant the cache maps on the reverse strand. The alleles of a transcript's notation are read on the transcript's strand. None of the 14,574,753 variants of chromosome 21 in the Ensembl 116 GRCh38 cache is mapped so. A VCF record and an SPDI notation are always on the forward strand.

**What vep-rs does instead.** vep-rs takes the record's allele on the forward strand first, and then reads it on the transcript's strand. The plugin's parameters, fields and analyses are described under [UTRAnnotator](../plugins/transcript-model.md#utrannotator).

**Where it is in Ensembl VEP's source** (`VEP_plugins` and `ensembl-variation` at release/116):

- `UTRAnnotator.pm`, line 153, `run`: the alternate allele is `variation_feature_seq`, the allele as the record writes it.
- Line 208 passes it to `get_alt_coding` with the transcript's strand alone. Lines 1167-1177 reverse-complement it when that strand is negative; no line of the plugin reads the record's strand.
- `VariationFeatureOverlapAllele.pm`, lines 246-264: `feature_seq` reverse-complements the allele when the record's strand and the transcript's differ, which is the allele the plugin needs.
- `VariationFeatureAdaptor.pm`, lines 2055-2132: a variant read from an HGVS notation keeps the transcript's strand.

**What correcting it would change.** Reading `feature_seq` in place of `variation_feature_seq`, with no turn of its own, would give a reverse-strand record the fields of its forward-strand twin. No VCF run would change.

**The class it produces.** `utrannotator_reverse_strand_record`: a `5UTR_consequence` or `5UTR_annotation` that differs on a row of a record given on the reverse strand. No comparison tool codes it, since no committed corpus or comparison case runs the plugin on such a record. The concordance figures score consequence sets and never see the fields, so nothing is set aside in them.

**How often the shape occurs.** The index, [Intended divergences from Ensembl VEP](../intended-divergences.md), places this entry at its tier 3: no chromosome 21 cut carries the shape, since a VCF is on the forward strand. Of the 217 Ensembl-format lines of the committed corpora 107 are on the reverse strand, in two corpora. Three more corpora carry the shape: `GRCh38-input-region`, with 4 of its 23 region lines, and `GRCh38-input-hgvs` and `GRCh38-recoder`, with HGVS notations on reverse-strand transcripts. Four committed flag sets run the plugin, two in each UTRAnnotator corpus, all on VCF input.

## 1. Two substitutions in the upstream ORFs of SAMSN1

**In short.** `21 14546344 C/A -` gives an upstream ORF of the reverse-strand `ENST00000619120` a stop codon, and Ensembl VEP 116.3 reports nothing. `21 14546209 C/A -` makes no stop codon, and Ensembl VEP reports one. vep-rs reports the first and not the second. On the forward-strand twins, `G/T +` at the same positions, the two engines agree.

### 1.1 What a reader needs to know first

The five analyses and the two fields are described under [UTRAnnotator](../plugins/transcript-model.md#utrannotator). A gained stop is reported with `newSTOPDistanceToCDS`, the number of 5' UTR bases from the new stop codon's first base to the coding sequence, and `ref_StartDistanceToCDS`, the same count from the ORF's start codon.

### 1.2 The record

Four constructed Ensembl-format records on GRCh38, two substitutions written on each strand:

```
21	14546344	14546344	G/T	+	stop_gained_fwd
21	14546344	14546344	C/A	-	stop_gained_rev
21	14546209	14546209	G/T	+	no_stop_fwd
21	14546209	14546209	C/A	-	no_stop_rev
```

Both engines run `--plugin UTRAnnotator` with the slice of the published GRCh38 uORF table and the reference sequence of `tests/golden/116/GRCh38-plugin-utr-annotator`. Ensembl VEP reads the Ensembl 116 GRCh38 cache, vep-rs the corpus's slice of it.

### 1.3 What each engine writes

The two fields of the four rows on `ENST00000619120`. Every other column and field agrees.

| Record | Ensembl VEP 116.3 | vep-rs |
| --- | --- | --- |
| `stop_gained_fwd` | a gained stop, 416 bases from the coding sequence | the same |
| `stop_gained_rev` | `-` | a gained stop, 416 bases from the coding sequence |
| `no_stop_fwd` | `-` | the same |
| `no_stop_rev` | a gained stop, 279 bases from the coding sequence | `-` |

Ensembl VEP's two reverse-strand rows:

```
stop_gained_rev	21:14546344	A	ENSG00000155307	ENST00000619120	Transcript	5_prime_UTR_variant	17	-	-	-	-	-	IMPACT=MODIFIER;STRAND=-1;5UTR_annotation=-;5UTR_consequence=-;Existing_InFrame_oORFs=0;Existing_OutOfFrame_oORFs=4;Existing_uORFs=3
no_stop_rev	21:14546209	A	ENSG00000155307	ENST00000619120	Transcript	5_prime_UTR_variant	152	-	-	-	-	-	IMPACT=MODIFIER;STRAND=-1;5UTR_annotation=KozakContext=CCAATGT:KozakStrength=Weak:newSTOPDistanceToCDS=279:ref_type=uORF:Evidence=False:ref_StartDistanceToCDS=309;5UTR_consequence=5_prime_UTR_uORF_stop_codon_gain_variant;Existing_InFrame_oORFs=0;Existing_OutOfFrame_oORFs=4;Existing_uORFs=3
```

vep-rs's:

```
stop_gained_rev	21:14546344	A	ENSG00000155307	ENST00000619120	Transcript	5_prime_UTR_variant	17	-	-	-	-	-	IMPACT=MODIFIER;STRAND=-1;5UTR_annotation=Evidence=True:KozakContext=CTGATGC:KozakStrength=Weak:newSTOPDistanceToCDS=416:ref_StartDistanceToCDS=422:ref_type=uORF;5UTR_consequence=5_prime_UTR_uORF_stop_codon_gain_variant;Existing_InFrame_oORFs=0;Existing_OutOfFrame_oORFs=4;Existing_uORFs=3
no_stop_rev	21:14546209	A	ENSG00000155307	ENST00000619120	Transcript	5_prime_UTR_variant	152	-	-	-	-	-	IMPACT=MODIFIER;STRAND=-1;5UTR_annotation=-;5UTR_consequence=-;Existing_InFrame_oORFs=0;Existing_OutOfFrame_oORFs=4;Existing_uORFs=3
```

### 1.4 Why Ensembl VEP writes that

The transcript is on the reverse strand, so it reads a reverse-strand record's alleles as written: both records change a `C` to an `A`. The plugin takes the written `A`, turns it because the transcript's strand is negative, and splices a `T`.

The first upstream ORF begins at the start codon eight bases from the cap and reads `ATG CTG TGC ATT`. The first record changes the last base of `TGC`, at cDNA position 17. With the plugin's `T` the codon is `TGT`, no stop codon. The second record changes the first base of the codon `CAA` at cDNA positions 152 to 154, in frame with the start codon 121 bases from the cap. With the plugin's `T` the codon is `TAA`, a stop codon.

### 1.5 Why vep-rs's row is the correct one

The genome holds a `G` at both positions, a `C` on the reverse strand. The records replace that `C` with an `A`. The first codon becomes `TGA`, a stop codon, and the second `AAA`, which codes for lysine. The forward-strand records say the same: `G` to `T` on the genome is `C` to `A` on the transcript, and Ensembl VEP reports the stop codon on the first of them alone.

### 1.6 Try it yourself

```
vep -i records.txt -o out.txt --format ensembl --offline --json_cache <cache> \
  --fasta <fasta> --assembly GRCh38 \
  --plugin UTRAnnotator,file=uORF_5UTR_GRCh38_PUBLIC.txt
```

The reproduction `scripts/divergences/reproductions/utrannotator_reverse_strand_record.toml` runs both engines on the four records, and on the two reverse-strand ones in region format, `21:14546344-14546344:-1/A` and `21:14546209-14546209:-1/A`, where the engines differ the same way. Ensembl VEP resolves an HGVS notation or an identifier only through a database, so the reproduction holds neither; in vep-rs `ENST00000619120.5:c.-414C>A` carries the fields of `stop_gained_rev`.
