# HGVSg on a multi-allelic record written on the reverse strand

The `HGVSg` text of a record that lists several alternate alleles, all of them written on the reverse strand of the chromosome.

On such a record Ensembl VEP trims each allele from the wrong end of the span, so `HGVSg` names bases the record does not change. vep-rs reads the alleles on the forward strand before it trims them, and writes the notation both engines write for the same record in its forward-strand spelling. The difference is in the text of the field and not in any tuple. No comparator has a class for it, since no committed comparison holds such a record under `--hgvsg`.

## What each engine does

Under `--hgvsg`, Ensembl VEP trims every alternate allele of a multi-allelic record against the reference on its own, to place and class it. The lines below are of `Bio/EnsEMBL/Variation/VariationFeature.pm` and `Utils/Sequence.pm` in `ensembl-variation` at release/116:

- `VariationFeature.pm`, line 1970: `trim_sequences` is called with the alleles as written and the span on the chromosome, and without its strand argument.
- `Sequence.pm`, lines 1006-1029: with no strand given, a base shared at the start of the two alleles moves the start of the span, and one shared at their end moves the end. The same lines hold the two moves the other way round for a strand of -1.
- `VariationFeature.pm`, lines 1997 and 2010: the allele is reverse-complemented after the trim, when the span is already set.

An allele written on the reverse strand reads the chromosome backwards: its first base stands at the end of the span. So the bases trimmed from its start are taken off the wrong end, and the bases that change are looked for beside the place where they stand.

vep-rs reverse-complements the alleles first and trims them afterwards, so each trimmed base leaves the end of the span it stands at.

An allele that shares no base with the reference at either end keeps the record's span, so the difference does not reach it. Nor does it reach a record with one alternate allele, which `hgvs_genomic` does not trim. Ensembl VEP's parser trims such an insertion or deletion as it reads it, by the written alleles too (`Bio/EnsEMBL/VEP/Parser.pm` lines 881 and 995). vep-rs matches that placement, and this entry leaves it as it is.

## One record written on both strands

The reference reads `ATG` at 21:42391055-42391057 on GRCh38, and `AC` after it. The two lines give the same three changes there, in Ensembl VEP's default input format, the second with every allele reverse-complemented:

```
21	42391055	42391057	ATG/G/ATCG/CTG	+	forward
21	42391055	42391057	CAT/C/CGAT/CAG	-	reverse
```

Under `--hgvsg` both engines write the values of the second column for `forward`, and vep-rs writes them for `reverse` as well:

| Change | `forward`, both engines, and `reverse`, vep-rs | `reverse`, Ensembl VEP |
| --- | --- | --- |
| `AT` deleted | `21:g.42391055_42391056del` | `21:g.42391057_42391058del` |
| `C` inserted after `AT` | `21:g.42391056_42391057insC` | `21:g.42391055_42391056insC` |
| `A` to `C` | `21:g.42391055delinsCTG` | `21:g.42391056_42391057insCT` |

Every other column of the rows agrees.

## Why vep-rs writes the row it does

The bases `ATGAC` from 42391055 on settle the first two changes:

- The record deletes `AT` and leaves `GAC`. `21:g.42391055_42391056del` leaves `GAC`. Ensembl VEP's `21:g.42391057_42391058del` deletes `GA` and leaves `ATC`.
- The record inserts `C` between `T` and `G`, which gives `ATCGAC`. `21:g.42391056_42391057insC` gives it. Ensembl VEP's `21:g.42391055_42391056insC` gives `ACTGAC`.

The third change is a substitution. Both engines write an allele that trims to one with all its written bases at the trimmed span ([HGVSg](../output/vep-and-tab.md#hgvsg)), here `CTG` over the one base that changes, on the forward strand as well. That form holds more bases than the change, and `21:g.42391055A>C` would name it alone. This entry corrects the place and leaves the form: the base that changes is 42391055, where Ensembl VEP's insertion for `reverse` replaces no base.

A record and its spelling on the other strand state one change, so they take one notation, which Ensembl VEP writes when the record is spelt on the forward strand. That holds for the default 3' shift. Under `--shift_hgvs 0` both engines look for a duplicated copy before the site first on the reverse strand and after it first on the forward (`VariationFeature.pm` line 2011), so the two spellings can name different copies.

## Which records reach it

The record needs two or more alternate alleles, the reverse strand, and an alternate allele that shares its first or last base with the reference. Ensembl VEP's default input format carries a strand, and so does the mapping an identifier resolves to. A VCF record is on the forward strand, and an HGVS, SPDI or region record has one alternate allele.

The entry is tier 3 of [the index](../intended-divergences.md). None of the 217 Ensembl-format lines of the golden corpora has the shape. Three committed flag sets pass `--hgvsg`, all on VCF input.

## How to reproduce it

Write the two lines to a file, tab-separated. Run [the commands of the closing section](reproducing.md#the-commands) on it with `--format ensembl` and `--hgvsg` added to both, over the GRCh38 cache and FASTA. The reproduction record `hgvsg_reverse_strand_multi_allelic_trim` runs both engines on them over the gene models and the reference of the `GRCh38-gtf-builder` corpus.
