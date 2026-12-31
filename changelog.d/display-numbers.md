kind: Changed
area: Output formats, columns and headers

The `EXON`, `INTRON` and position columns are written digit by digit into one buffer: 2.5 percent less wall time with `--numbers` on 152,216 ClinVar chr21-22 records, 8 threads.
