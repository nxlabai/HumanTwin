# Reference segments

Two segments of the GRCh38 reference (chromosome 1, forward strand, FLG exon 3) used to check the long off-target products against the genome. They were read from the Ensembl REST API (`sequence/region/human/1:152300000..152327500:1`, GRCh38) on 2026-12-22.

| File | Content | Length |
|---|---|---|
| `E2422X_offtarget_segment.fa` | starts at the E2422X forward primer site, ends 10 bp after the reverse primer site of repeat unit 1449 | 3,169 bp |
| `S3296X_offtarget_segment.fa` | 1,067 bp before the S3296X forward primer site to 1,219 bp after it | 2,286 bp |

How they were obtained: the sequence was displayed in a browser and the two segments were copied from it, not downloaded as a file. The copy is checked by `npm test`: in-silico PCR on the segments reproduces every recorded product length and primer mismatch count exactly, which a copying error at a primer or probe site, or any inserted or missing base between them, would break. Exact genomic start coordinates were not recorded, and the Ensembl release number was not captured.

Limits: these are windows around the targets, not the full 23.5 kb region, so they confirm the recorded products but cannot show that no other product exists. A complete, byte-exact download with release metadata is still an open provenance item.
