# Check of the sequence tables against the GRCh38 reference

Reference: Ensembl release 116, GRCh38.p14, chr1:152300000-152327500 (forward strand), downloaded 2026-12-21; FLG ENSG00000143631.11, transcript ENST00000368799.2. Method: `tools/insilico-pcr.js` searches every site of each inner primer with up to 5 mismatches and lists the products up to 4,000 bp with the wild-type probe sites they contain. `npm test` repeats the checks marked "tested".

## Confirmed (tested)

| Target | Amplicon (GRCh38, chr1) | Variant coordinate | Probe offset | Longer products without a 3'-end mismatch |
|---|---|---|---|---|
| K4022X | 152302766-152302911 | 152302822 | 48 | none |
| 3321delA | 152311519-152311628 | 152311565 | 41 | 1,082 (2 mismatches), 2,054 (1), 3,029 (1) |
| S2554X | 152307166-152307348 | 152307225 | 53 | none |
| E2422X | 152307508-152307747 | 152307622 | 107 | 2,187 (0), 3,159 (0) |
| S3296X | 152304926-152305158 | 152304999 | 65 | 1,079 (5), 1,205 (4) |

- Each primer pair has exactly one perfect amplicon; its length, the variant coordinate and the probe offset equal the values in `src/data.js`.
- The recorded off-target lists (`T[].off`) are exactly the longer products in which neither primer has a 3'-end mismatch. Every one of them spans the target amplicon.
- Probe sites inside these products agree with table `OP`:

| Product | Probe sites inside (mismatches to the wild-type probe) |
|---|---|
| E2422X 2,187 bp | target, 0, 0 |
| E2422X 3,159 bp | target, 0, 0, 1 |
| 3321delA 1,082 / 2,054 / 3,029 bp | target only (paralogous sites have 4 mismatches) |
| S3296X 1,205 bp | target, 1 |
| S3296X 1,079 bp | target only |

- Exon coordinates used on the page equal those of ENST00000368799.2; the protein has 4061 amino acids.

## Longer products with a 3'-end mismatch (modelled since v0.3.0, tested)

Longer products in which one primer has a 3'-end mismatch (at most 2 mismatches in total). These were missing from the model up to v0.2.1. Since v0.3.0 all products of this kind found by the search (206, up to 5 mismatches per primer) are in table `OP3` of `src/data.js`, printed by `node tools/insilico-pcr.js --op3`; the table below shows only those with at most 2 mismatches. Their weight depends on the 3'-end extension probability (5% by default).

| Target | Product | Mismatches (F+R) | Spans target | Probe sites with 0 or 1 mismatch |
|---|---|---|---|---|
| S2554X | 3,099 bp | 1+0 | yes | target, 0, 0, 1 |
| 3321delA | 1,082 bp | 0+1 | yes | target |
| 3321delA | 3,026 bp | 1+1 | yes | target |
| 3321delA | 1,082 bp | 1+1 | no | 1 |
| E2422X | 1,212 bp | 0+2 | yes | target, 0 |
| E2422X | 3,156 bp | 1+0 | yes | target, 0, 0, 0 |
| E2422X | 1,212 (two), 1,215, 2,184 (two), 2,187, 3,156 bp | 1+0 or 2+0 | no | two to four sites with 0 or 1 mismatch |

S2554X has no longer product without a 3'-end mismatch, so its 3,099 bp product matters most there.

## Not reproduced

HRNR table (`HR`), searched on chr1:152212076-152224193 with up to 9 mismatches per primer:

| Target | Table (primer mismatches, length) | This search (best product) | Minimum probe mismatches wt/mut (table = search) |
|---|---|---|---|
| K4022X | 6+7, 179 bp | 7+6, 633 bp | 6 / 6 |
| 3321delA | 6+5, 1,224 bp | 7+6, 830 bp | 4 / 4 |
| S2554X | 9+9, 124 bp | 9+9, 273 bp | 5 / 4 |
| E2422X | 5+6, 2,741 bp | 5+8, 241 bp | 6 / 6 |
| S3296X | 4+7, 1,527 bp | 7+4, 1,527 bp | 5 / 6 |

Probe mismatches agree for all five targets; primer mismatches and length agree only for S3296X. The original search region or method is not recorded, so the difference is unexplained. With 11 or more primer mismatches the modelled HRNR amplification is negligible either way.

## Not checked

Outer (nested) primer products (`LP`), the paralogous-unit table (`RU`) beyond the sites used above, SNP positions and frequencies (`SN`, gnomAD), and the dimer and hairpin figures from Primer3.
