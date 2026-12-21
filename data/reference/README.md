# Reference data

Downloaded from the Ensembl REST API by `tools/fetch-reference.js`, run on GitHub Actions (`.github/workflows/fetch-reference.yml`). `MANIFEST.json` records the URLs, time, release and SHA-256 of each sequence.

| Item | Value |
|---|---|
| Source | Ensembl release 116 (REST 15.12), fetched 2026-12-21 |
| Assembly | GRCh38.p14 (GCA_000001405.29) |
| FLG gene | ENSG00000143631.11, chr1:152302165-152325239, reverse strand |
| Canonical transcript | ENST00000368799.2; protein ENSP00000357789.1, 4061 aa |

| File | Content |
|---|---|
| `FLG_GRCh38.fa` | chr1:152300000-152327500, forward strand (27,501 bp) |
| `HRNR_GRCh38.fa` | chr1:152212076-152224193, forward strand (12,118 bp) |
| `FLG_gene.json`, `HRNR_gene.json` | gene, transcript, exon and protein identifiers with versions |
| `E2422X_offtarget_segment.fa`, `S3296X_offtarget_segment.fa` | two segments copied by hand for v0.2.1 before the download existed; `npm test` shows they are exact substrings of `FLG_GRCh38.fa` (chr1:152307508-152310676 and chr1:152303859-152306144) |

The check itself is `tools/insilico-pcr.js`; results and open points are in `docs/REFERENCE_CHECK.md`.
