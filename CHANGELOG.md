# Changelog

## 0.3.0 (2026-12-22)

- **Model change:** longer products in which a primer has a 3'-end mismatch are now modelled (`data.js` table `OP3`, 206 products up to 4,000 bp with up to 5 mismatches per primer: 3321delA 111, S2554X 33, E2422X 39, S3296X 23, K4022X none). They arise by the same injection rule as same-length products of other repeat units (3'-end extension probability times the internal-mismatch factor) and give probe signal from the probe sites they contain. The whole search result is used, not only the products with at most 2 mismatches listed in v0.2.1: for 3321delA those carry about a quarter of the total priming weight.
- Simulated single-PCR accuracy (60 degC, 300 wells) falls at long extension times. E2422X with the default 5% probability: 70% at 120 s (was 100%) and 33% at 135 s (was 65%). 3321delA: 67% at 180 s with 30% probability (was 100%). S2554X: 66% at 180 s with 30% probability (was 100%). No change at 45 or 60 s for any target, for S3296X and K4022X, or for nested PCR at the tested conditions.
- `long3: false` switches the products off. They are also off when `offProbe` is set, so `offProbe: 1, hrProbe: false` still reproduces the original model exactly.
- The page no longer says that in-silico PCR gives no non-specific product for S2554X.
- Added `.gitattributes` (LF line endings). With CRLF conversion on Windows the reference checksum test failed and `tools/insilico-pcr.js` stopped with an error.

## 0.2.1 (2026-12-22)

- Checked the long off-target products against the GRCh38 reference (Ensembl) by in-silico PCR on two segments stored in `data/reference/`. E2422X: products of exactly 2,187 and 3,159 bp with no primer mismatch, containing the target probe site plus two perfect wild-type probe sites (and one 1-mismatch site in the 3,159 bp product). This confirms the table added in 0.2.0.
- **Model change:** the two S3296X products are now assigned. Both end at the target reverse primer and span the target: 1,205 bp starts at the unit-3620 site (4 mismatches) and contains that unit's probe site (1 mismatch); 1,079 bp starts at a non-homologous site (5 mismatches) and contains the target probe site only. They now give signal accordingly (previously none). No change in simulated accuracy at the tested conditions.
- Added tests that rerun the in-silico PCR on the reference segments.
- Downloaded the full reference with provenance (`tools/fetch-reference.js`, run by a GitHub Actions workflow): chr1:152300000-152327500 and the HRNR region, Ensembl release 116, GRCh38.p14, with gene, transcript and protein identifiers and SHA-256 in `data/reference/MANIFEST.json`.
- Full-region check (`tools/insilico-pcr.js`, `docs/REFERENCE_CHECK.md`, tested): all five amplicons, variant coordinates and probe offsets match the tables; the recorded off-target lists are exactly the longer products without a 3'-end mismatch; the probe-site table is confirmed for E2422X, 3321delA and S3296X.
- Found and documented, not changed: longer products with a 3'-end mismatch are not modelled (for example S2554X 3,099 bp with one mismatch, containing two perfect wild-type probe sites), and the HRNR primer mismatches of the table are reproduced for one of five targets only.

## 0.2.0 (2026-12-21)

Pre-submission (P0) work from the research plan. Simulation results change in the places marked **model change**.

### Structure
- Split the single-file page into `index.html` (interface), `src/engine.js` (model) and `src/data.js` (tables). The engine runs in Node without a browser.
- Added an automated test suite (`npm test`) and a CI workflow.
- Added `docs/parameters.json` (parameter manifest), `docs/MODEL.md`, an English README and this changelog.
- The page shows engine version and seed and exports a JSON record and a curve CSV.
- Removed a leftover hot-reload script that had no function on the published page.

### Model
- **Model change (P0-1):** amplification competition and channel signal of long off-target products are separate. Signal now comes from the probe sites a product contains (`data.js` table `OP`): the target's own site reports the sample's allele, and paralogous sites add wild-type (HEX) signal by their probe mismatches. The E2422X products (2,187 bp: target F to the R site of unit 1773; 3,159 bp: to unit 1449) contain two perfect wild-type probe sites each besides the target site, so single-PCR accuracy for E2422X still drops at extension times of 135 s or more (65% at 135 s, 33% from 150 s; previously 67% and 33%). The 3321delA products span the target with only 4-mismatch paralogous sites. The S3296X products cannot be assigned from the table and give no signal. The previous rule (every off-target product adds wild-type signal 1) remains as the hypothetical option `offProbe: 1` ("가상: 모든 비특이 산물이 정상 신호만 냄").
- **Model change (P0-1):** HRNR product contributes probe signal per channel as exp(-0.8 x probe mismatches) from the real sequences (4 to 6 mismatches, so below 5% per copy). The hypothetical "probe binds HRNR" option is unchanged.
- **Model change (P0-6):** simulated Cq uses baseline subtraction and a sustained threshold crossing, per channel; undetected is `null` instead of the sentinel 99. Affects the band positions and the NTC delay figure slightly.
- (P0-7) The DNA-input panel reports simulated classification accuracy with exact (Clopper-Pearson) 95% intervals and two separate criteria (point estimate, one-sided lower bound). It is no longer called a limit of detection.
- (P0-8) Recruitment uses the carrier probability 2q - q^2 and a binomial target (80% assurance) next to the expected-value count. The "all k correct" bound is labelled a design example.
- Repeated trials report exact 95% intervals overall, per genotype and for NTC positives, and use the page seed.

### Verified without code change
- (P0-2) Mis-priming injection and competition: outputs are finite, non-negative and bounded across all presets and extreme inputs (property test). Mass balance and primer or probe consumption are still not modelled.
- (P0-3) Nested reagent contamination is dosed once per reaction and the genomic template for off-target and HRNR products counts each dose once (test and code comments).
- (P0-4) Primer-site and probe-site SNP components behave as described, including allele drop-out (test). The fixed penalties remain assumptions.

### Not done
- Calibration or validation against measured data; uncertainty of parameters.
- Phased haplotype input for repeat structures beyond 10 to 12 repeats (P0-5 is documented as a scope limit only).
- Re-alignment of the long off-target products against the reference genome (done for E2422X and S3296X in 0.2.1).
- Full data provenance (transcript, accessions, releases, raw files), English interface, license.
