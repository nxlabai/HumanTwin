# Changelog

## 0.2.0 (2026-12-21)

Pre-submission (P0) work from the research plan. Simulation results change in the places marked **model change**.

### Structure
- Split the single-file page into `index.html` (interface), `src/engine.js` (model) and `src/data.js` (tables). The engine runs in Node without a browser.
- Added an automated test suite (`npm test`) and a CI workflow.
- Added `docs/parameters.json` (parameter manifest), `docs/MODEL.md`, an English README and this changelog.
- The page shows engine version and seed and exports a JSON record and a curve CSV.
- Removed a leftover hot-reload script that had no function on the published page.

### Model
- **Model change (P0-1):** generic off-target products still compete for amplification but no longer add to the wild-type (HEX) signal by default. The previous behaviour is available as the hypothetical option `offProbe: 1` ("가상: 긴 비특이 산물에도 정상 프로브가 붙음"). Consequence: the drop in single-PCR accuracy for E2422X at extension times of 135 s or more appears only with that option; the "긴 신장" preset now switches it on, and the primer review text says so.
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
- Per-product probe-site check for the long off-target products from sequence coordinates.
- Full data provenance (transcript, accessions, releases, raw files), English interface, license.
