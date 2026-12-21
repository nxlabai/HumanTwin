# HumanTwin model description (engine v0.3.0)

Status: unvalidated research model. All equations are phenomenological; parameters are listed with their basis in `parameters.json`. Symbols follow `src/engine.js`.

## 1. Template sampling

Haploid copies per reaction: `n = 1000 * DNA(ng) / (3.3 * dilution)`.
Wild type and homozygous variant wells start with `Poisson(n)` copies of their allele; heterozygous wells with two independent `Poisson(n/2)` draws. Poisson draws are exact up to a mean of 50 and use a rounded normal approximation above.

Not modelled: diploid linkage of the two alleles in one cell, fragmentation, extraction loss, quantification error.

## 2. Efficiency

- Inhibition: `f(I) = 1 / (1 + I^2)`, `I` lognormal across samples (SD 0.6), reduced by dilution and BSA. NTCs carry no inhibitor. In nested runs the second reaction sees `I * CARRY`.
- Extension: `R(L, t) = 1 / (1 + exp((L - 20 t) / 200))` for product length `L` and extension time `t`.
- Per-cycle efficiency: `E = f2 * min(1, 0.98 / (1 + exp(T - 64)) * (1 + 0.01 z)) * R(L, t)`.

## 3. Amplification and competition

All products compete through one saturation term `k = CAP / (CAP + 3 S)`, `CAP = 1e11`, where `S` is the sum of target, paralogous-unit, dimer, HRNR, SNP-bearing and off-target product copies.

- Target: `N(c+1) = N(c) * (1 + E k)`.
- Mis-primed products (paralogous units, HRNR, primer-site SNP alleles): growth as above plus an injection term `K * E^2 * i * k` in cycle `i`, where `K` is the genomic template count times the priming probability.
- Longer products with a 3'-end primer mismatch (table `OP3`, since v0.3.0): the same injection rule, `n * q * e^2 * i * k`, with `q` the product of both priming probabilities, `e` the efficiency for the product length and `n` the genomic template (diluted by `CARRY` in nested runs). Products of equal length are summed.
- Priming probability: `exp(-0.7 m s(T))` for `m` internal mismatches, times the 3-prime-end extension probability when the last base mismatches.
- Nested PCR: a first round of `c1` cycles with outer primers, including first-round non-specific products, followed by a `CARRY = 1e-4` transfer.

Verified by test: outputs are finite, non-negative and bounded for all presets and for extreme inputs. Not modelled: mass balance, primer and probe consumption, probe cleavage kinetics, concentration units.

## 4. Observation model

For each cycle, with `W` the copies seen by the wild-type (HEX) probe and `M` those seen by the variant (FAM) probe:

```
total = (W + M) / (W + M + CAP),  r = W / (W + M)
HEX = gain * pbind * total * (r + x (1 - r)) + noise
FAM = gain * pbind * total * ((1 - r) + x r) + noise
```

`x` is the probe cross-reactivity, `gain` a per-well factor (SD 3%), `noise` additive (SD 0.006, clipped at 0).

Since v0.2.0 amplification competition and channel signal are separate. A product contributes to a channel only with a probe-binding coefficient:

| Product | Competes | HEX coefficient | FAM coefficient |
|---|---|---|---|
| Target, wild-type allele | yes | 1 | 0 (cross-reactivity via `x`) |
| Target, variant allele | yes | 0 | 1 |
| Paralogous repeat unit | yes | `exp(-0.8 * probe mismatches)` | 0 |
| HRNR, real sequence | yes | `exp(-0.8 * p_wt)` | `exp(-0.8 * p_mut)` |
| HRNR, hypothetical option | yes | 1 | 0 |
| Long off-target product, sites known | yes | sum of `exp(-0.8 * mismatches)` over contained paralogous sites, plus the wild-type share if it spans the target | variant share if it spans the target |
| Longer product with a 3'-end mismatch (`OP3`) | yes | sum of `exp(-0.8 * mismatches)` over contained paralogous sites, plus the wild-type share if it contains the target probe site | variant share if it contains the target probe site |
| Long off-target product, sites unknown | yes | 0 | 0 |
| Primer dimer | yes | 0 | 0 |

Probe sites in the long off-target products (`data.js` table `OP`). Each product is explained by one primer pair: for homologous sites, length = amplicon length + 3 x (unit position of F - unit position of R), with the recorded mismatch sum. All rows are confirmed by in-silico PCR on the downloaded GRCh38 reference (`data/reference/`, Ensembl release 116): product lengths, primer mismatch counts and probe-site positions match exactly (`docs/REFERENCE_CHECK.md`, tested).

| Target | Product | F site | R site | Spans target | Paralogous probe sites inside (probe mismatches) |
|---|---|---|---|---|---|
| E2422X | 2,187 bp | target (2422) | unit 1773 | yes | 2098 (0), 1773 (0) |
| E2422X | 3,159 bp | target (2422) | unit 1449 | yes | 2098 (0), 1773 (0), 1449 (1) |
| 3321delA | 1,082 bp | unit 1431 | target (1107) | yes | 1431 (4) |
| 3321delA | 2,054 bp | unit 1755 | target (1107) | yes | 1755 (4), 1431 (4) |
| 3321delA | 3,029 bp | unit 2080 | target (1107) | yes | 2080 (4), 1755 (4), 1431 (4) |
| S3296X | 1,205 bp | unit 3620 (4 mismatches) | target (3296) | yes | 3620 (1) |
| S3296X | 1,079 bp | non-homologous site in unit 3620 (5 mismatches) | target (3296) | yes | none |

Consequence for E2422X: every copy of a long product carries the sample's allele once and two perfect wild-type sites, so a homozygous variant sample gains HEX signal when long extension lets these products amplify. Products with a 3'-end mismatch add to this. Together they lower single-PCR accuracy at 120 s and above. Assumptions: one signal per probe site (probe not limiting), allele share taken from the genotype of the seeding template. Limits: the yield of products with a 3'-end mismatch depends on the assumed extension probability and is not measured; the search stops at 4,000 bp and 5 mismatches per primer, and first-round nested products are not used as template for them; `offProbe: 1` reproduces the earlier rule (every off-target product adds wild-type signal 1).

Channel sensitivity, baseline drift and optical cross-talk are treated symmetrically and are not calibrated.

## 5. Calling

No call if `sqrt(FAM^2 + HEX^2) < 0.15`; otherwise by the angle `atan2(FAM, HEX)`: below 25 degrees wild type, above 65 degrees homozygous variant, heterozygous between. These are fixed heuristics, not a general calling rule. They should be tuned on calibration data, frozen, and evaluated on independent data.

## 6. Simulated Cq

`cq(curve, {threshold, baseline})`: subtract the median of cycles 3 to 10 (shortened if the curve already rises), take the first crossing of the threshold (default 0.03) that is sustained in the next cycle, interpolate linearly. Returns `null` when the channel is not detected. Reported per channel. This is a simulated quantity, not a measured Cq.

## 7. Accuracy, intervals and what they mean

- `trial`: 300 sample wells (100 per genotype) and 200 NTC wells. Accuracy overall, per genotype, and NTC positives, each with an exact (Clopper-Pearson) 95% interval.
- `accuracyScan`: seven DNA inputs, 200 wells per genotype; the lowest genotype accuracy per input with its interval. `accuracyLimit` returns the lowest input from which all higher inputs meet 95%, by point estimate or by the one-sided 95% lower bound.

190 correct out of 200 is a point estimate of 95% with a two-sided 95% interval of about 91.0% to 97.6%; it does not show that accuracy is at least 95%. The intervals cover Monte Carlo error only. They contain no parameter or model uncertainty, and the scan is not an analytical limit of detection, which needs measured replicates and a dose-response analysis.

## 8. Recruitment calculation

Carrier probability under Hardy-Weinberg equilibrium: `p = min(1, (2q - q^2) * enrichment)`. Reported: the expected-value count `ceil(k / p)` and the smallest `N` with `P(Binomial(N, p) >= k) >= 0.8`. Frequency estimation error and population differences are not included. "If all k independent positives are correct the one-sided 95% lower bound is 0.05^(1/k)" is a design example, not a performance result.

## 9. Status of the pre-submission items (plan section 3.2)

| Item | Status |
|---|---|
| 1. Off-target and HRNR probe signal | Changed in v0.2.0; probe sites assigned for all listed products (confirmed on the GRCh38 reference); long products with a 3'-end mismatch added in v0.3.0 |
| 2. Injection and competition | Property-tested; mass balance and consumption not modelled |
| 3. Nested reagent contamination, double counting | Checked, no double counting found; documented and tested. Donor genotype distribution and lot correlation remain layout-based assumptions |
| 4. Primer-site and probe-site SNPs | Components tested; fixed penalties remain assumptions needing literature or data |
| 5. Repeat-number alleles | Scope limit stated in page and docs; phased-haplotype input not implemented |
| 6. Cq | Changed in v0.2.0 |
| 7. Accuracy against input, intervals | Changed in v0.2.0 |
| 8. Recruitment | Changed in v0.2.0 |

## 10. Not yet available

Calibration and hold-out separation, measured-curve import, parameter uncertainty (Bayesian or bootstrap prediction intervals), sensitivity and ablation runners, comparison with baseline models. Results computed with fixed parameters must not be described as uncertainty-calibrated.
