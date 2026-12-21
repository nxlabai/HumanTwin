# HumanTwin: FLG qPCR genotyping simulator

A sequence-informed stochastic simulation of TaqMan qPCR genotype calling for five loss-of-function variants in the repetitive filaggrin gene (FLG): K4022X (formerly K4671X), 3321delA, S2554X, E2422X and S3296X.

**Live page:** https://nxlabai.github.io/HumanTwin/ (interface in Korean) · 한국어 설명: [README.ko.md](README.ko.md)

> **Research and education use only.** Every number on the page is a simulated value from a phenomenological model with assumed parameters. Nothing here has been calibrated or validated against measured qPCR data, and the primers and probes are in-silico candidates that have not been tested in the laboratory. Do not use the outputs for diagnosis or treatment decisions.

## What it models

- Poisson sampling of template copies at low DNA input
- Mis-priming on paralogous FLG repeat units, single versus nested PCR
- Long non-specific products, the paralogous gene HRNR, primer dimers and hot start
- Rare SNPs under primers and probes, FLG repeat-number alleles (10 to 12 repeats)
- PCR inhibitors, sample dilution, BSA
- Well-to-well splashes, carry-over product, reagent contamination, UNG
- Two-channel (FAM variant, HEX wild type) endpoint calling by signal magnitude and angle

The model is a phenomenological mixture model, not a biochemical kinetic model. See [docs/MODEL.md](docs/MODEL.md) for the equations, the assumptions and the open issues, and [docs/parameters.json](docs/parameters.json) for the value, unit, basis and status of each parameter.

## Repository layout

| Path | Content |
|---|---|
| `index.html` | User interface only |
| `src/engine.js` | Simulation engine, no DOM dependency (browser global `HumanTwin`, or `require` in Node) |
| `src/data.js` | Sequence, variant, SNP and in-silico PCR tables |
| `tests/` | Regression, unit and property tests (`npm test`, Node 18 or later, no dependencies) |
| `docs/MODEL.md` | Model description, limitations, status of the pre-submission corrections |
| `docs/parameters.json` | Parameter manifest |
| `data/reference/` | GRCh38 reference sequences and identifiers downloaded from Ensembl, with manifest |
| `docs/REFERENCE_CHECK.md` | Result of checking the tables against the reference |
| `tools/` | Reference download, in-silico PCR check, legacy regression fixture |

## Run

Open `index.html` in a browser, or serve the folder (`python3 -m http.server`). No build step. Fonts load from Google Fonts and fall back to system fonts offline.

Headless use:

```js
const HT = require('./src/engine.js');
const c = HT.condition('E2422X', { ng: 0.1, nest: false, s3: 0.15 });
const plate = HT.plate(c, 7);                 // 96 wells, seed 7
const summary = HT.trial(c, 7);               // 300 sample wells + 200 NTC, with exact 95% CIs
const scan = HT.accuracyScan(c);              // simulated accuracy against DNA input
const record = HT.plateRecord(plate, c, 7);   // inputs, seed, engine version, raw curves, calls, Cq
```

## Reproducibility

The same engine version, inputs and seed give identical output. The page shows the engine version and seed, and exports a JSON record (inputs, seed, version, raw FAM/HEX curves, calls, simulated Cq) and a CSV of the curves. `tests/fixtures/legacy-golden.json` pins the numerical behaviour of the original single-file model; the test suite shows that the extracted engine reproduces it exactly when the v0.2.0 corrections are switched off.

```
npm test
```

The tests verify the software against its own model description (stage V0 of the validation plan). They are not evidence of agreement with experiments.

## Limitations

- No measured data, no calibration, no independent validation. Confidence intervals on the page describe Monte Carlo error only.
- Efficiencies, mismatch penalties, cross-reactivity, noise, contamination and inhibition parameters are assumptions.
- The "simulated accuracy against DNA input" panel is not an analytical limit of detection.
- Repeat-number frequencies come from an Irish sample and must not be read as Korean or East Asian frequencies. Only 10 to 12 repeats with duplication of repeat 8 and/or 10 are modelled.
- Data provenance is partial: the GRCh38 reference (Ensembl release 116) with transcript and protein identifiers is in `data/reference/` and the amplicons and off-target products are checked against it (`docs/REFERENCE_CHECK.md`). The original extraction scripts, the gnomAD release with allele counts and the HRNR search are not reproduced.
- Long non-specific products in which a primer has a 3'-end mismatch are modelled (since v0.3.0) with the assumed 3'-end extension probability; their real yield is unknown.
- Other genomic regions besides HRNR, probe-primer interactions and multiplexing are not modelled.

## Data sources

Ensembl (GRCh38) for genomic sequence and in-silico PCR; gnomAD v4 (East Asian group) for variant and SNP frequencies; UniProt P20930 for the protein; Primer3web 4.1.0 and NCBI Primer-BLAST for primer checks; Sandilands et al. 2007 and Brown et al. 2012 for repeat-number alleles.

## License

No license has been chosen yet. Until one is added, the code and data are not licensed for reuse.
