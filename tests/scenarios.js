// Shared scenario definitions for the regression tests and the legacy golden generator.
// `defaults` mirrors the page's "기본값" preset.
const defaults = (t, NE) => ({
  t, ng: 10, T: 60, ext: 45, x: t.x, s3: 0.05, c1: 18, nest: !!NE[t.id], hit: 0, vol: 1,
  old: 0, open: false, ung: false, re: 0, src: 0, inh: 0, dil: 1, bsa: false, dim: 0, hot: true,
  rpt: '0,0', hyp: false, hm: 11, hq: false, e1: 60, sv: null, sp: 1,
});
const S = {
  default_K4022X: { target: 'K4022X', over: {} },
  default_3321delA: { target: '3321delA', over: {} },
  default_S2554X: { target: 'S2554X', over: {} },
  default_E2422X_nested: { target: 'E2422X', over: {} },
  default_S3296X: { target: 'S3296X', over: {} },
  low_dna: { target: 'K4022X', over: { ng: 0.01 } },
  cold_3321delA: { target: '3321delA', over: { T: 54 } },
  long_ext_E2422X_single: { target: 'E2422X', over: { ext: 180, nest: false } },
  weak3_E2422X_single: { target: 'E2422X', over: { s3: 0.4, nest: false } },
  splash_E2422X: { target: 'E2422X', over: { hit: 0.3 } },
  carryover_E2422X: { target: 'E2422X', over: { old: 100 } },
  reagent_E2422X: { target: 'E2422X', over: { ng: 0.1, re: 10 } },
  reagent_het_single: { target: 'S3296X', over: { re: 100, src: 1 } },
  inhibitor_E2422X: { target: 'E2422X', over: { inh: 3 } },
  dimer_E2422X: { target: 'E2422X', over: { ng: 0.1, nest: false, dim: 1e4, hot: false } },
  repeat12_E2422X: { target: 'E2422X', over: { s3: 0.12, nest: false, rpt: '2,2' } },
  repeat_random_S3296X: { target: 'S3296X', over: { rpt: 'r', hyp: true } },
  hrnr_hyp_S2554X: { target: 'S2554X', over: { hm: 0, hq: true } },
  snp_S3296X: { target: 'S3296X', over: {}, snp: 'rs138132031' },
  snp_probe_K4022X: { target: 'K4022X', over: { sp: 0 }, snp: 'rs370295034' },
  seed_other: { target: '3321delA', over: { ext: 120 }, seed: 12345 },
};
Object.defineProperty(S, 'defaults', { value: defaults, enumerable: false });
module.exports = S;
