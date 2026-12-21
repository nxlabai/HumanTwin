// HumanTwin simulation engine: sequence-informed stochastic model of TaqMan qPCR
// genotype calling for five FLG variants. Research and education use only. Every output
// is a simulated value from an unvalidated phenomenological model, not a measurement,
// and must not be used for diagnosis or treatment decisions.
//
// This file has no DOM dependency. It runs in a browser (global `HumanTwin`) and in
// Node (`require('./src/engine.js')`). Parameter provenance: docs/parameters.json.
// Model description and known limitations: docs/MODEL.md.
(function (root, factory) {
  const node = typeof module === 'object' && module.exports;
  const E = factory(node ? require('./data.js') : root.HumanTwinData);
  if (node) module.exports = E;
  root.HumanTwin = E;
})(typeof globalThis !== 'undefined' ? globalThis : this, function (D) {
'use strict';
const VERSION = '0.3.0';
const { T, RU, NE, RX, HR, SN, LP, OP, OP3 } = D;

// ---------------------------------------------------------------- parameters
// Named constants. All except COPIES_PER_NG are assumptions (see docs/parameters.json).
const PARAMS = Object.freeze({
  NC: 40,                 // qPCR cycles
  CAP: 1e11,              // saturation scale of the competition term (copies)
  COPIES_PER_NG: 1000 / 3.3, // haploid genome copies per ng (3.3 pg per copy)
  UNG: 0.001,             // fraction of carry-over product surviving UNG
  HOT: 1000,              // fold reduction of initial dimers by hot start
  BSA: 5,                 // fold reduction of effective inhibitor concentration by BSA
  CARRY: 1e-4,            // first-round product carried into the second reaction
  IRE: [0.339, 0.854],    // cumulative 10/11-repeat allele frequency (Irish sample, Brown 2012)
  CALL_MIN: 0.15,         // no-call below this signal magnitude
  CALL_WT_MAX: 25,        // angle (deg) below which the call is wild type
  CALL_MUT_MIN: 65,       // angle (deg) above which the call is homozygous variant
  CQ_THRESHOLD: 0.03,     // default fluorescence threshold for Cq
  NOISE_SD: 0.006,        // per-cycle additive fluorescence noise
  PROBE_SNP_SIGNAL: 0.1,  // relative signal when a SNP lies under the probe
  PROBE_MM_DECAY: 0.8,    // probe binding = exp(-decay * mismatches)
  OFF_PROBE: 0,           // probe signal of off-target products whose probe sites are not known
  DONOR: [0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2], // donor genotype of a splash, from the 4/4/3 plate layout
});
const { NC, CAP, UNG, HOT, BSA, CARRY, IRE } = PARAMS;

// ---------------------------------------------------------------- random numbers
// Seeded 32-bit generator (mulberry32). Same seed and inputs give the same outputs.
const makeRng = s => () => { s = s + 0x6D2B79F5 | 0; let t = Math.imul(s ^ s >>> 15, 1 | s); t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; };
let rnd = makeRng(7);
const seed = s => { rnd = makeRng(s); };
const gauss = () => Math.sqrt(-2 * Math.log(1 - rnd())) * Math.cos(2 * Math.PI * rnd());
// Poisson sampling: exact (Knuth) up to mean 50, rounded normal approximation above.
const pois = m => { if (m > 50) return Math.max(0, Math.round(m + Math.sqrt(m) * gauss())); let l = Math.exp(-m), k = 0, p = rnd(); while (p > l) { k++; p *= rnd(); } return k; };

// ---------------------------------------------------------------- sequence rules
// [internal mismatches, 3'-end mismatch] between a site sequence and a primer/probe
const diff = (a, b) => { let m = 0; for (let i = 0; i < b.length - 1; i++) m += a[i] !== b[i]; return [m, a.at(-1) !== b.at(-1)]; };
const probeBind = p => Math.exp(-PARAMS.PROBE_MM_DECAY * p);
const unit = (t, z) => { const p = diff(z.P, t.wt), o = NE[t.id]; return { f: diff(z.F, t.F), r: diff(z.R, t.R), x: o && diff(z.X, o.F), y: o && diff(z.Y, o.R), h: probeBind(p[0] + p[1]) }; };
// Paralogous repeat units per target, plus the units added by duplication of repeat 8 or 10
const UN = Object.fromEntries(T.map(t => [t.id, RU[t.id].rows.filter(z => !z.own).map(z => unit(t, z))]));
for (const t of T) for (const z of RX[t.id]) UN[t.id].push({ ...unit(t, z), d: z.d });
// Fraction bound with 5 degC Tm loss per mismatch and a perfect-match Tm of 62 degC
const bind = (m, T) => 1 / (1 + Math.exp((T - 62 + 5 * m) / 1.5));
// Probe sites inside the long off-target products: hx = summed wild-type probe binding of the
// paralogous units inside the product, tg = 1 if it also spans the target's own probe site
const OPC = Object.fromEntries(T.map(t => [t.id, Object.fromEntries(Object.entries(OP[t.id] || {}).map(([len, z]) => [len, { tg: z.target, hx: z.units.reduce((a, aa) => { const p = diff(RU[t.id].rows.find(r => r.aa === aa).P, t.wt); return a + probeBind(p[0] + p[1]); }, 0) }]))]));
const LONG = { S3296X: [[2177, 4]] }; // long product created by duplication of repeat 10
// Priming probability for [internal mismatches, 3'-end mismatch] at annealing temperature c.T
const prime = ([m, e], c) => Math.exp(-.7 * m * Math.max(.2, 1 + (c.T - 60) / 8)) * (e ? Math.pow(c.s3, Math.max(.2, 1 + (c.T - 60) / 10)) : 1);
// Longer products with a 3'-end primer mismatch (table OP3), summed per product length because
// equal lengths grow alike: q = priming probability, h = q-weighted wild-type binding of the
// paralogous probe sites inside, t = q-weighted number of target probe sites inside
const long3 = c => [...OP3[c.t.id].reduce((by, [len, mF, eF, mR, eR, tg, sites]) => {
  const q = prime([mF, eF], c) * prime([mR, eR], c), v = by.get(len) || { len, q: 0, h: 0, t: 0 };
  return by.set(len, { len, q: v.q + q, h: v.h + q * sites.reduce((a, p) => a + probeBind(p), 0), t: v.t + q * tg });
}, new Map()).values()].filter(z => z.q > 0);
// Nearest-neighbour duplex energy of a primer 3' end on the partner primer (SantaLucia 1998, 37 degC, 1 M NaCl)
const NND = { AA: -1, AT: -.88, TA: -.58, CA: -1.45, GT: -1.44, CT: -1.28, GA: -1.3, CG: -2.17, GC: -2.24, GG: -1.84 }, rcp = q => [...q].reverse().map(b => ({ A: 'T', T: 'A', G: 'C', C: 'G' })[b]).join('');
const duplex = q => { let d = 1.96; for (let i = 0; i < q.length - 1; i++) { const p = q.slice(i, i + 2); d += NND[p] ?? NND[rcp(p)]; } for (const e of [q[0], q.at(-1)]) if ('AT'.includes(e)) d += .05; return d; };
const DM = (F, R) => {
  const all = [['F끼리', F, F], ['F 끝이 R에', F, R], ['R 끝이 F에', R, F], ['R끼리', R, R]].map(([n, a, b]) => { let g = 0, q = ''; const t = rcp(b); for (let k = 3; k <= a.length; k++) { const e = a.slice(-k); if (!t.includes(e)) break; const d = duplex(e); if (d < g) { g = d; q = e; } } return { n, g, q, len: a.length + b.length - q.length }; }), top = all.reduce((p, v) => v.g < p.g ? v : p);
  return { ...top, p: all.reduce((z, v) => z + Math.exp((-v.g - 3) / .616), 0) }; // p: propensity relative to one -3 kcal/mol pair
};
const DI = Object.fromEntries(T.map(t => [t.id, { i: DM(t.F, t.R), o: NE[t.id] && DM(NE[t.id].F, NE[t.id].R) }]));
const seedD = (c, d) => c.dim * d.p * Math.exp(-(c.T - 60) * .2) / (c.hot ? HOT : 1);
// Fraction of products of length len completed within ext seconds (20 nt/s, logistic width 200 nt)
const reach = (len, ext) => 1 / (1 + Math.exp((len - 20 * ext) / 200));

// ---------------------------------------------------------------- conditions
const DEFAULTS = Object.freeze({
  ng: 10, T: 60, ext: 45, s3: 0.05, c1: 18, nest: true, hit: 0, vol: 1, old: 0, open: false,
  ung: false, re: 0, src: 0, inh: 0, dil: 1, bsa: false, dim: 0, hot: true, rpt: '0,0',
  hyp: false, hm: 11, hq: false, e1: 60, sv: null, sp: 1,
});
const INPUT_KEYS = [...Object.keys(DEFAULTS), 'x', 'offProbe', 'hrProbe', 'long3'];
// Derives per-condition tables. offProbe and hrProbe are the v0.2.0 observation-model
// options. offProbe: null (default) = long off-target products give probe signal from the
// probe sites they contain (table OP), and none where the sites are unknown; a number =
// uniform HEX signal per copy for every off-target product (1 reproduces the pre-0.2.0
// model). hrProbe = HRNR product gives probe signal according to its probe mismatches
// (true by default; false reproduces the pre-0.2.0 model). long3 = include longer products with
// a 3'-end primer mismatch; on by default unless offProbe selects a uniform-signal rule.
const setup = c => ({
  ...c, offProbe: c.offProbe ?? null, hrProbe: c.hrProbe ?? true, long3: c.long3 ?? (c.offProbe ?? null) === null,
  l3: (c.long3 ?? (c.offProbe ?? null) === null) ? long3(c) : [],
  lp: c.nest ? LP[c.t.id].map(z => ({ q: prime([z[1], z[2]], c) * prime([z[3], z[4]], c), e: reach(z[0], 1.65 * c.e1), t: z[5], u: z[6], X: !z[1], Y: !z[3] })) : [],
  k: UN[c.t.id].filter(u => !u.d || c.rpt !== '0,0').map(u => ({ d: u.d, i: prime(u.f, c) * prime(u.r, c), h: u.h, ...(c.nest ? { o: prime(u.x, c) * prime(u.y, c), l: prime(u.x, c) + prime(u.y, c) } : {}) })),
});
// Builds a ready-to-run condition for a target id with the page defaults plus overrides.
// `snp` selects a primer/probe-site SNP by its identifier.
function condition(target, over = {}) {
  const t = T.find(x => x.id === target);
  if (!t) throw new Error('unknown target: ' + target);
  const { snp, ...o } = over, c = { ...DEFAULTS, x: t.x, ...o, t };
  c.nest = !!NE[t.id] && !!c.nest;
  if (snp) { c.sv = SN[t.id].v.find(z => z[1] === snp); if (!c.sv) throw new Error('unknown SNP for ' + target + ': ' + snp); }
  for (const k of ['ng', 'T', 'ext', 'x', 's3', 'c1', 'hit', 'vol', 'old', 're', 'inh', 'dil', 'dim', 'hm', 'e1']) if (!Number.isFinite(c[k]) || c[k] < 0) throw new Error('invalid value for ' + k + ': ' + c[k]);
  if (!(c.ng > 0) || !(c.dil > 0)) throw new Error('ng and dil must be positive');
  return setup(c);
}
// Plain, serialisable copy of the inputs of a condition (for exports and provenance)
const inputs = c => ({ target: c.t.id, ...Object.fromEntries(INPUT_KEYS.filter(k => k in c && k !== 'sv').map(k => [k, c[k]])), snp: c.sv ? c.sv[1] : null });

// ---------------------------------------------------------------- one well
// g: true genotype 0 wild type, 1 heterozygous, 2 homozygous variant, 3 no-template control.
// Returns FAM (variant) and HEX (wild type) curves over NC cycles plus diagnostics.
function well(g, c) {
  // Inhibitor comes with the sample, so NTCs have none. Efficiency halves at concentration 1.
  const n = c.ng * 1000 / 3.3 / c.dil, I = c.inh && g !== 3 ? c.inh * Math.exp(.6 * gauss()) / c.dil / (c.bsa ? BSA : 1) : 0, sup = x => 1 / (1 + x * x), fi = sup(I), f2 = c.nest ? sup(I * CARRY) : fi;
  const late = Math.log(1e8) * (1 / Math.log(1 + .95 * f2) - 1 / Math.log(1.95)); // delay of an internal control (1,000 copies)
  const E = f2 * Math.min(1, .98 / (1 + Math.exp(c.T - 64)) * (1 + .01 * gauss())) * reach(c.t.len, c.ext);
  let w = g === 0 ? pois(n) : g === 1 ? pois(n / 2) : 0, m = g === 2 ? pois(n) : g === 1 ? pois(n / 2) : 0;
  // Well-to-well contamination: a droplet (vol nL) of another sample arrives with probability hit
  let cont = 0; const splash = q => { if (!c.hit || rnd() >= c.hit) return; const d = PARAMS.DONOR[Math.floor(rnd() * 11)], v = pois(q); cont += v; if (d === 0) w += v; else if (d === 2) m += v; else { const z = pois(v / 2); w += z; m += Math.max(0, v - z); } };
  splash(n * c.vol / 2000); // splash while dispensing 2 uL gDNA
  // Repeat number: d8 alleles with repeat 8 duplicated, d10 alleles with repeat 10 duplicated
  let hp = null, d8 = 0, d10 = 0; if (g !== 3 && c.rpt !== '0,0') { hp = c.rpt === 'r' ? [0, 1].map(() => { const p = rnd(); return p < IRE[0] ? 0 : p < IRE[1] ? 1 : 2; }) : c.rpt.split(',').map(Number); d8 = hp.filter(v => v > 0).length; d10 = hp.filter(v => v > 1).length; if (c.hyp && d8) w += pois(n * d8 / 2); }
  // Primer/probe-site SNP on one of the two chromosomes. x0 = target copies carrying the SNP
  let x0 = 0, xp = 0; const sv = c.sv, xM = g === 2 || g === 1 && c.sp === 1, sk = sv && sv[0], th = sv ? (sv[5] ? .05 : sv[3] === 0 ? prime([0, 1], c) : prime([sv[3] < 5 ? 2.7 : 1, 0], c)) : 1, xo = sk === 'X' || sk === 'Y', xi = sk === 'F' || sk === 'R', hP = sk === 'P' ? PARAMS.PROBE_SNP_SIGNAL : 1;
  if (sv && g !== 3) { x0 = Math.round((xM ? m : w) / (g === 1 ? 1 : 2)); if (xM) m -= x0; else w -= x0; }
  // Carry-over product from earlier runs: mean `old` copies enter every well
  let past = 0; const prev = q => { if (!c.old) return; const v = pois(q); let z = 0; if (v < 50) for (let i = 0; i < v; i++) z += rnd() < 6 / 11; else z = Math.min(v, pois(v * 6 / 11)); past += v; w += z; m += v - z; }, left = c.ung ? UNG : 1;
  if (c.nest || c.open) prev(c.old * left); // nested: earlier first-round product into round 1; single: opened earlier qPCR product
  let U = c.k.map(u => { const q = u.d === 8 ? d8 / 2 : u.d === 10 ? d10 / 2 : 1; return g === 3 || !q ? 0 : pois(n * q); });
  // Reagent contamination: every well of a lot receives DNA of the same source. gDNA also
  // carries the paralogous units and is not degraded by UNG. In a nested run each of the
  // two reactions has its own reagents, so reag() is called once per reaction: the first
  // dose is amplified and diluted like sample DNA, the second is added after the carry.
  let lot = 0; const gd = c.src < 2 ? c.re : 0, reag = () => { if (!c.re) return; const a = c.src === 0 ? pois(c.re) : c.src === 1 ? pois(c.re / 2) : 0, b = c.src === 2 ? pois(c.re) : c.src === 1 ? pois(c.re / 2) : 0; w += a; m += b; lot += a + b; if (gd) U = U.map((v, j) => c.k[j].d ? v : v + pois(gd)); };
  reag();
  let lpz = 0;
  if (c.nest) { // first round: outer primers pre-amplify the target unit
    const rt = reach(NE[c.t.id].len, 1.65 * c.e1), E1 = .95 * (1 + .01 * gauss()) * fi * rt, Q = c.lp.map(() => 0), n0 = g === 3 ? 0 : n; let XA = xo ? 0 : 1, LQ = 0; let a = 1, S = 0, d1 = c.dim ? pois(seedD(c, DI[c.t.id].o)) : 0; const K1 = U.reduce((q, v, j) => q + v * c.k[j].o, 0);
    for (let i = 1; i <= c.c1; i++) { const k = CAP / (CAP + ((w + m) * a + x0 * XA + K1 * S + d1 + n0 * LQ) * 3); XA = XA * (1 + E1 * k) + (xo ? E1 * E1 * th * (i - 1) * k : 0); LQ = 0; for (let j = 0; j < Q.length; j++) { const z = c.lp[j], e = E1 * z.e / rt; Q[j] = Q[j] * (1 + e * k) + e * e * z.q * (i - 1) * k; LQ += Q[j]; } d1 *= 1 + .9 * fi * k; S = S * (1 + E1 * k) + E1 * E1 * (i - 1) * k; a *= 1 + E1 * k; }
    lpz = LQ / (a + LQ); const tq = Q.reduce((p, v, j) => p + v * c.lp[j].t, 0), uq = U.map((_, j) => Q.reduce((p, v, q) => p + (c.lp[q].u.includes(j) ? v : 0), 0));
    if (x0) x0 = pois(x0 * (XA + Q.reduce((p, v, j) => p + v * c.lp[j].t * (xo && c.lp[j][sk] ? th : 1), 0)) * CARRY); w = pois(w * (a + tq) * CARRY); m = pois(m * (a + tq) * CARRY); const D = n * Math.pow(1 + E1, c.c1); prev(c.old); // UNG cannot be used in round 2 (it would degrade the round-1 product)
    splash(D / (1 + 3 * D / CAP) * c.vol / 20000); // splash when the 20 uL round-1 tube is opened
    U = U.map((v, j) => pois(v * (1 + c.k[j].l * E1 * c.c1 + c.k[j].o * S + uq[j]) * CARRY)); reag();
  }
  const K = U.reduce((q, v, j) => q + v * c.k[j].i, 0), Kh = U.reduce((q, v, j) => q + v * c.k[j].i * c.k[j].h, 0); let pp = 0, ph = 0;
  // Genomic template for off-target and HRNR products. Nested: (sample + round-1 reagent
  // gDNA) diluted by CARRY, plus round-2 reagent gDNA. Each dose is counted once.
  const N = (g === 3 ? 0 : n) + gd, off = !N ? [] : [...c.t.off, ...(d10 && LONG[c.t.id] || []).map(v => [...v, d10 / 2])].map(([len, mm, q = 1]) => ({ ...(OPC[c.t.id][len] || { tg: 0, hx: PARAMS.OFF_PROBE }), a: pois((c.nest ? N * CARRY + gd : N) * q), e: E / reach(c.t.len, c.ext) * reach(len, c.ext) * Math.exp(-mm * Math.max(.05, .35 * (1 + (c.T - 60) / 8))) }));
  // Longer products with a 3'-end mismatch: seeded from genomic template (diluted by CARRY in nested runs) like other mis-primed
  // products, then amplified with matching ends. a = copies per unit of priming probability
  const n3 = c.nest ? N * CARRY + gd : N, l3 = N ? c.l3.map(z => ({ ...z, a: 0, e: E / reach(c.t.len, c.ext) * reach(z.len, c.ext) })) : [];
  // Wild-type share of the genomic template that seeds the off-target products
  const fw = N ? ((g === 3 ? 0 : n) * (g === 0 ? 1 : g === 1 ? .5 : 0) + gd * (c.src === 0 ? 1 : .5)) / N : 1, sites = c.offProbe === null;
  const x = Math.min(1, c.x * Math.exp(-(c.T - 60) * .25)), pb = 1 / (1 + Math.exp(c.T - 66)), gain = 1 + .03 * gauss(), F = [], H = [];
  // HRNR: present in gDNA at the same copy number as the target. Outer primers do not match, so nested only dilutes it
  const hv = HR[c.t.id], real = c.hm > 10, hn = (c.nest ? N * CARRY + gd : N) * (real ? bind(hv.m[0], c.T) * bind(hv.m[1], c.T) : bind(c.hm / 2, c.T) ** 2), hl = real ? hv.l : c.t.len, he = E / reach(c.t.len, c.ext) * reach(hl, c.ext); let hr = 0;
  // Probe signal per HRNR copy: hypothetical "probe binds HRNR" option, or the real probe mismatches
  const hW = c.hq ? 1 : real && c.hrProbe ? probeBind(hv.p[0]) : 0, hM = !c.hq && real && c.hrProbe ? probeBind(hv.p[1]) : 0;
  const di = DI[c.t.id].i; let pd = c.dim ? pois(seedD(c, di)) : 0, syb = null;
  for (let i = 0; i < NC; i++) {
    // Amplification: every product competes for primers and enzyme (saturation term k)
    const s = w + m + pp + pd + hr + (xi ? xp : x0) + off.reduce((a, o) => a + o.a, 0) + l3.reduce((a, o) => a + o.a * o.q, 0), k = CAP / (CAP + s * 3), inj = E * E * i * k; // mis-primed product is complete from the second cycle
    pp += pp * E * k + K * inj; ph += ph * E * k + Kh * inj;
    w *= 1 + E * k; m *= 1 + E * k; if (xi) xp = xp * (1 + E * k) + x0 * th * E * E * i * k; else x0 *= 1 + E * k; pd *= 1 + .9 * f2 * k; hr += hr * he * k + hn * he * he * i * k; off.forEach(o => o.a *= 1 + o.e * k); l3.forEach(o => o.a += o.a * o.e * k + n3 * o.e * o.e * i * k);
    const offS = off.reduce((a, o) => a + o.a, 0) + l3.reduce((a, o) => a + o.a * o.q, 0), xs = xi ? xp : x0, ds = w + m + xs + pp + offS + pd * di.len / c.t.len + hr * hl / c.t.len; if (syb === null && ds / (ds + CAP) > .03) syb = i + 1; // signal an intercalating dye would show (length-weighted)
    // Observation: only products with a probe-binding basis contribute to a channel.
    // HEX (wild type) sees w, probe-matching paralogous units (ph), HRNR and the paralogous
    // probe sites inside long off-target products; FAM (variant) sees m and HRNR likewise.
    // A long product that spans the target amplicon also reports the sample's own allele.
    // Each probe site on a product counts as one signal (probe assumed not limiting).
    const oW = sites ? off.reduce((a, o) => a + o.a * (o.hx + o.tg * fw), 0) + l3.reduce((a, o) => a + o.a * (o.h + o.t * fw), 0) : offS * c.offProbe, oM = sites ? off.reduce((a, o) => a + o.a * o.tg * (1 - fw), 0) + l3.reduce((a, o) => a + o.a * o.t * (1 - fw), 0) : 0;
    const mm = m + (xM ? xs * hP : 0) + (hM ? hr * hM : 0) + oM, W = w + (xM ? 0 : xs * hP) + ph + (hW ? hr * hW : 0) + oW, z = v => v / (v + CAP), tot = z(W + mm), r = W + mm ? W / (W + mm) : 0;
    F.push(Math.max(0, gain * pb * tot * ((1 - r) + x * r) + PARAMS.NOISE_SD * gauss())); H.push(Math.max(0, gain * pb * tot * (r + x * (1 - r)) + PARAMS.NOISE_SD * gauss()));
  }
  return { g, F, H, sim: pp / (w + m + pp || 1), cont, past, lot, I, late, hp, lpz, sv: sv && g !== 3, syb, dz: pd / (w + m + pp + pd || 1), hz: hr / (w + m + pp + pd + hr + 1e6) };
}

// ---------------------------------------------------------------- calling and Cq
// Fixed heuristic thresholds (not a general calling rule): -1 no call, 0 WT, 1 Het, 2 Mut
const call = (f, h) => { if (Math.hypot(f, h) < PARAMS.CALL_MIN) return -1; const a = Math.atan2(f, h) * 180 / Math.PI; return a < PARAMS.CALL_WT_MAX ? 0 : a > PARAMS.CALL_MUT_MIN ? 2 : 1; };
const ok = (w, c) => w.g === 3 ? c === -1 : c === w.g;
const endCall = w => call(w.F[NC - 1], w.H[NC - 1]);
// Simulated Cq of one channel curve: fractional cycle (1-based) at which the
// baseline-corrected signal first crosses `threshold` and stays above it in the next
// cycle. Returns null when the channel is not detected (no sentinel value).
// The baseline is the median of cycles 3..10, shortened if the curve already rises
// within that window (relative to cycles 3..5).
function cq(curve, { threshold = PARAMS.CQ_THRESHOLD, baseline = [3, 10] } = {}) {
  const n = curve.length; let end = Math.min(baseline[1], n);
  const lead = curve.slice(baseline[0] - 1, baseline[0] + 2).sort((a, b) => a - b), ref = lead.length === 3 ? lead[1] : 0;
  for (let i = baseline[0] + 2; i < end; i++) if (curve[i] - ref >= threshold / 2) { end = i; break; }
  const win = curve.slice(baseline[0] - 1, end).sort((a, b) => a - b), base = win.length >= 3 ? win[win.length >> 1] : 0, y = i => curve[i] - base;
  if (y(0) >= threshold && (n < 2 || y(1) >= threshold)) return 1;
  for (let i = 1; i < n; i++) if (y(i) >= threshold && y(i - 1) < threshold && (i === n - 1 || y(i + 1) >= threshold)) return i + (threshold - y(i - 1)) / (y(i) - y(i - 1));
  return null;
}
const cqWell = (w, o) => ({ FAM: cq(w.F, o), HEX: cq(w.H, o) });
const firstCq = (w, o) => { const q = cqWell(w, o), v = [q.FAM, q.HEX].filter(x => x !== null); return v.length ? Math.min(...v) : null; };

// ---------------------------------------------------------------- statistics
const lgamma = x => { const g = [76.18009172947146, -86.50532032941677, 24.01409824083091, -1.231739572450155, 1.208650973866179e-3, -5.395239384953e-6]; let y = x, t = x + 5.5, s = 1.000000000190015; t -= (x + .5) * Math.log(t); for (const c of g) s += c / ++y; return -t + Math.log(2.5066282746310005 * s / x); };
// P(X <= k) for X ~ Binomial(n, p)
function binomCdf(k, n, p) {
  if (k < 0) return 0; if (k >= n) return 1; if (p <= 0) return 1; if (p >= 1) return 0;
  let s = 0; const lp = Math.log(p), lq = Math.log1p(-p), ln = lgamma(n + 1);
  for (let j = 0; j <= k; j++) s += Math.exp(ln - lgamma(j + 1) - lgamma(n - j + 1) + j * lp + (n - j) * lq);
  return Math.min(1, s);
}
const bisect = (f, target) => { let a = 0, b = 1; for (let i = 0; i < 60; i++) { const mid = (a + b) / 2; if (f(mid) > target) a = mid; else b = mid; } return (a + b) / 2; };
// Exact (Clopper-Pearson) binomial confidence interval for k successes in n trials.
// lower1 is the one-sided lower bound at the same confidence level.
function clopperPearson(k, n, conf = .95) {
  const a = 1 - conf, lo = al => k === 0 ? 0 : bisect(p => binomCdf(k - 1, n, p), 1 - al), up = al => k === n ? 1 : bisect(p => binomCdf(k, n, p), al);
  return { k, n, p: n ? k / n : NaN, lower: lo(a / 2), upper: up(a / 2), lower1: lo(a), conf };
}
// Carrier probability under Hardy-Weinberg: heterozygous or homozygous, 2q - q^2,
// multiplied by an enrichment factor r and capped at 1.
const carrierProb = (q, r = 1) => Math.min(1, (2 * q - q * q) * r);
// Number to recruit for k carriers: expected-value count and the smallest N for which
// P(at least k carriers among N) >= assurance (binomial).
function recruit(k, p, assurance = .8) {
  const expected = Math.ceil(k / p), tail = N => 1 - binomCdf(k - 1, N, p);
  if (p >= 1) return { expected: k, assured: k, assurance };
  let a = k, b = Math.max(k, expected); while (tail(b) < assurance) b *= 2;
  while (a < b) { const mid = a + b >> 1; if (tail(mid) >= assurance) b = mid; else a = mid + 1; }
  return { expected, assured: a, assurance };
}

// ---------------------------------------------------------------- experiments
// 96-well plate: per row 4 WT, 4 Het, 3 Mut, 1 NTC (32/32/24/8 in total)
function plate(c, s) { if (s !== undefined) seed(s); const P = []; for (let r = 0; r < 8; r++) for (let k = 0; k < 12; k++) P.push(well(k < 4 ? 0 : k < 8 ? 1 : k < 11 ? 2 : 3, c)); return P; }
// Repeated simulation: nPos sample wells (genotypes in turn) and nNtc no-template wells.
// Accuracies come with exact 95% confidence intervals for the simulated wells; these
// quantify Monte Carlo error only, not model or parameter uncertainty.
function trial(c, s = 7, { nPos = 300, nNtc = 200 } = {}) {
  seed(s);
  let k = 0, q = 0, no = 0, ip = 0, dz = 0, hz = 0, lz = 0, z = 0; const ys = [], A = [], Z = [], G3 = [0, 0, 0], byG = [0, 0, 0], nG = [0, 0, 0], av = a => a.reduce((p, v) => p + v, 0) / a.length;
  for (let i = 0; i < nPos; i++) { const g = i % 3, w = well(g, c), e = endCall(w), good = ok(w, e); k += good; byG[g] += good; nG[g]++; no += e < 0; ip += w.late >= 2; dz += w.dz; hz += w.hz; lz += w.lpz; q += w.sim; const t = firstCq(w); if (t !== null) A.push(t); }
  for (let i = 0; i < nNtc; i++) { const w = well(3, c); if (w.syb !== null) ys.push(w.syb); const e = endCall(w); if (!ok(w, e)) { z++; G3[e]++; const t = firstCq(w); if (t !== null) Z.push(t); } }
  return { p: k / nPos, q: q / nPos, z: z / nNtc, no: no / nPos, ip: ip / nPos, dz: dz / nPos, hz: hz / nPos, lz: lz / nPos, ys: ys.length / nNtc, yc: ys.length ? av(ys) : 0, G3, d: Z.length && A.length ? av(Z) - av(A) : null, nPos, nNtc, seed: s, ci: clopperPearson(k, nPos), byGenotype: byG.map((v, g) => clopperPearson(v, nG[g])), ntc: clopperPearson(z, nNtc) };
}
// Simulated classification accuracy against DNA input (formerly called "LoD"). For each
// input amount, n wells per genotype; `worst` is the genotype with the lowest accuracy
// and carries its exact confidence interval. This is not an analytical limit of
// detection: the grid is arbitrary and no measured dose-response is involved.
const ACCURACY_GRID = [.01, .03, .1, .3, 1, 3, 10];
function accuracyScan(c, s = 99, { grid = ACCURACY_GRID, n = 200 } = {}) {
  seed(s);
  return grid.map(ng => { const by = [0, 1, 2].map(g => { let k = 0; for (let i = 0; i < n; i++) { const w = well(g, { ...c, ng }); if (ok(w, endCall(w))) k++; } return clopperPearson(k, n); }), worst = by.reduce((a, b) => b.p < a.p ? b : a); return { ng, p: worst.p, worst, byGenotype: by }; });
}
// Lowest input from which every higher grid point also meets the criterion.
// useLowerBound: require the one-sided 95% lower confidence bound (not the point estimate) to reach `level`.
function accuracyLimit(scan, level = .95, useLowerBound = false) { let q = null; for (let i = scan.length - 1; i >= 0 && (useLowerBound ? scan[i].worst.lower1 : scan[i].p) >= level; i--) q = scan[i]; return q; }

// ---------------------------------------------------------------- export
const GENO = ['WT', 'Het', 'Mut', 'NTC'], CALLS = { '-1': 'no-call', 0: 'WT', 1: 'Het', 2: 'Mut' };
const wellName = i => 'ABCDEFGH'[i / 12 | 0] + (i % 12 + 1);
// Full record of a simulated plate: inputs, seed, engine version, raw curves, calls, Cq
function plateRecord(P, c, s, extra = {}) {
  return {
    tool: 'HumanTwin', engineVersion: VERSION, kind: 'simulated plate (not measured data)', seed: s, inputs: inputs(c), ...extra,
    wells: P.map((w, i) => { const e = endCall(w), q = cqWell(w); return { well: wellName(i), genotype: GENO[w.g], call: CALLS[e], correct: ok(w, e), cqFAM: q.FAM, cqHEX: q.HEX, FAM: w.F, HEX: w.H, contaminationCopies: w.cont, carryoverCopies: w.past, reagentCopies: w.lot, inhibitor: w.I, repeatAlleles: w.hp ? w.hp.map(v => v + 10) : null, snp: !!w.sv }; }),
  };
}
// Long-format CSV of the raw curves: one row per well and cycle
function curvesCsv(P) {
  const rows = ['well,genotype,call,cycle,FAM,HEX'];
  P.forEach((w, i) => { const e = CALLS[endCall(w)]; for (let j = 0; j < NC; j++) rows.push([wellName(i), GENO[w.g], e, j + 1, w.F[j].toFixed(6), w.H[j].toFixed(6)].join(',')); });
  return rows.join('\n') + '\n';
}

return { VERSION, PARAMS, DEFAULTS, data: D, makeRng, seed, gauss, pois, diff, bind, prime, reach, duplex, DM, DI, UN, setup, condition, inputs, well, call, ok, endCall, cq, cqWell, firstCq, lgamma, binomCdf, clopperPearson, carrierProb, recruit, plate, trial, accuracyScan, accuracyLimit, ACCURACY_GRID, plateRecord, curvesCsv, wellName };
});
