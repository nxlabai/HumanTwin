// Software verification (plan stage V0): regression, unit and property tests of the engine.
// These tests check that the code does what the model description says. They say nothing
// about agreement with real qPCR data.
const test = require('node:test');
const assert = require('node:assert/strict');
const HT = require('../src/engine.js');
const scenarios = require('./scenarios.js');
const golden = require('./fixtures/legacy-golden.json');
const { T, NE, SN } = HT.data;
const NC = HT.PARAMS.NC;

const build = (s, extra = {}) => {
  const t = T.find(x => x.id === s.target), c = { ...scenarios.defaults(t, NE), ...s.over, ...extra };
  if (s.snp) c.sv = SN[t.id].v.find(z => z[1] === s.snp);
  return HT.setup(c);
};
const run8 = (s, extra) => { const c = build(s, extra); HT.seed(s.seed || 7); return Array.from({ length: 8 }, (_, i) => HT.well(i % 4, c)); };
const LEGACY = { offProbe: 1, hrProbe: false };

test('regression: engine reproduces the pre-refactor model exactly with the v0.2.0 corrections off', () => {
  for (const [name, s] of Object.entries(scenarios)) {
    const W = run8(s, LEGACY);
    W.forEach((w, i) => {
      const g = golden[name][i];
      assert.deepEqual(w.F, g.F, `${name} well ${i} FAM`);
      assert.deepEqual(w.H, g.H, `${name} well ${i} HEX`);
      assert.equal(w.sim, g.sim); assert.equal(w.cont, g.cont); assert.equal(w.lot, g.lot); assert.equal(w.hz, g.hz);
    });
  }
});

test('reproducibility: same seed and inputs give identical output, different seed differs', () => {
  const c = HT.condition('E2422X');
  const a = HT.plate(c, 7), b = HT.plate(c, 7), d = HT.plate(c, 8);
  assert.deepEqual(a, b);
  assert.notDeepEqual(a.map(w => w.F), d.map(w => w.F));
});

test('property: curves are finite, non-negative and bounded in every scenario, including extremes', () => {
  const extremes = {
    max_everything: { target: 'E2422X', over: { ng: 31.6, T: 54, ext: 180, s3: .5, c1: 25, hit: .6, vol: 100, old: 1e5, re: 1e4, src: 1, inh: 10, dim: 1e6, hot: false, rpt: 'r', hyp: true, hm: 0, hq: true, e1: 180, x: .5 } },
    min_everything: { target: '3321delA', over: { ng: .01, T: 66, ext: 15, s3: 0, c1: 8, e1: 20, x: 0, dil: 100 } },
    single_saturated: { target: 'S3296X', over: { ng: 31.6, old: 1e5, open: true, re: 1e4, src: 2 } },
  };
  for (const [name, s] of Object.entries({ ...scenarios, ...extremes })) for (const extra of [{}, LEGACY]) {
    for (const w of run8(s, extra)) {
      for (const v of [...w.F, ...w.H]) assert.ok(Number.isFinite(v) && v >= 0 && v <= 1.5, `${name}: fluorescence ${v}`);
      for (const k of ['sim', 'dz', 'hz', 'lpz']) assert.ok(Number.isFinite(w[k]) && w[k] >= 0 && w[k] <= 1, `${name}: ${k}=${w[k]}`);
      for (const k of ['cont', 'past', 'lot']) assert.ok(Number.isInteger(w[k]) && w[k] >= 0, `${name}: ${k}=${w[k]}`);
    }
  }
});

test('no-template control without contamination stays at baseline and is not called', () => {
  for (const t of T) {
    const c = HT.condition(t.id); HT.seed(3);
    for (let i = 0; i < 50; i++) { const w = HT.well(3, c); assert.equal(HT.endCall(w), -1); assert.equal(HT.firstCq(w), null); assert.ok(Math.max(...w.F, ...w.H) < .05); }
  }
});

test('default conditions call clean samples correctly for every target', () => {
  for (const t of T) { const r = HT.trial(HT.condition(t.id), 7); assert.ok(r.p >= .99, `${t.id}: accuracy ${r.p}`); assert.equal(r.z, 0); }
});

test('channel symmetry: WT and Mut homozygotes mirror each other when no asymmetric source is present', () => {
  // K4022X has no paralogous units, off-target products or nested step in the model
  const c = HT.condition('K4022X'), mean = (g, ch) => { HT.seed(11); let s = 0; for (let i = 0; i < 300; i++) s += HT.well(g, c)[ch][NC - 1]; return s / 300; };
  assert.ok(Math.abs(mean(0, 'H') - mean(2, 'F')) < .01);
  assert.ok(Math.abs(mean(0, 'F') - mean(2, 'H')) < .01);
  const het = (() => { HT.seed(11); let f = 0, h = 0; for (let i = 0; i < 300; i++) { const w = HT.well(1, c); f += w.F[NC - 1]; h += w.H[NC - 1]; } return [f / 300, h / 300]; })();
  assert.ok(Math.abs(het[0] - het[1]) < .02);
});

test('dilution series: a 10-fold input change shifts Cq by ln(10)/ln(1+E), the closed form for exponential growth', () => {
  const E = .98 / (1 + Math.exp(60 - 64)) * HT.reach(146, 45), expected = Math.log(10) / Math.log(1 + E);
  const meanCq = ng => { const c = HT.condition('K4022X', { ng }); HT.seed(5); let s = 0; for (let i = 0; i < 200; i++) s += HT.cq(HT.well(0, c).H); return s / 200; };
  const d1 = meanCq(1) - meanCq(10), d2 = meanCq(.1) - meanCq(1);
  assert.ok(Math.abs(d1 - expected) < .08 * expected, `delta Cq ${d1} vs ${expected}`);
  assert.ok(Math.abs(d2 - expected) < .08 * expected, `delta Cq ${d2} vs ${expected}`);
});

test('sampling: Poisson and Gaussian generators have the right moments in both regimes', () => {
  HT.seed(1);
  for (const lam of [.5, 5, 49, 51, 400]) {
    let s = 0, s2 = 0; const n = 40000; for (let i = 0; i < n; i++) { const v = HT.pois(lam); assert.ok(Number.isInteger(v) && v >= 0); s += v; s2 += v * v; }
    const m = s / n, v = s2 / n - m * m;
    assert.ok(Math.abs(m - lam) < 4 * Math.sqrt(lam / n) + .01, `mean at ${lam}: ${m}`);
    assert.ok(Math.abs(v / lam - 1) < .06, `variance at ${lam}: ${v}`);
  }
  let s = 0, s2 = 0; for (let i = 0; i < 40000; i++) { const v = HT.gauss(); s += v; s2 += v * v; }
  assert.ok(Math.abs(s / 40000) < .02 && Math.abs(s2 / 40000 - 1) < .03);
});

test('low input: heterozygous allele drop-out appears at 0.01 ng and accuracy falls', () => {
  const r = HT.trial(HT.condition('K4022X', { ng: .01 }), 7);
  assert.ok(r.byGenotype[1].p < .9, `het accuracy ${r.byGenotype[1].p}`);
  assert.ok(r.byGenotype[1].p < r.byGenotype[0].p);
});

test('P0-1: generic off-target products compete for amplification but give probe signal only via offProbe', () => {
  const s = scenarios.long_ext_E2422X_single;
  const meanH = extra => { const c = build(s, extra); HT.seed(21); let h = 0; for (let i = 0; i < 100; i++) h += HT.well(2, c).H[NC - 1]; return h / 100; };
  const off0 = meanH({ offProbe: 0, hrProbe: false }), off1 = meanH(LEGACY);
  assert.ok(off1 > off0 + .05, `HEX in Mut wells: legacy ${off1} vs corrected ${off0}`);
  // competition is unchanged: the off-target product still lowers the plateau of the true signal
  const meanF = over => { const c = build({ target: 'E2422X', over: { nest: false, ...over } }, { offProbe: 0 }); HT.seed(21); let f = 0; for (let i = 0; i < 100; i++) f += HT.well(2, c).F[NC - 1]; return f / 100; };
  assert.ok(meanF({ ext: 180 }) < meanF({ ext: 45 }) - .02);
});

test('P0-1: probe-site table for long off-target products is consistent with the repeat-unit table', () => {
  const mm = (a, b) => [...a].filter((c, i) => c !== b[i]).length;
  for (const [id, prods] of Object.entries(HT.data.OP)) {
    const t = T.find(x => x.id === id), rows = HT.data.RU[id].rows, own = rows.find(r => r.own).aa, row = aa => rows.find(r => r.aa === aa);
    for (const [len, z] of Object.entries(prods)) {
      const listed = t.off.find(o => o[0] === +len); assert.ok(listed, `${id} ${len} is a listed product`);
      assert.equal(z.target, 1);
      if (z.F === null) { assert.equal(z.units.length, 0); continue; } // non-homologous primer site: checked on the reference segment
      assert.equal(t.len + 3 * (z.F - z.R), +len, `${id} ${len}: length from unit positions`);
      assert.equal(mm(row(z.F).F, t.F) + mm(row(z.R).R, t.R), listed[1], `${id} ${len}: mismatch sum`);
      assert.ok(z.F >= own && own >= z.R, 'product spans the target unit');
      for (const u of z.units) assert.ok(u <= z.F && u >= z.R && u !== own, 'listed units lie inside the product');
    }
  }
  // E2422X: both long products contain two paralogous sites identical to the wild-type probe
  const e = T.find(x => x.id === 'E2422X'), P = aa => HT.data.RU.E2422X.rows.find(r => r.aa === aa).P;
  assert.equal(P(2098), e.wt); assert.equal(P(1773), e.wt); assert.equal(mm(P(1449), e.wt), 1);
});

test('reference check: in-silico PCR on GRCh38 segments reproduces the long products and their probe sites', () => {
  const fs = require('fs'), path = require('path');
  const read = f => fs.readFileSync(path.join(__dirname, '..', 'data', 'reference', f), 'utf8').split('\n').filter(l => l && l[0] !== '>').join('');
  const rc = s => [...s].reverse().map(b => ({ A: 'T', T: 'A', G: 'C', C: 'G' })[b]).join(''), mm = (a, b) => { let m = 0; for (let i = 0; i < a.length; i++) m += a[i] !== b[i]; return m; };
  const scan = (seq, q, max) => { const r = []; for (let i = 0; i + q.length <= seq.length; i++) { const m = mm(seq.substr(i, q.length), q); if (m <= max) r.push({ i, m }); } return r; };
  // products of a target on a forward-strand segment: F as given, R and (for minus-strand probes) the probe reverse-complemented
  const pcr = (id, file) => { const t = T.find(x => x.id === id), seq = read(file), pq = t.strand === '+' ? t.wt : rc(t.wt), F = scan(seq, t.F, 5), R = scan(seq, rc(t.R), 5), P = scan(seq, pq, 3), out = {};
    for (const f of F) for (const r of R) { const len = r.i + t.R.length - f.i; if (len > 0) (out[len] ||= []).push({ sum: f.m + r.m, probes: P.filter(p => p.i >= f.i && p.i + pq.length <= r.i + t.R.length).map(p => [p.i - f.i, p.m]) }); }
    return { t, out }; };
  const e = pcr('E2422X', 'E2422X_offtarget_segment.fa'), best = (r, len) => r.out[len].reduce((a, b) => b.sum < a.sum ? b : a);
  assert.deepEqual(best(e, 240), { sum: 0, probes: [[107, 0]] });
  assert.deepEqual(best(e, 2187), { sum: 0, probes: [[107, 0], [1079, 0], [2054, 0]] });
  assert.deepEqual(best(e, 3159), { sum: 0, probes: [[107, 0], [1079, 0], [2054, 0], [3026, 1]] });
  for (const [len, sum] of e.t.off) assert.equal(best(e, len).sum, sum);
  assert.equal(e.t.p, 107); // probe offset recorded in the target table
  const s = pcr('S3296X', 'S3296X_offtarget_segment.fa');
  assert.deepEqual(best(s, 233), { sum: 0, probes: [[65, 0]] });
  assert.deepEqual(best(s, 1205), { sum: 4, probes: [[65, 1], [1037, 0]] });
  assert.deepEqual(best(s, 1079), { sum: 5, probes: [[911, 0]] });
  for (const [len, sum] of s.t.off) assert.equal(best(s, len).sum, sum);
  // the probe-site table agrees: number of paralogous sites inside each product
  for (const [r, id] of [[e, 'E2422X'], [s, 'S3296X']]) for (const [len, z] of Object.entries(HT.data.OP[id])) assert.equal(best(r, len).probes.length, z.units.length + z.target, `${id} ${len}`);
});

test('reference check (full region): amplicons, recorded products and probe-site table agree with GRCh38', () => {
  const pcr = require('../tools/insilico-pcr.js'), fs = require('fs'), path = require('path');
  const ref = pcr.fasta('FLG_GRCh38.fa'), man = require('../data/reference/MANIFEST.json'), r = pcr.check(ref);
  assert.equal(ref.start, 152300000); assert.equal(ref.seq.length, man.files['FLG_GRCh38.fa'].length);
  assert.equal(require('crypto').createHash('sha256').update(ref.seq).digest('hex'), man.files['FLG_GRCh38.fa'].sha256_sequence);
  for (const t of T) {
    const z = r[t.id];
    assert.equal(z.perfectAmplicons, 1, `${t.id}: exactly one perfect amplicon`);
    assert.equal(z.amplicon.variant, t.pos, `${t.id}: variant coordinate`);
    assert.equal(z.amplicon.probeOffset, t.p, `${t.id}: probe offset`);
    // the recorded off-target list is exactly the set of longer products without a 3'-end mismatch
    const clean = z.products.filter(p => !p.end3).map(p => [p.len, p.sum]);
    assert.deepEqual(clean, t.off, `${t.id}: products without a 3'-end mismatch`);
    // probe-site table: every listed product spans the target, and its paralogous sites match
    for (const p of z.products.filter(p => !p.end3)) {
      const op = HT.data.OP[t.id][p.len], rows = HT.data.RU[t.id].rows, mmP = aa => { const q = rows.find(x => x.aa === aa).P; let m = 0; for (let i = 0; i < q.length; i++) m += q[i] !== t.wt[i]; return m; };
      assert.ok(op && p.spansTarget, `${t.id} ${p.len}`);
      assert.equal(p.probeSites.filter(s => s.target && s.mm === 0).length, 1);
      assert.deepEqual(p.probeSites.filter(s => !s.target && s.mm <= 1).map(s => s.mm).sort(), op.units.map(mmP).filter(m => m <= 1).sort(), `${t.id} ${p.len}: paralogous probe sites`);
    }
  }
  // the hand-copied segments used in v0.2.1 are exact substrings of the downloaded reference
  for (const [f, start] of [['E2422X_offtarget_segment.fa', 152307508], ['S3296X_offtarget_segment.fa', 152303859]]) {
    const seg = fs.readFileSync(path.join(__dirname, '..', 'data', 'reference', f), 'utf8').split('\n').filter(l => l && l[0] !== '>').join('');
    assert.equal(ref.seq.indexOf(seg), start - ref.start, f);
  }
  // metadata recorded with the download
  const g = require('../data/reference/FLG_gene.json'), c = g.transcripts.find(x => x.is_canonical);
  assert.equal(g.strand, -1); assert.equal(c.protein.length, 4061);
  assert.deepEqual(c.exons.map(e => [e.end, e.start]), [[152325239, 152325189], [152315477, 152315319], [152314747, 152302165]]);
});

test('P0-1: by default long E2422X products add wild-type signal to variant wells and report the target allele', () => {
  const run = (g, over, ch) => { const c = HT.condition('E2422X', { nest: false, ext: 180, ...over }); HT.seed(21); let v = 0; for (let i = 0; i < 100; i++) v += HT.well(g, c)[ch][NC - 1]; return v / 100; };
  assert.ok(run(2, {}, 'H') > run(2, { offProbe: 0 }, 'H') + .2, 'HEX in Mut wells rises with the contained wild-type sites');
  assert.ok(run(2, {}, 'F') > run(2, { offProbe: 1 }, 'F'), 'the target site inside the product still gives FAM');
  const r = HT.trial(HT.condition('E2422X', { nest: false, ext: 180 }), 7);
  assert.equal(r.byGenotype[0].p, 1); assert.ok(r.byGenotype[2].p < .1);
  assert.equal(HT.trial(HT.condition('E2422X', { ext: 180 }), 7).p, 1); // nested is unaffected
});

test('long products with a 3-prime-end mismatch: the table equals the in-silico PCR on GRCh38', () => {
  const pcr = require('../tools/insilico-pcr.js'), rows = pcr.long3(pcr.fasta('FLG_GRCh38.fa'));
  assert.deepEqual(HT.data.OP3, rows);
  // S2554X 3,099 bp: only the forward primer's last base differs; two perfect and one 1-mismatch paralogous probe site
  assert.ok(HT.data.OP3.S2554X.some(z => z[0] === 3099 && z.slice(1, 6).join() === '0,1,0,0,1' && [0, 1].every((m, i) => z[6].filter(v => v === m).length === [2, 1][i])));
  assert.equal(HT.data.OP3.K4022X.length, 0);
  for (const t of T) for (const z of HT.data.OP3[t.id]) assert.ok(z[0] > t.len && z[0] <= pcr.MAXLEN && (z[2] || z[4]), `${t.id} ${z[0]}`);
});

test('long products with a 3-prime-end mismatch: off with the legacy rule, none at zero extension probability', () => {
  assert.equal(HT.condition('S2554X').long3, true);
  assert.equal(HT.condition('S2554X', { offProbe: 1 }).long3, false);
  const run = (id, over, g = 2) => { const c = HT.condition(id, over); HT.seed(5); return Array.from({ length: 6 }, () => { const w = HT.well(g, c); return [w.F, w.H]; }); };
  for (const id of ['3321delA', 'S2554X', 'E2422X', 'S3296X']) assert.deepEqual(run(id, { nest: false, s3: 0, ext: 180 }), run(id, { nest: false, s3: 0, ext: 180, long3: false }), id);
  assert.deepEqual(run('S2554X', { s3: .5, ext: 180 }, 3), run('S2554X', { s3: .5, ext: 180, long3: false }, 3)); // no template, no product
  assert.deepEqual(run('K4022X', { s3: .5, ext: 180 }), run('K4022X', { s3: .5, ext: 180, long3: false }));
});

test('long products with a 3-prime-end mismatch: wild-type signal in variant wells rises with extension time and probability', () => {
  const H = (over, id = 'S2554X') => { const c = HT.condition(id, { nest: false, ...over }); HT.seed(21); let h = 0; for (let i = 0; i < 60; i++) h += HT.well(2, c).H[NC - 1]; return h / 60; };
  const base = H({ s3: .5, ext: 180, long3: false });
  assert.ok(H({ s3: .5, ext: 180 }) > base + .05);
  assert.ok(H({ s3: .5, ext: 180 }) > H({ s3: .1, ext: 180 }));
  assert.ok(Math.abs(H({ s3: .5, ext: 45 }) - H({ s3: .5, ext: 45, long3: false })) < .02, 'short extension blocks the 3,099 bp product');
  for (const id of ['3321delA', 'E2422X']) assert.equal(HT.trial(HT.condition(id, { s3: .5, ext: 180 }), 7).p, 1, `${id} nested`);
});

test('P0-1: HRNR contributes probe signal according to its real probe mismatches, per channel', () => {
  for (const t of T) {
    const hv = HT.data.HR[t.id];
    assert.ok(Math.exp(-.8 * hv.p[0]) < .05 && Math.exp(-.8 * hv.p[1]) < .05, 'real HRNR probe coefficients are small');
  }
  // With the real sequences the effect on calls is negligible; the hypothetical option still shifts HEX
  const base = HT.condition('S2554X', { hm: 0 }), hyp = HT.condition('S2554X', { hm: 0, hq: true });
  const m = c => { HT.seed(9); let h = 0; for (let i = 0; i < 100; i++) h += HT.well(2, c).H[NC - 1]; return h / 100; };
  assert.ok(m(hyp) > m(base) + .05);
});

test('P0-3: nested reagent contamination is dosed once per reaction and not double counted', () => {
  const mean = (c, n = 4000) => { HT.seed(4); let s = 0; for (let i = 0; i < n; i++) s += HT.well(3, c).lot; return s / n; };
  const single = mean(HT.condition('E2422X', { nest: false, re: 20, src: 2 })), nested = mean(HT.condition('E2422X', { nest: true, re: 20, src: 2 }));
  assert.ok(Math.abs(single - 20) < .5, `single ${single}`);
  assert.ok(Math.abs(nested - 40) < .8, `nested ${nested}`);
});

test('P0-4: a 3-prime-end primer-site SNP with no mismatch extension drops the affected allele', () => {
  const snp = SN.S2554X.v.find(z => z[0] === 'F' && z[3] === 0)[1];
  const c = HT.condition('S2554X', { snp, s3: 0, sp: 1 }); HT.seed(2);
  let asWT = 0; for (let i = 0; i < 100; i++) asWT += HT.endCall(HT.well(1, c)) === 0;
  assert.ok(asWT > 95, `het with SNP on the variant allele called WT in ${asWT}/100`);
  const o = HT.condition('S2554X', { snp, s3: 0, sp: 0 }); HT.seed(2);
  let asMut = 0; for (let i = 0; i < 100; i++) asMut += HT.endCall(HT.well(1, o)) === 2;
  assert.ok(asMut > 95, `het with SNP on the WT allele called Mut in ${asMut}/100`);
});

test('P0-6: Cq is baseline-corrected, needs a sustained crossing, and reports null when undetected', () => {
  const flat = Array(40).fill(.004);
  assert.equal(HT.cq(flat), null);
  const spike = flat.slice(); spike[20] = .2;          // single noisy point is not a crossing
  assert.equal(HT.cq(spike), null);
  const ramp = flat.map((v, i) => v + (i >= 20 ? .02 * (i - 19) : 0));
  const q = HT.cq(ramp); assert.ok(q > 21 && q < 22.01, `cq ${q}`);
  assert.ok(HT.cq(ramp, { threshold: .1 }) > q);      // threshold sensitivity is explicit
  const shifted = ramp.map(v => v + .02);             // a constant baseline offset does not move Cq
  assert.ok(Math.abs(HT.cq(shifted) - q) < 1e-9);
  const w = HT.plate(HT.condition('K4022X'), 7);
  const q0 = HT.cqWell(w[0]); assert.ok(q0.HEX !== null && (q0.FAM === null || q0.FAM > q0.HEX)); // WT: HEX first; FAM only by cross-reactivity
  assert.deepEqual(HT.cqWell(w[11]), { FAM: null, HEX: null });            // NTC
});

test('P0-7: exact binomial intervals; 190/200 is a 95% point estimate, not a 95% lower bound', () => {
  const ci = HT.clopperPearson(190, 200);
  assert.ok(Math.abs(ci.lower - .9100) < .001 && Math.abs(ci.upper - .9758) < .001, JSON.stringify(ci));
  assert.ok(ci.lower1 < .95);
  assert.ok(Math.abs(HT.clopperPearson(59, 59).lower1 - Math.pow(.05, 1 / 59)) < 1e-6);
  assert.ok(HT.clopperPearson(59, 59).lower1 > .95 && HT.clopperPearson(58, 58).lower1 < .95);
  assert.equal(HT.clopperPearson(0, 20).lower, 0); assert.equal(HT.clopperPearson(20, 20).upper, 1);
  assert.ok(Math.abs(HT.binomCdf(3, 10, .5) - 176 / 1024) < 1e-9);
  const scan = HT.accuracyScan(HT.condition('K4022X'), 99, { n: 60 });
  assert.equal(scan.length, 7);
  for (const d of scan) { assert.equal(d.p, Math.min(...d.byGenotype.map(z => z.p))); assert.ok(d.worst.lower <= d.p && d.p <= d.worst.upper); }
  const pt = HT.accuracyLimit(scan, .95, false), lb = HT.accuracyLimit(scan, .95, true);
  assert.ok(pt && (!lb || lb.ng >= pt.ng), 'the lower-bound criterion is never easier than the point estimate');
});

test('P0-8: carrier probability includes homozygotes and recruitment uses a binomial target', () => {
  const q = .0156;
  assert.ok(Math.abs(HT.carrierProb(q) - (2 * q * (1 - q) + q * q)) < 1e-12);
  assert.equal(HT.carrierProb(.5, 6), 1);
  const r = HT.recruit(10, HT.carrierProb(q), .8);
  assert.equal(r.expected, Math.ceil(10 / HT.carrierProb(q)));
  assert.ok(r.assured > r.expected);
  const tail = N => 1 - HT.binomCdf(9, N, HT.carrierProb(q));
  assert.ok(tail(r.assured) >= .8 && tail(r.assured - 1) < .8);
});

test('input validation and export', () => {
  assert.throws(() => HT.condition('nope'));
  assert.throws(() => HT.condition('K4022X', { ng: -1 }));
  assert.throws(() => HT.condition('K4022X', { T: NaN }));
  assert.throws(() => HT.condition('K4022X', { snp: 'rs0' }));
  assert.equal(HT.condition('K4022X').nest, false); // no nested design for this target
  const c = HT.condition('E2422X', { hit: .3 }), P = HT.plate(c, 42), rec = HT.plateRecord(P, c, 42);
  assert.equal(rec.engineVersion, HT.VERSION); assert.equal(rec.seed, 42); assert.equal(rec.wells.length, 96);
  assert.equal(rec.inputs.target, 'E2422X'); assert.equal(rec.inputs.hit, .3);
  assert.deepEqual(JSON.parse(JSON.stringify(rec)).wells[5].FAM, P[5].F);
  const csv = HT.curvesCsv(P).trim().split('\n');
  assert.equal(csv.length, 1 + 96 * NC); assert.equal(csv[0], 'well,genotype,call,cycle,FAM,HEX');
  // a record replays: same inputs and seed regenerate the same curves
  const { target, snp, ...over } = rec.inputs;
  assert.deepEqual(HT.plate(HT.condition(target, { ...over, ...(snp ? { snp } : {}) }), rec.seed).map(w => w.F), P.map(w => w.F));
});

test('versions agree across engine, package and parameter manifest', () => {
  assert.equal(require('../package.json').version, HT.VERSION);
  assert.equal(require('../docs/parameters.json').engineVersion, HT.VERSION);
});
