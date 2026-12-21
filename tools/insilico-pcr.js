// In-silico PCR of the inner primer pairs on the downloaded GRCh38 reference
// (data/reference/FLG_GRCh38.fa) and comparison with the tables in src/data.js.
// Usage: node tools/insilico-pcr.js          (prints a report)
//        node tools/insilico-pcr.js --op3   (prints table OP3 of src/data.js)
//        require('./tools/insilico-pcr.js')  (check() returns the same data)
const fs = require('fs'), path = require('path');
const D = require('../src/data.js');
const REF = path.join(__dirname, '..', 'data', 'reference');
const fasta = f => { const l = fs.readFileSync(path.join(REF, f), 'utf8').split('\n'), m = l[0].trim().match(/:(\d+):(\d+):1$/); return { start: m ? +m[1] : null, seq: l.slice(1).join('') }; };
const rc = s => [...s].reverse().map(b => ({ A: 'T', T: 'A', G: 'C', C: 'G' })[b] || b).join('');
const mm = (a, b) => { let m = 0; for (let i = 0; i < a.length; i++) m += a[i] !== b[i]; return m; };
const scan = (seq, q, max) => { const r = []; for (let i = 0; i + q.length <= seq.length; i++) { const m = mm(seq.substr(i, q.length), q); if (m <= max) r.push({ i, m }); } return r; };
// Binding sites of a primer on the forward strand. left = primer as given (3' end is its last
// base); right = reverse complement (3' end is the first base of the site). e3 = 3'-end mismatch.
const sites = (seq, q, max, left) => { const p = left ? q : rc(q); return scan(seq, p, max).map(z => ({ ...z, e3: left ? seq[z.i + q.length - 1] !== q.at(-1) : seq[z.i] !== p[0] })); };
const MAXLEN = 4000, MAXMM = 5;
function check(ref = fasta('FLG_GRCh38.fa')) {
  const out = {};
  for (const t of D.T) {
    // every FLG primer pair has F on the forward strand of GRCh38 (the gene is on the reverse strand)
    const F = sites(ref.seq, t.F, MAXMM, true), R = sites(ref.seq, t.R, MAXMM, false), pq = t.strand === '+' ? t.wt : rc(t.wt), P = scan(ref.seq, pq, 4);
    const tf = F.filter(f => f.m === 0), tr = R.filter(r => r.m === 0), amp = [];
    for (const f of tf) for (const r of tr) if (r.i + t.R.length - f.i === t.len) amp.push(f);
    const a = amp[0], products = [];
    for (const f of F) for (const r of R) {
      const len = r.i + t.R.length - f.i; if (len <= t.len || len > MAXLEN) continue;
      products.push({ len, start: ref.start + f.i, mmF: f.m, mmR: r.m, sum: f.m + r.m, e3F: f.e3, e3R: r.e3, end3: f.e3 || r.e3, spansTarget: !!a && f.i <= a.i && r.i + t.R.length >= a.i + t.len,
        probeSites: P.filter(p => p.i >= f.i && p.i + pq.length <= r.i + t.R.length).map(p => ({ offset: p.i - f.i, mm: p.m, target: !!a && p.i === a.i + t.p })) });
    }
    products.sort((x, y) => x.len - y.len || x.sum - y.sum);
    out[t.id] = { perfectAmplicons: amp.length, amplicon: a && { start: ref.start + a.i, end: ref.start + a.i + t.len - 1, variant: ref.start + a.i + t.v, probeOffset: (P.find(p => p.m === 0 && p.i > a.i && p.i < a.i + t.len) || {}).i - a.i }, products };
  }
  return out;
}
// Longer products in which at least one primer has a 3'-end mismatch (table OP3 of src/data.js).
// Row: [length, F internal mismatches, F 3'-end mismatch, R internal, R 3'-end, contains the
// target's own probe site, mismatches of the paralogous wild-type probe sites inside].
function long3(ref = fasta('FLG_GRCh38.fa')) {
  return Object.fromEntries(Object.entries(check(ref)).map(([id, z]) => [id, z.products.filter(p => p.end3).map(p =>
    [p.len, p.mmF - p.e3F, +p.e3F, p.mmR - p.e3R, +p.e3R, +p.probeSites.some(s => s.target), p.probeSites.filter(s => !s.target).map(s => s.mm)])]));
}
module.exports = { check, long3, fasta, scan, sites, rc, mm, MAXLEN, MAXMM };
if (require.main === module && process.argv.includes('--op3')) process.stdout.write(JSON.stringify(long3()));
else if (require.main === module) {
  const r = check();
  for (const [id, z] of Object.entries(r)) {
    const t = D.T.find(x => x.id === id), a = z.amplicon;
    console.log(`\n${id}: amplicon chr1:${a.start}-${a.end} (${t.len} bp), variant at ${a.variant} (table ${t.pos}), probe offset ${a.probeOffset} (table ${t.p})`);
    console.log('  products without a 3\'-end mismatch (table: ' + JSON.stringify(t.off) + ')');
    for (const p of z.products.filter(p => !p.end3)) console.log(`    ${p.len} bp, mismatches ${p.mmF}+${p.mmR}, ${p.spansTarget ? 'spans target' : 'no target'}, probe sites (mismatches) ${p.probeSites.filter(s => s.mm <= 1).map(s => s.mm + (s.target ? 't' : '')).join(' ')}`);
    console.log('  products with a 3\'-end mismatch and at most 2 mismatches in total (full list: table OP3)');
    for (const p of z.products.filter(p => p.end3 && p.sum <= 2)) console.log(`    ${p.len} bp, mismatches ${p.mmF}+${p.mmR}, ${p.spansTarget ? 'spans target' : 'no target'}, probe sites (mismatches) ${p.probeSites.filter(s => s.mm <= 1).map(s => s.mm + (s.target ? 't' : '')).join(' ')}`);
  }
}
