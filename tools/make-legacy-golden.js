// Regenerates tests/fixtures/legacy-golden.json from the pre-refactor index.html
// (commit f7db53a). Usage: git show f7db53a:index.html > /tmp/legacy.html
//                          node tools/make-legacy-golden.js /tmp/legacy.html
// The golden file pins the numerical behaviour of the original inline model so that
// the extracted engine can be shown to reproduce it exactly when the P0 corrections
// are switched off (offProbe: 1, hrProbe: false).
const fs = require('fs');
const src = fs.readFileSync(process.argv[2], 'utf8').split('\n');
const a = src.findIndex(l => l.startsWith('const T=['));
const b = src.findIndex(l => l.startsWith('const call='));
const body = src.slice(a, b + 1).filter(l => !l.startsWith('const cond=')).join('\n');
const legacy = new Function(body + '\nreturn {T,NE,SN,setup,well,call,seed:s=>{rnd=rng(s)}};')();
const scenarios = require('../tests/scenarios.js');
const out = {};
for (const [name, s] of Object.entries(scenarios)) {
  const t = legacy.T.find(x => x.id === s.target);
  const c = { ...scenarios.defaults(t, legacy.NE), ...s.over };
  if (s.snp) c.sv = legacy.SN[t.id].v.find(z => z[1] === s.snp);
  legacy.seed(s.seed || 7);
  const wells = [];
  for (let i = 0; i < 8; i++) { const w = legacy.well(i % 4, legacy.setup(c)); wells.push({ g: w.g, F: w.F, H: w.H, sim: w.sim, cont: w.cont, lot: w.lot, hz: w.hz }); }
  out[name] = wells;
}
fs.writeFileSync(__dirname + '/../tests/fixtures/legacy-golden.json', JSON.stringify(out));
console.log(Object.keys(out).length, 'scenarios written');
