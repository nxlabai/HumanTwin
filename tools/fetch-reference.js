// Downloads the reference sequences and database metadata that the tables in src/data.js
// are based on, and writes them to data/reference/ with a manifest (source URL, time,
// Ensembl release, length, SHA-256). Run by .github/workflows/fetch-reference.yml or
// locally: node tools/fetch-reference.js   (Node 18 or later, needs internet access)
const fs = require('fs'), path = require('path'), crypto = require('crypto');
const BASE = 'https://rest.ensembl.org', OUT = path.join(__dirname, '..', 'data', 'reference');
const REGIONS = {
  FLG: '1:152300000..152327500:1',   // FLG with flanks, forward strand, GRCh38
  HRNR: '1:152212076..152224193:1',  // HRNR region used for the HR table
};
const get = async (p) => {
  for (let i = 0; ; i++) {
    const r = await fetch(BASE + p, { headers: { 'Content-Type': 'application/json', Accept: 'application/json' } });
    if (r.ok) return r.json();
    if (i >= 4) throw new Error(`${p}: HTTP ${r.status}`);
    await new Promise(z => setTimeout(z, 2000 * (i + 1)));
  }
};
(async () => {
  fs.mkdirSync(OUT, { recursive: true });
  const manifest = { fetchedAt: new Date().toISOString(), source: BASE, assembly: 'GRCh38', files: {} };
  manifest.ensembl = { data: await get('/info/data'), software: await get('/info/software'), rest: await get('/info/rest') };
  manifest.assemblyInfo = await get('/info/assembly/homo_sapiens').then(a => ({ assembly_name: a.assembly_name, assembly_accession: a.assembly_accession, assembly_date: a.assembly_date, genebuild_last_geneset_update: a.genebuild_last_geneset_update }));
  for (const [name, region] of Object.entries(REGIONS)) {
    const q = `/sequence/region/human/${region}?coord_system_version=GRCh38`, j = await get(q);
    if (!/^[ACGTN]+$/.test(j.seq)) throw new Error(name + ': unexpected characters in sequence');
    const file = `${name}_GRCh38.fa`, body = `>${j.id}\n${j.seq.match(/.{1,70}/g).join('\n')}\n`;
    fs.writeFileSync(path.join(OUT, file), body);
    manifest.files[file] = { url: BASE + q, id: j.id, length: j.seq.length, sha256_sequence: crypto.createHash('sha256').update(j.seq).digest('hex') };
  }
  for (const sym of ['FLG', 'HRNR']) {
    const g = await get(`/lookup/symbol/homo_sapiens/${sym}?expand=1`), file = `${sym}_gene.json`;
    const slim = { id: g.id, version: g.version, display_name: g.display_name, seq_region_name: g.seq_region_name, start: g.start, end: g.end, strand: g.strand, assembly_name: g.assembly_name, canonical_transcript: g.canonical_transcript,
      transcripts: (g.Transcript || []).map(t => ({ id: t.id, version: t.version, is_canonical: t.is_canonical, biotype: t.biotype, start: t.start, end: t.end, protein: t.Translation && { id: t.Translation.id, version: t.Translation.version, length: t.Translation.length, start: t.Translation.start, end: t.Translation.end }, exons: (t.Exon || []).map(e => ({ id: e.id, version: e.version, start: e.start, end: e.end })) })) };
    fs.writeFileSync(path.join(OUT, file), JSON.stringify(slim, null, 1) + '\n');
    manifest.files[file] = { url: `${BASE}/lookup/symbol/homo_sapiens/${sym}?expand=1` };
  }
  fs.writeFileSync(path.join(OUT, 'MANIFEST.json'), JSON.stringify(manifest, null, 1) + '\n');
  console.log(JSON.stringify(manifest.files, null, 1));
})().catch(e => { console.error(e); process.exit(1); });
