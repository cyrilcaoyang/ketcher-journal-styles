// Opens .ket files in the real Ketcher and saves a screenshot of each, to see how they look in the editor.
//
//   node tools/open_in_ketcher.mjs <playwright folder> <Ketcher standalone folder> <output folder> <settings.json or -> file.ket …
//
// Ketcher standalone: the zip on https://github.com/epam/ketcher/releases (the folder with index.html).
// Settings: `kjs ketcher-settings acs > settings.json`. CHROMIUM=/path/to/chromium uses an installed browser.
import { createRequire } from 'module'; import fs from 'fs'; import http from 'http'; import path from 'path';
const [pw, app, out, settings, ...files] = process.argv.slice(2);
if (!files.length) { console.error('usage: open_in_ketcher.mjs <playwright> <ketcher> <out> <settings.json|-> file.ket …'); process.exit(2); }
const { chromium } = createRequire(import.meta.url)(path.resolve(pw));
const mime = { '.html': 'text/html', '.js': 'text/javascript', '.css': 'text/css', '.wasm': 'application/wasm', '.json': 'application/json', '.svg': 'image/svg+xml' };
const root = path.resolve(app); fs.mkdirSync(out, { recursive: true });
const server = http.createServer((q, r) => {
  const p = path.join(root, path.normalize(decodeURIComponent(q.url.split('?')[0])));
  fs.readFile(p, (e, d) => { r.writeHead(e ? 404 : 200, { 'content-type': mime[path.extname(p)] || 'application/octet-stream' }); r.end(e ? '' : d); });
}).listen(0, '127.0.0.1');
await new Promise(r => server.on('listening', r));
const b = await chromium.launch({ executablePath: process.env.CHROMIUM || undefined });
let bad = 0;
for (const f of files) {
  const p = await b.newPage({ viewport: { width: 1700, height: 900 } });
  await p.goto(`http://127.0.0.1:${server.address().port}/index.html`);
  await p.waitForFunction(() => window.ketcher?.setMolecule, { timeout: 60000 }); await p.waitForTimeout(2000);
  if (settings !== '-') await p.evaluate(o => window.ketcher.editor.setOptions(o), fs.readFileSync(settings, 'utf8'));
  const r = await p.evaluate(async t => {
    try {
      await window.ketcher.setMolecule(t); await new Promise(r => setTimeout(r, 2000));
      const n = {}; for (const x of JSON.parse(await window.ketcher.getKet()).root.nodes) { const k = x.type || 'molecule'; n[k] = (n[k] || 0) + 1; }
      return { ok: Object.keys(n).length > 0, objects: n };
    } catch (e) { return { ok: false, error: String(e) }; }
  }, fs.readFileSync(f, 'utf8'));
  bad += !r.ok; console.log(path.basename(f), JSON.stringify(r));
  await p.screenshot({ path: path.join(out, path.basename(f) + '.png') }); await p.close();
}
await b.close(); server.close(); process.exit(bad ? 1 : 0);
