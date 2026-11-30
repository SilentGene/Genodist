// SPDX-License-Identifier: AGPL-3.0-or-later
// End-to-end test of the web tool in headless Chromium (Playwright).
// usage: node e2e.mjs <outdir> <analyses: ani,aai,pocp> <program: diamond|blast> <fasta files...>
// Serves web_tool/ on localhost, loads the files, runs, and writes every result file to <outdir>.
import fs from "fs";
import http from "http";
import path from "path";
import { fileURLToPath } from "url";

const { chromium } = await import(process.env.PLAYWRIGHT_CORE || "playwright-core");
const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "..");
const [outdir, analyses, program, ...files] = process.argv.slice(2);
const types = { ".html": "text/html", ".js": "text/javascript", ".css": "text/css", ".json": "application/json", ".py": "text/plain" };
const server = http.createServer((req, res) => {
  const f = path.join(root, decodeURIComponent(req.url.split("?")[0]));
  if (!f.startsWith(root) || !fs.existsSync(f) || fs.statSync(f).isDirectory()) { res.writeHead(404); return res.end(); }
  res.writeHead(200, { "Content-Type": types[path.extname(f)] || "application/octet-stream" });
  fs.createReadStream(f).pipe(res);
});
await new Promise((resolve) => server.listen(0, "127.0.0.1", resolve));
const port = server.address().port;

const browser = await chromium.launch(process.env.CHROMIUM ? { executablePath: process.env.CHROMIUM } : {});
const page = await browser.newPage({ viewport: { width: 1100, height: 900 } });
page.on("pageerror", (e) => console.log("pageerror:", e.message));
await page.goto(`http://127.0.0.1:${port}/index.html`);
await page.waitForFunction(() => document.getElementById("status").textContent.startsWith("Ready"), null, { timeout: 120000 });
await page.setInputFiles("#files", files);
await page.waitForFunction((n) => window.genodist.genomes.length === n, files.length, { timeout: 120000 });
for (const a of ["ani", "aai", "pocp"]) {
  const el = page.locator(`#do-${a}`);
  if (!(await el.isDisabled())) await el.setChecked(analyses.split(",").includes(a));
}
await page.selectOption("#program", program);
const t0 = Date.now();
await page.click("#run");
await page.waitForFunction(() => window.genodist.done || window.genodist.error, null, { timeout: 3600000 });
const secs = (Date.now() - t0) / 1000;
const { error, results } = await page.evaluate(() => ({ error: window.genodist.error, results: window.genodist.results }));
if (error) { console.log("ERROR:", error); process.exitCode = 1; }
fs.mkdirSync(outdir, { recursive: true });
for (const rep of Object.values(results)) for (const [name, text] of Object.entries(rep.files)) fs.writeFileSync(path.join(outdir, name), text);
await page.screenshot({ path: path.join(outdir, "page.png"), fullPage: true });
console.log(`${files.length} files, ${analyses} (${program}): ${secs.toFixed(1)} s; results: ${Object.keys(results).join(", ")}`);
await browser.close();
server.close();
