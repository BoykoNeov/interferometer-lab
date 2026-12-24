// Browser test of index.html: every experiment and preset, share links,
// save/load, report and guided tour. Needs Playwright with Chromium.
// Run: node tests/browser.js
"use strict";
const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const { pathToFileURL } = require("node:url");
const { chromium } = require("playwright");

const URL_ = pathToFileURL(path.resolve(process.argv[2] || path.join(__dirname, "../index.html"))).href;
const EXPERIMENTS = 13;
const PARALLEL = 3;
let browser;

async function open(hash = "") {
  const context = await browser.newContext({ viewport: { width: 1280, height: 900 }, acceptDownloads: true });
  const page = await context.newPage();
  page.setDefaultTimeout(30000);
  page.problems = [];
  page.on("pageerror", e => page.problems.push(`uncaught ${e.message}`));
  page.on("console", m => m.type() === "error" && page.problems.push(`console: ${m.text()}`));
  await page.goto(URL_ + hash);
  await settled(page, 0);
  return page;
}
// A request newer than `since` has been simulated and drawn.
const settled = (page, since) => page.waitForFunction(
  n => Engine.id > n && !Engine.inflight && !Engine.queued, since);
async function act(page, action) {
  const since = await page.evaluate(() => Engine.id);
  await action();
  await settled(page, since);
}

// The current experiment shows numbers and figures, without errors.
async function healthy(page, where) {
  const bad = await page.evaluate(() => {
    const out = [], notice = document.getElementById("notice");
    if (!notice.hidden) out.push(notice.textContent);
    if (!cur.last) out.push("no result");
    if (!document.querySelector("#stats .stat")) out.push("no statistics");
    for (const id of ["stats", "kv", "explain"]) {
      const hit = document.getElementById(id).textContent.match(/.{0,30}\b(NaN|undefined|Infinity|null)\b/);
      if (hit) out.push(`${id} shows "${hit[0]}"`);
    }
    for (const dd of document.querySelectorAll("#stats dd"))
      if (!dd.firstChild.textContent.trim()) out.push(`empty statistic "${dd.previousSibling.textContent}"`);
    let drawnPlots = 0;
    for (const [id, p] of Object.entries(plots)) {
      if (!p.host.checkVisibility()) continue; // in a closed group
      if (!p.box) { out.push(`figure ${id} was not drawn`); continue; }
      drawnPlots++;
      // Inside the axes, some pixels must differ from background and grid.
      const { l, t, w, h } = p.box, k = p.dpr, empty = ["11,13,17", "38,43,52"];
      const d = p.base.getContext("2d").getImageData(l * k + 2, t * k + 2, w * k - 4, h * k - 4).data;
      let ink = 0;
      for (let i = 0; i < d.length; i += 4) if (!empty.includes(`${d[i]},${d[i + 1]},${d[i + 2]}`)) ink++;
      if (ink < 20) out.push(`figure ${id} is blank`);
    }
    if (!drawnPlots) out.push("no figures");
    return out;
  });
  assert.deepEqual([...bad, ...page.problems], [], where);
}

const results = page => page.evaluate(() => ({ scenario: collect(), stats: document.getElementById("stats").textContent }));
const toast = (page, text) => page.waitForFunction(
  t => !document.getElementById("toast").hidden && document.getElementById("toast").textContent.includes(t), text);
async function download(page, button) {
  const [d] = await Promise.all([page.waitForEvent("download"), page.click(button)]);
  return { name: d.suggestedFilename(), text: fs.readFileSync(await d.path(), "utf8") };
}

async function experiment(id) {
  const page = await open();
  await act(page, () => page.click(`#tab-${id}`));
  assert.equal(await page.getAttribute(`#tab-${id}`, "aria-selected"), "true");
  await healthy(page, `${id}: defaults`);

  const presets = page.locator("#controls .presets button");
  const n = await presets.count();
  assert.ok(n > 0, `${id} has no presets`);
  for (let i = 0; i < n; i++) {
    const label = await presets.nth(i).textContent();
    await act(page, () => presets.nth(i).click());
    assert.equal(await presets.nth(i).getAttribute("aria-pressed"), "true", `${id}: ${label} is not marked as chosen`);
    await healthy(page, `${id}: ${label}`);
  }

  // Every control at each end of its range, or at every option.
  const extremes = await page.evaluate(() => Object.values(cur.defs).filter(c => !c.display).flatMap(c =>
    (c.options ? c.options.map(o => o[0]) : c.toggle ? [0, 1] : [c.min, c.max]).map(v => [c.key, v])));
  for (const [key, value] of extremes) {
    await act(page, () => page.evaluate(([k, v]) => { resetModule(cur); setValue(cur, k, v); schedule(0); }, [key, value]));
    await healthy(page, `${id}: ${key} = ${value}`);
  }

  // A slider moved by keyboard updates the simulation.
  await act(page, () => page.click("#controls .asidehead button"));
  await page.evaluate(() => { for (const d of document.querySelectorAll("#controls details")) d.open = true; });
  const slider = page.locator("#controls input[type=range]").first(), before = await slider.inputValue();
  await act(page, () => slider.press("ArrowRight"));
  assert.notEqual(await slider.inputValue(), before, `${id}: the slider moves`);
  await healthy(page, `${id}: slider`);
  await page.context().close();
  return `${n} presets, ${extremes.length} control extremes`;
}

// Settings changed in every experiment survive a link and a saved file.
async function sharing() {
  const page = await open();
  await page.evaluate(() => {
    for (const m of MODULES) for (const c of Object.values(m.defs)) {
      if (m.id === "radio" && !["sky", "sep", "hours", "iter", "phase", "scamp"].includes(c.key)) continue;
      const other = c.toggle ? 1 - c.val : c.options ? c.options.find(o => o[0] !== c.val)[0]
        : c.min + Math.round(0.4 * (c.max - c.min) / c.step) * c.step;
      setValue(m, c.key, other);
    }
  });
  await act(page, () => page.click("#tab-ligo"));
  await healthy(page, "sharing: changed settings");
  const want = await results(page);

  // Catch the link at the clipboard, which headless browsers may block.
  await page.evaluate(() => Object.defineProperty(navigator, "clipboard",
    { value: { writeText: async t => { window.copied = t; } } }));
  await page.click("#btn-share");
  await toast(page, "Link copied");
  const link = await page.evaluate(() => window.copied);
  const linked = await open(new URL(link).hash);
  assert.deepEqual(await results(linked), want, "opening the link restores everything");
  await healthy(linked, "sharing: opened link");
  await linked.context().close();

  const saved = await download(page, "#btn-save");
  const loaded = await open();
  await act(loaded, () => loaded.setInputFiles("#file-load",
    { name: saved.name, mimeType: "application/json", buffer: Buffer.from(saved.text) }));
  await toast(loaded, "Settings loaded");
  assert.deepEqual(await results(loaded), want, "loading the file restores everything");
  await healthy(loaded, "sharing: loaded file");

  const report = await download(loaded, "#btn-report");
  assert.equal(report.name, "ligo-report.md");
  assert.match(report.text, /## Results[\s\S]*## Settings[\s\S]*## Restore/);
  assert.ok(report.text.includes(new URL(link).hash), "the report contains the link");
  await loaded.context().close();
  await page.context().close();
  return "link, file and report";
}

async function badLinks() {
  const broken = await open("#not-a-scenario");
  await toast(broken, "could not be read");
  await healthy(broken, "broken link");
  await broken.context().close();
  // Out-of-range values, wrong types and unknown names must be harmless.
  const sc = { v: 1, tab: "nonsense", array: 99, sky: "x", R: { hours: 1e9, iter: -5, extra: 1 }, L: null };
  const odd = await open("#" + Buffer.from(JSON.stringify(sc)).toString("base64url"));
  await healthy(odd, "link with invalid values");
  const s = await odd.evaluate(() => ({ tab: cur.id, array: M.radio.s.array, hours: M.radio.s.hours, iter: M.radio.s.iter }));
  assert.deepEqual(s, { tab: "radio", array: 2, hours: 12, iter: 0 });
  await odd.context().close();
  return "handled";
}

async function tour() {
  const page = await open();
  const steps = await page.evaluate(() => TOUR.length);
  for (let i = 0; i < steps; i++) {
    await act(page, () => i ? page.click("#coach button:last-child") : page.click("#btn-tour"));
    assert.match(await page.textContent("#coach"), new RegExp(`${i + 1} of ${steps}`));
    await healthy(page, `tour step ${i + 1}`);
  }
  await page.click("#coach button:last-child");
  assert.ok(await page.isHidden("#coach"), "the tour closes");
  await page.context().close();
  return `${steps} steps`;
}

async function main() {
  browser = await chromium.launch();
  const page = await open();
  assert.ok(await page.evaluate(() => !!Engine.worker), "the WASM core runs in a worker");
  const ids = await page.evaluate(() => MODULES.map(m => m.id));
  assert.equal(ids.length, EXPERIMENTS);
  await page.context().close();

  const jobs = [["sharing", sharing], ["bad links", badLinks], ["guided tour", tour], ...ids.map(id => [id, () => experiment(id)])];
  let failed = 0;
  await Promise.all(Array.from({ length: PARALLEL }, async () => {
    for (let job; (job = jobs.shift());) {
      const [name, run] = job, t = Date.now();
      try { console.log(`ok    ${name}: ${await run()} (${((Date.now() - t) / 1000).toFixed(1)} s)`); }
      catch (e) { failed++; console.log(`FAIL  ${name}: ${e.message}`); }
    }
  }));
  await browser.close();
  console.log(failed ? `${failed} failed` : "all passed");
  process.exitCode = failed ? 1 : 0;
}
main().catch(e => { console.error(e); process.exit(1); });
