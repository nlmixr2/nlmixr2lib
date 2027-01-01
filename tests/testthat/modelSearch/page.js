// The page wiring of pkgdown/assets/model-search.js (`init`), driven through a
// stand-in for the handful of DOM calls it makes, against the fixture index.
// Run by test-modelSearchIndex.R:
//   node page.js <model-search.js> <model-search directory of a built site>
"use strict";
const assert = require("assert");
const fs = require("fs");
const path = require("path");

const dir = process.argv[3];

function element() {
  const listeners = {};
  return {
    value: "",
    textContent: "",
    innerHTML: "",
    hidden: false,
    focused: false,
    addEventListener(type, fn) { listeners[type] = fn; },
    fire(type, event) { return listeners[type](event || {}); },
    focus() { this.focused = true; },
  };
}

function page(search) {
  const ids = {};
  ["q", "cat", "from", "to", "count", "suggest", "more"].forEach((id) => {
    ids["model-search-" + id] = element();
  });
  ids["model-search-cat"].value = "specificDrugs";
  const tbody = element();
  const state = { url: "http://example.org/articles/model-search.html" + search };
  global.window = {
    location: { get href() { return state.url; }, get search() { return new URL(state.url).search; } },
    history: { replaceState(a, b, url) { state.url = String(url); } },
  };
  const doc = {
    getElementById: (id) => ids[id],
    querySelector: (sel) => {
      assert.strictEqual(sel, "#model-search-results tbody");
      return tbody;
    },
  };
  const el = (id) => ids["model-search-" + id];
  return { doc, el, tbody, state };
}

const fromDisk = (url) => new Promise((resolve, reject) => {
  const file = url.replace(/^base\//, "").replace(/\?.*$/, "");
  fs.readFile(path.join(dir, file), "utf8", (err, text) => (err ? reject(err) : resolve(JSON.parse(text))));
});
const settle = () => new Promise((resolve) => setTimeout(resolve, 250));
const chipClick = (i) => ({ target: { closest: () => ({ getAttribute: () => String(i) }) } });

async function main() {
  const MS = require(path.resolve(process.argv[2]));

  /* A shared link restores the query, group and years, then searches */
  let p = page("?q=drugone+clearance&group=all&from=2019");
  const requested = [];
  await MS.init(p.doc, "base/", (url, options) => {
    requested.push([url, options]);
    return fromDisk(url);
  });
  assert.strictEqual(p.el("q").value, "drugone clearance");
  assert.strictEqual(p.el("cat").value, "");
  assert.strictEqual(p.el("from").value, "2019");
  // The index is revalidated on every visit; each shard is addressed by the
  // build it belongs to.
  assert.deepStrictEqual(requested[0], ["base/index.json", { cache: "no-cache" }]);
  const id = JSON.parse(fs.readFileSync(path.join(dir, "index.json"), "utf8")).id;
  assert.deepStrictEqual(requested.slice(1).map((r) => r[0]).sort(), [
    "base/text-1.json?v=" + id,
    "base/text-2.json?v=" + id,
  ]);
  // "clearance" is nowhere in the record's own text, so nothing matches, and
  // the page offers the parameter the word names.
  assert.strictEqual(p.el("count").textContent, "0 of 3 entries match.");
  assert.strictEqual(p.tbody.innerHTML, "");
  assert.strictEqual(p.el("suggest").hidden, false);
  assert.ok(p.el("suggest").innerHTML.includes('data-i="0"'));
  assert.ok(p.el("suggest").innerHTML.includes("Parameter: cl"));
  assert.ok(p.el("q").focused);

  /* Choosing the suggestion rewrites the word as a concept term */
  p.el("suggest").fire("click", chipClick(0));
  assert.strictEqual(p.el("q").value, "drugone param:cl");
  assert.strictEqual(p.el("count").textContent, "1 of 3 entries match.");
  assert.ok(p.tbody.innerHTML.includes('<a href="Able_2020_drugone.html">'));
  assert.ok(p.tbody.innerHTML.includes('<div class="ms-facets">Parameter: cl</div>'));
  assert.strictEqual(p.el("suggest").hidden, true);
  assert.strictEqual(new URL(p.state.url).searchParams.get("q"), "drugone param:cl");
  assert.strictEqual(new URL(p.state.url).searchParams.get("group"), "all");
  // A click on a chip that is no longer offered does nothing.
  p.el("suggest").fire("click", chipClick(5));
  assert.strictEqual(p.el("q").value, "drugone param:cl");
  p.el("suggest").fire("click", { target: { closest: () => null } });
  assert.strictEqual(p.el("q").value, "drugone param:cl");

  /* Typing searches after a pause and keeps the address in step */
  p.el("q").value = "cov:zzz";
  p.el("q").fire("input");
  await settle();
  assert.strictEqual(p.el("count").textContent, '0 of 3 entries match. No covariate is named "zzz".');
  p.el("q").value = "";
  p.el("cat").value = "specificDrugs";
  p.el("from").value = "";
  p.el("cat").fire("change");
  await settle();
  assert.strictEqual(p.el("count").textContent, "2 of 3 entries match.");
  assert.strictEqual(new URL(p.state.url).search, "");
  assert.strictEqual(p.el("more").hidden, true);

  /* Until the text arrives, the count says a free-text search is incomplete */
  p = page("?q=zed");
  let release;
  const held = new Promise((resolve) => { release = resolve; });
  const loading = MS.init(p.doc, "base/", (url) => (url.includes("text-") ? held.then(() => fromDisk(url)) : fromDisk(url)));
  await settle();
  assert.strictEqual(
    p.el("count").textContent,
    "0 of 3 entries match. Citations and full descriptions are still loading; more may match."
  );
  release();
  await loading;
  assert.strictEqual(p.el("count").textContent, "1 of 3 entries match.");

  /* Failures are shown, not left as an empty table */
  p = page("");
  await MS.init(p.doc, "base/", () => Promise.reject(new Error("index.json: HTTP 404")));
  assert.strictEqual(p.el("count").textContent, "The search index could not be loaded (index.json: HTTP 404).");

  p = page("");
  await MS.init(p.doc, "base/", (url) => (url.includes("text-2") ? Promise.reject(new Error("HTTP 500")) : fromDisk(url)));
  assert.strictEqual(
    p.el("count").textContent,
    "2 of 3 entries match. The search index could not be loaded (HTTP 500)."
  );

  // A shard of another build is refused and reported.
  p = page("");
  await MS.init(p.doc, "base/", (url) => fromDisk(url).then((d) => (url.includes("text-1") ? Object.assign(d, { id: "x" }) : d)));
  assert.ok(p.el("count").textContent.includes("from another build of the index; reload the page"));

  console.log("model-search.js page wiring: all checks passed");
}

main().catch((e) => {
  console.error(e);
  process.exit(1);
});
