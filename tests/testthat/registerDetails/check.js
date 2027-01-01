// Known-answer checks of pkgdown/assets/register-details.js against the detail
// files of the fixture register in test-registerDetails.R:
//   node check.js <register-details.js> <register/covariates directory>
"use strict";
const assert = require("assert");
const fs = require("fs");
const path = require("path");

const RD = require(path.resolve(process.argv[2]));
const dir = process.argv[3];
const read = (file) => JSON.parse(fs.readFileSync(path.join(dir, file), "utf8"));

/* Rendering */
assert.strictEqual(RD.inline("Use `WT` & <b> `a_b`"), "Use <code>WT</code> &amp; &lt;b&gt; <code>a_b</code>");
assert.strictEqual(RD.inline("an unpaired ` tick"), "an unpaired ` tick");
assert.strictEqual(RD.inline(""), "");

assert.strictEqual(
  RD.renderDetail(read("WT.json")),
  "<p><strong>Notes.</strong> Use <code>WT</code> &amp; 70 kg.</p>" +
    "<p><strong>Source aliases</strong></p><ul>" +
    "<li><code>WEIG</code> -- Wang 2012 &lt;abbr&gt;.</li><li><code>BW</code> -- many.</li></ul>" +
    '<p><strong>Example models</strong> (2): <a href="Able_2020_drugone.html"><code>Able_2020_drugone</code></a>, ' +
    "<code>Gone_1999_x</code></p>"
);
// An entry with nothing more to say says so, rather than opening empty.
assert.strictEqual(
  RD.renderDetail(read("SEXF.json")),
  "<p>No notes, source aliases or example models are recorded for this entry.</p>"
);
assert.strictEqual(
  RD.renderDetail({ names: ["X"], models: [{ n: 'a"b', v: 'c"d' }] }),
  '<p><strong>Example models</strong> (1): <a href="c&quot;d.html"><code>a&quot;b</code></a></p>'
);
assert.throws(() => RD.renderDetail(null), /malformed/);
assert.throws(() => RD.renderDetail({ notes: "x" }), /malformed/);

assert.strictEqual(
  RD.renderFailure("WT", "HTTP 404", "https://example.org/covariates/"),
  '<p class="text-danger">The detail of this entry could not be loaded (HTTP 404). ' +
    'The entry is in <a href="https://example.org/covariates/WT.yaml">WT.yaml</a>.</p>'
);
assert.strictEqual(
  RD.renderFailure("WT", "<x>", ""),
  '<p class="text-danger">The detail of this entry could not be loaded (&lt;x&gt;).</p>'
);

/* A stand-in for the DOM calls the wiring makes */
function node(tagName, id) {
  const listeners = {};
  const attrs = {};
  const n = {
    tagName,
    id: id || "",
    children: [],
    parentNode: null,
    hidden: false,
    innerHTML: "",
    textContent: "",
    addEventListener(type, fn) { listeners[type] = fn; },
    click() { return listeners.click(); },
    setAttribute(k, v) { attrs[k] = v; },
    getAttribute(k) { return attrs[k]; },
    appendChild(c) { return n.insertBefore(c, null); },
    insertBefore(c, before) {
      c.parentNode = n;
      const at = before ? n.children.indexOf(before) : n.children.length;
      n.children.splice(at, 0, c);
      return c;
    },
    get nextElementSibling() {
      const sibs = n.parentNode.children;
      return sibs[sibs.indexOf(n) + 1] || null;
    },
  };
  return n;
}
const tags = (n) => n.children.map((c) => c.tagName + (c.className ? "." + c.className.split(" ").pop() : ""));
const build = (shape) => {
  const main = node("MAIN");
  const made = shape.map(([tag, id]) => main.appendChild(node(tag, id)));
  return { main, made };
};
const doc = (main, sections) => ({
  createElement: (tag) => node(tag.toUpperCase()),
  querySelectorAll: (sel) => {
    assert.strictEqual(sel, '[id^="cov-"]');
    return sections;
  },
});
const fromDisk = (url) => new Promise((resolve, reject) => {
  fs.readFile(path.join(dir, url.replace(/^base\//, "")), "utf8", (err, text) => (err ? reject(new Error("HTTP 404")) : resolve(JSON.parse(text))));
});
const opts = (extra) => Object.assign({ prefix: "cov-", base: "base/", source: "https://example.org/", fetchJson: fromDisk }, extra);

async function main() {
  /* pandoc's layout: the id is on the element that wraps the entry */
  let section = node("DIV", "cov-WT");
  section.appendChild(node("H3"));
  section.appendChild(node("UL"));
  let page = doc(null, [section]);
  let res = RD.init(page, opts());
  assert.strictEqual(res.count, 1);
  await res.opened;
  assert.deepStrictEqual(tags(section), ["H3", "UL", "BUTTON.register-more", "DIV.register-detail"]);
  const [, , button, panel] = section.children;
  assert.strictEqual(button.textContent, RD.LABEL);
  assert.strictEqual(button.getAttribute("aria-expanded"), "false");
  assert.strictEqual(panel.hidden, true);
  assert.strictEqual(panel.innerHTML, "");

  // Opening fetches the entry's own file; closing and reopening do not refetch.
  let fetched = 0;
  section = node("DIV", "cov-WT");
  page = doc(null, [section]);
  RD.init(page, opts({ fetchJson: (url) => { fetched++; assert.strictEqual(url, "base/WT.json"); return fromDisk(url); } }));
  const [b, p] = section.children;
  await b.click();
  assert.strictEqual(fetched, 1);
  assert.strictEqual(p.hidden, false);
  assert.strictEqual(b.getAttribute("aria-expanded"), "true");
  assert.ok(p.innerHTML.startsWith("<p><strong>Notes.</strong> Use <code>WT</code>"));
  await b.click();
  assert.strictEqual(p.hidden, true);
  assert.strictEqual(b.getAttribute("aria-expanded"), "false");
  await b.click();
  assert.strictEqual(p.hidden, false);
  assert.strictEqual(fetched, 1);

  /* pkgdown's layout: the id is on the heading, inside a wrapper or not */
  let { main: m1, made } = build([["H2"], ["H3", "cov-WT"], ["UL"], ["H3", "cov-SEXF"], ["UL"], ["H2"], ["H3", "cov-CYP_S2"]]);
  RD.init(doc(m1, [made[1], made[3], made[6]]), opts());
  assert.deepStrictEqual(tags(m1), [
    "H2", "H3", "UL", "BUTTON.register-more", "DIV.register-detail",
    "H3", "UL", "BUTTON.register-more", "DIV.register-detail",
    "H2", "H3", "BUTTON.register-more", "DIV.register-detail",
  ]);

  // The markup pkgdown writes: each entry in a wrapper of its own, with the id
  // on the heading, so the button and panel close that entry's wrapper.
  const wrapper = node("DIV");
  const heading = wrapper.appendChild(node("H3", "cov-WT"));
  wrapper.appendChild(node("UL"));
  const after = node("DIV");
  const outer = node("MAIN");
  outer.appendChild(wrapper);
  outer.appendChild(after);
  RD.init(doc(outer, [heading]), opts());
  assert.deepStrictEqual(tags(wrapper), ["H3", "UL", "BUTTON.register-more", "DIV.register-detail"]);
  assert.deepStrictEqual(tags(outer), ["DIV", "DIV"]);
  assert.deepStrictEqual(tags(heading), []);

  /* The address can name the entry to open */
  section = node("DIV", "cov-SEXF");
  const other = node("DIV", "cov-WT");
  res = RD.init(doc(null, [section, other]), opts({ hash: "#cov-SEXF" }));
  await res.opened;
  assert.strictEqual(section.children[1].hidden, false);
  assert.ok(section.children[1].innerHTML.startsWith("<p>No notes"));
  assert.strictEqual(other.children[1].hidden, true);
  res = RD.init(doc(null, [node("DIV", "cov-WT")]), opts({ hash: "#no-such-entry" }));
  await res.opened;
  assert.strictEqual(RD.init(doc(null, []), opts()).count, 0);

  /* A failed fetch is shown with the entry's source file, and can be retried */
  let fail = true;
  section = node("DIV", "cov-WT");
  RD.init(doc(null, [section]), opts({ fetchJson: (url) => (fail ? Promise.reject(new Error("HTTP 503")) : fromDisk(url)) }));
  const [fb, fp] = section.children;
  await fb.click();
  assert.strictEqual(
    fp.innerHTML,
    '<p class="text-danger">The detail of this entry could not be loaded (HTTP 503). ' +
      'The entry is in <a href="https://example.org/WT.yaml">WT.yaml</a>.</p>'
  );
  fail = false;
  await fb.click();
  assert.ok(fp.innerHTML.startsWith("<p><strong>Notes.</strong>"));
  assert.strictEqual(fp.hidden, false);

  // A file that is not an entry's detail is reported the same way.
  section = node("DIV", "cov-WT");
  RD.init(doc(null, [section]), opts({ fetchJson: () => Promise.resolve({}) }));
  await section.children[0].click();
  assert.ok(section.children[1].innerHTML.includes("could not be loaded (the entry's detail file is malformed)."));

  console.log("register-details.js: all checks passed");
}

main().catch((e) => {
  console.error(e);
  process.exit(1);
});
