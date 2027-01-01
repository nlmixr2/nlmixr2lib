// Known-answer checks of pkgdown/assets/model-search.js against the fixture
// index of helper-modelSearch.R. Run by test-modelSearchIndex.R:
//   node check.js <model-search.js> <model-search directory of a built site>
"use strict";
const assert = require("assert");
const fs = require("fs");
const path = require("path");

const MS = require(path.resolve(process.argv[2]));
const dir = process.argv[3];
const read = (file) => JSON.parse(fs.readFileSync(path.join(dir, file), "utf8"));
const articles = (res) => res.hits.map((r) => r.v || r.n[0]);
const ABLE = "Able_2020_drugone";
const BAKER = "Baker_2021_drugtwo";
const TEMPLATE = "PK_test";

/* Query parsing */
assert.deepStrictEqual(
  MS.parseQuery('abacavir cov:"body weight" Author:Stein year:2015-2020 il:6 cov: param:vmax "two words"'),
  [
    { field: null, value: "abacavir" },
    { field: "cov", value: "body weight" },
    { field: "author", value: "stein" },
    { field: "year", value: "2015-2020" },
    { field: null, value: "il:6" },
    { field: "par", value: "vmax" },
    { field: null, value: "two words" },
  ]
);
assert.deepStrictEqual(MS.parseQuery(""), []);
assert.deepStrictEqual(MS.parseQuery("   "), []);
assert.deepStrictEqual(MS.parseQuery('cov:"unterminated value'), [{ field: "cov", value: "unterminated value" }]);
// A prefix that is a property of every object is still not a field.
assert.deepStrictEqual(MS.parseQuery("constructor:abc toString:x"), [
  { field: null, value: "constructor:abc" },
  { field: null, value: "tostring:x" },
]);
assert.deepStrictEqual(MS.parseQuery("covariate:WT compartment:depot species:Rat"), [
  { field: "cov", value: "wt" },
  { field: "cmt", value: "depot" },
  { field: "sp", value: "rat" },
]);
assert.strictEqual(MS.formatQuery(MS.parseQuery('covariate:"body weight" x parameter:cl')), 'cov:"body weight" x param:cl');
assert.strictEqual(MS.replaceTerm("pediatric weight", "weight", "cov", "WT"), "pediatric cov:wt");
assert.strictEqual(MS.replaceTerm("weight weight", "weight", "cov", "WT"), "cov:wt weight");
assert.strictEqual(MS.replaceTerm("x", "absent", "sp", "beagle dog"), 'x species:"beagle dog"');

/* A malformed index is an error, not an empty result */
assert.throws(() => MS.prepare(null), /malformed/);
assert.throws(() => MS.prepare({ records: [] }), /malformed/);

const index = MS.prepare(read("index.json"));
assert.deepStrictEqual(articles(MS.search(index, "constructor:abc")), []);
assert.strictEqual(index.records.length, 3);
assert.strictEqual(index.count, 3);
assert.strictEqual(MS.textPending(index), true);

/* Free text and the text-field prefixes, before the long text arrives */
assert.deepStrictEqual(articles(MS.search(index, "")), [ABLE, BAKER, TEMPLATE]);
assert.deepStrictEqual(articles(MS.search(index, "drugone")), [ABLE]);
assert.deepStrictEqual(articles(MS.search(index, "DRUGONE able 2020")), [ABLE]);
assert.deepStrictEqual(articles(MS.search(index, "drugone baker")), []);
assert.deepStrictEqual(articles(MS.search(index, "drug:child")), [ABLE]);
assert.deepStrictEqual(articles(MS.search(index, "drug:saturable")), []);
assert.deepStrictEqual(articles(MS.search(index, "saturable")), [BAKER]);
assert.deepStrictEqual(articles(MS.search(index, "author:baker")), [BAKER]);
assert.deepStrictEqual(articles(MS.search(index, "year:2021")), [BAKER]);
assert.deepStrictEqual(articles(MS.search(index, "year:2019-2020")), [ABLE]);
assert.deepStrictEqual(articles(MS.search(index, "year:2021-")), [BAKER]);
assert.deepStrictEqual(articles(MS.search(index, "year:-2019")), []);
// The co-author is only in the citation, which is in a text shard.
assert.deepStrictEqual(articles(MS.search(index, "author:zed")), []);
assert.deepStrictEqual(articles(MS.search(index, "children")), []);

/* Filters */
assert.deepStrictEqual(articles(MS.search(index, "", { group: "specificDrugs" })), [ABLE, BAKER]);
assert.deepStrictEqual(articles(MS.search(index, "", { group: "other" })), [TEMPLATE]);
assert.deepStrictEqual(articles(MS.search(index, "", { group: "ddmore" })), []);
assert.deepStrictEqual(articles(MS.search(index, "", { from: "2021" })), [BAKER]);
assert.deepStrictEqual(articles(MS.search(index, "", { to: "2020" })), [ABLE]);
assert.deepStrictEqual(articles(MS.search(index, "", { from: "2020", to: "2021" })), [ABLE, BAKER]);

/* Concepts from the registers */
assert.deepStrictEqual(articles(MS.search(index, "cov:WT")), [ABLE]);
assert.deepStrictEqual(articles(MS.search(index, "covariate:wt")), [ABLE]);
// By meaning (the register's gloss) and by a source paper's spelling (alias).
assert.deepStrictEqual(articles(MS.search(index, "cov:weight")), [ABLE]);
assert.deepStrictEqual(articles(MS.search(index, 'cov:"body weight"')), [ABLE]);
assert.deepStrictEqual(articles(MS.search(index, "cov:weig")), [ABLE]);
assert.deepStrictEqual(articles(MS.search(index, "cov:xcov")), [ABLE]);
assert.deepStrictEqual(articles(MS.search(index, "param:cl")), [ABLE, TEMPLATE]);
assert.deepStrictEqual(articles(MS.search(index, "param:vmax")), [BAKER]);
assert.deepStrictEqual(articles(MS.search(index, "param:v")), [ABLE, BAKER, TEMPLATE]);
assert.deepStrictEqual(articles(MS.search(index, "param:cl cov:wt")), [ABLE]);
assert.deepStrictEqual(articles(MS.search(index, "cmt:central")), [ABLE, BAKER]);
assert.deepStrictEqual(articles(MS.search(index, "level:child")), [ABLE]);
assert.deepStrictEqual(articles(MS.search(index, "metab:m1")), [ABLE]);
assert.deepStrictEqual(articles(MS.search(index, "species:human")), [ABLE]);
assert.deepStrictEqual(articles(MS.search(index, "species:rat")), [BAKER]);
// A specimen is free wording, matched by word: "blood" finds "whole blood".
assert.deepStrictEqual(articles(MS.search(index, "specimen:blood")), [BAKER]);
assert.deepStrictEqual(articles(MS.search(index, "specimen:plasma")), [ABLE]);
assert.deepStrictEqual(articles(MS.search(index, "specimen:site")), [ABLE]);

// A facet term naming nothing matches nothing and is reported.
const none = MS.search(index, "cov:zzz drugone");
assert.deepStrictEqual(articles(none), []);
assert.deepStrictEqual(none.unknown, [{ field: "cov", value: "zzz" }]);
assert.deepStrictEqual(MS.search(index, "cov:wt").unknown, []);

// An exact name is the only match in a registered facet; `cl` is not `cl_*`.
assert.deepStrictEqual(Object.keys(MS.facetIds(index, "par", "cl")), ["0"]);
assert.deepStrictEqual(Object.keys(MS.facetIds(index, "par", "v")), ["2", "3"]);
// A parameter registered under its estimated name is found by its own meaning.
assert.deepStrictEqual(articles(MS.search(index, "param:formation")), [BAKER]);
assert.deepStrictEqual(Object.keys(MS.facetIds(index, "par", "")), []);

/* Suggestions: a plain word that names a concept */
const sug = MS.suggest(index, "drugone weight", 8);
assert.deepStrictEqual(sug.map((s) => [s.term, s.facet, s.key, s.n]), [["weight", "cov", "WT", 1]]);
assert.strictEqual(sug[0].facetLabel, "Covariate");
assert.deepStrictEqual(MS.suggest(index, "cov:weight", 8), []);
assert.deepStrictEqual(MS.suggest(index, "w", 8), []);
assert.deepStrictEqual(MS.suggest(index, "", 8), []);
// Exact names first, then by how many records carry the value.
assert.deepStrictEqual(MS.suggest(index, "cl ce", 8).map((s) => s.facet + ":" + s.key), ["par:cl", "cmt:central"]);
assert.strictEqual(MS.suggest(index, "cl ce", 1).length, 1);

/* Text shards */
assert.throws(() => MS.attachText(index, { from: 2, count: 2, text: [{}, {}] }), /does not fit/);
assert.throws(() => MS.attachText(index, { from: 0, count: 2, text: [{}] }), /does not fit/);
assert.throws(() => MS.attachText(index, null), /does not fit/);
assert.deepStrictEqual(index.text.map((t) => [t.file, t.from, t.count]), [["text-1.json", 0, 1], ["text-2.json", 1, 2]]);
assert.match(index.id, /^[0-9a-f]{32}$/);
// A shard that fits but belongs to another build must not be attached.
const foreign = Object.assign(read("text-1.json"), { id: "0".repeat(32) });
assert.throws(() => MS.attachText(index, foreign), /another build/);
assert.strictEqual(index.records[0].ref, "");
index.text.forEach((t) => MS.attachText(index, read(t.file)));
assert.strictEqual(MS.textPending(index), false);
assert.deepStrictEqual(articles(MS.search(index, "author:zed")), [ABLE]);
assert.deepStrictEqual(articles(MS.search(index, "children")), [ABLE]);
assert.deepStrictEqual(articles(MS.search(index, "healthy")), [ABLE]);
assert.deepStrictEqual(articles(MS.search(index, "sprague-dawley")), [BAKER]);
assert.deepStrictEqual(articles(MS.search(index, "j test")), [ABLE, BAKER]);

/* Ranking: a hit on the drug, model name, author or year comes first */
assert.deepStrictEqual(articles(MS.search(index, "drugtwo")), [BAKER]);
assert.deepStrictEqual(articles(MS.search(index, "model")), [ABLE, BAKER]);
assert.deepStrictEqual(articles(MS.search(index, "pk")), [TEMPLATE, ABLE, BAKER]);

/* Rendering */
const res = MS.search(index, "cov:weight param:cl");
assert.deepStrictEqual(MS.matchedFacets(index, res.hits[0], res.terms), [
  { label: "Covariate", keys: ["WT"] },
  { label: "Parameter", keys: ["cl"] },
]);
const row = MS.rowHtml(index, res.hits[0], res.terms);
assert.ok(row.includes('<a href="Able_2020_drugone.html">Drugone, Drugone child</a>'));
assert.ok(row.includes('<div class="ms-facets">Covariate: WT</div>'));
assert.ok(row.includes('title="Able A, Zed Z. Drugone PK. J Test. 2020."'));
const template = MS.rowHtml(index, index.records[2], []);
assert.ok(template.includes("<tr><td>PK test<div"), "a record without an article has no link");
index.records[2].s = 'a <b> & "c"';
assert.ok(MS.rowHtml(index, index.records[2], []).includes("a &lt;b&gt; &amp; &quot;c&quot;"));

console.log("model-search.js: all checks passed");
