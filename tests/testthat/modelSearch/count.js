// Print the number of records each query matches, one per line, searching
// every model group. Run by test-modelSearchIndex.R:
//   node count.js <model-search.js> <model-search directory> <query>...
"use strict";
const fs = require("fs");
const path = require("path");

const MS = require(path.resolve(process.argv[2]));
const dir = process.argv[3];
const read = (file) => JSON.parse(fs.readFileSync(path.join(dir, file), "utf8"));
const index = MS.prepare(read("index.json"));
index.text.forEach((t) => MS.attachText(index, read(t.file)));
if (MS.textPending(index)) {
  throw new Error("not every text shard was attached");
}
process.argv.slice(4).forEach((q) => console.log(MS.search(index, q).hits.length));
