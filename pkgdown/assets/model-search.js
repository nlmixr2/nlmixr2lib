/* Model search for the nlmixr2lib website.
 *
 * Reads the index that nlmixr2lib:::.writeModelSearchIndex() writes into the
 * site (model-search/index.json, then model-search/text-<i>.json in the
 * background) and searches it in the browser; nothing runs on a server.
 *
 * tests/testthat/test-modelSearchIndex.R runs it under node: the part above
 * `init` against known answers, and `init` through a stand-in for the DOM.
 */
(function (root, factory) {
  if (typeof module === "object" && module.exports) {
    module.exports = factory();
  } else {
    root.ModelSearch = factory();
  }
})(typeof self !== "undefined" ? self : this, function () {
  "use strict";

  // `key` is the facet's name in the index; the first prefix is the one the
  // page writes, the others are accepted as typed. A `loose` facet has free
  // wording rather than registered names ("beagle dog", "whole blood"), so a
  // term matches by word even when it is also some value's whole name.
  var FACETS = [
    { key: "cov", label: "Covariate", prefixes: ["cov", "covariate"] },
    { key: "par", label: "Parameter", prefixes: ["param", "parameter", "par"] },
    { key: "cmt", label: "Compartment", prefixes: ["cmt", "compartment", "state"] },
    { key: "lvl", label: "Subgroup", prefixes: ["level", "stratum", "subgroup"] },
    { key: "met", label: "Metabolite", prefixes: ["metab", "metabolite"] },
    { key: "spm", label: "Specimen", prefixes: ["specimen", "matrix"], loose: true },
    { key: "sp", label: "Species", prefixes: ["species"], loose: true }
  ];
  var TEXT_FIELDS = ["author", "drug", "year"];

  // Without a prototype, so that a typed `constructor:x` is not a field.
  var FIELD_OF = Object.create(null);
  var FACET_BY_KEY = Object.create(null);
  FACETS.forEach(function (f) {
    FACET_BY_KEY[f.key] = f;
    f.prefixes.forEach(function (p) { FIELD_OF[p] = f.key; });
  });
  TEXT_FIELDS.forEach(function (p) { FIELD_OF[p] = p; });

  function words(text) {
    return String(text).toLowerCase().split(/[^a-z0-9]+/).filter(Boolean);
  }

  // Split a query into terms. Each whitespace-separated word is a term, and
  // `field:value` restricts it to one field; a value in double quotes may hold
  // spaces. A prefix that is not a field is part of the word ("il:6").
  function parseQuery(text) {
    var terms = [];
    var re = /(?:([A-Za-z]+):)?(?:"([^"]*)"?|(\S+))/g;
    var m;
    while ((m = re.exec(String(text))) !== null) {
      if (m[0] === "") {
        re.lastIndex++;
        continue;
      }
      var value = (m[2] !== undefined ? m[2] : m[3] || "").toLowerCase().trim();
      var field = m[1] ? FIELD_OF[m[1].toLowerCase()] : null;
      if (m[1] && !field) {
        value = m[1].toLowerCase() + ":" + value;
      }
      // A bare `cov:` still being typed is not a search for the text "cov:".
      if (!field && /^[a-z]+:$/.test(value) && FIELD_OF[value.slice(0, -1)]) {
        continue;
      }
      if (value) {
        terms.push({ field: field || null, value: value });
      }
    }
    return terms;
  }

  function formatTerm(t) {
    var value = /\s/.test(t.value) ? '"' + t.value + '"' : t.value;
    if (!t.field) return value;
    var prefix = FACET_BY_KEY[t.field] ? FACET_BY_KEY[t.field].prefixes[0] : t.field;
    return prefix + ":" + value;
  }

  function formatQuery(terms) {
    return terms.map(formatTerm).join(" ");
  }

  // The query with its first free-text term equal to `value` replaced by a
  // facet term, which is what choosing a suggestion does.
  function replaceTerm(text, value, facetKey, facetValue) {
    var done = false;
    var terms = parseQuery(text).map(function (t) {
      if (!done && !t.field && t.value === value) {
        done = true;
        return { field: facetKey, value: facetValue.toLowerCase() };
      }
      return t;
    });
    if (!done) terms.push({ field: facetKey, value: facetValue.toLowerCase() });
    return formatQuery(terms);
  }

  // Add the lower-cased search fields to a freshly parsed index.
  function prepare(index) {
    if (!index || !Array.isArray(index.records) || !index.facets) {
      throw new Error("the model search index is malformed");
    }
    index.records.forEach(function (r) {
      r.f = r.f || {};
      r.yn = parseInt(r.y, 10);
      r.fAuthor = r.a.toLowerCase();
      r.fDrug = (r.d.join(" ") + " " + r.n.join(" ")).toLowerCase();
      r.fCore = [r.d.join(" "), r.n.join(" "), r.a, r.y, r.s, r.v].join(" ").toLowerCase();
      r.fRef = "";
      r.fText = "";
      r.ref = "";
    });
    FACETS.forEach(function (f) {
      (index.facets[f.key] || []).forEach(function (v, id) {
        v.id = id;
        v.lk = v.k.toLowerCase();
        v.words = words(v.k + " " + (v.l || "") + " " + (v.a || []).join(" "));
      });
    });
    index.text = index.text || [];
    index.textLoaded = 0;
    index.facetCache = {};
    return index;
  }

  // Attach one text shard: the citation and the long text of a run of records.
  // A shard of another build (a site republished between the two downloads)
  // would put citations on the wrong records, so its id must be the index's.
  function attachText(index, shard) {
    if (!shard || !Array.isArray(shard.text) || shard.text.length !== shard.count ||
        shard.from < 0 || shard.from + shard.count > index.records.length) {
      throw new Error("a model search text shard does not fit the index");
    }
    if (shard.id !== index.id) {
      throw new Error("a model search text shard is from another build of the index; reload the page");
    }
    shard.text.forEach(function (t, j) {
      var r = index.records[shard.from + j];
      r.ref = t.r;
      r.fRef = t.r.toLowerCase();
      r.fText = (t.r + " " + t.s + " " + t.x).toLowerCase();
    });
    index.textLoaded++;
  }

  function textPending(index) {
    return index.textLoaded < index.text.length;
  }

  // How well a facet value answers `value`: 0 its name exactly, 1 its name
  // starts with it, 2 every word of it starts a word of the value's name,
  // gloss or aliases; -1 no match.
  function facetScore(v, value, valueWords) {
    if (value === "") return -1;
    if (v.lk === value) return 0;
    if (v.lk.indexOf(value) === 0) return 1;
    if (valueWords.length === 0) return -1;
    var all = valueWords.every(function (w) {
      return v.words.some(function (x) { return x.indexOf(w) === 0; });
    });
    return all ? 2 : -1;
  }

  // The ids of the values of facet `key` that `value` names. In a facet of
  // registered names, a value whose name is exactly `value` is the only match,
  // so `cov:wt` means WT and not every covariate with "wt" in its name.
  function facetIds(index, key, value) {
    var cacheKey = key + "\n" + value;
    if (index.facetCache[cacheKey]) return index.facetCache[cacheKey];
    var valueWords = words(value);
    var exact = [];
    var loose = [];
    (index.facets[key] || []).forEach(function (v) {
      var s = facetScore(v, value, valueWords);
      if (s === 0) exact.push(v.id);
      else if (s > 0) loose.push(v.id);
    });
    var ids = {};
    var chosen = FACET_BY_KEY[key].loose ? exact.concat(loose) : exact.length ? exact : loose;
    chosen.forEach(function (id) { ids[id] = true; });
    index.facetCache[cacheKey] = ids;
    return ids;
  }

  function matchYear(r, value) {
    var range = value.match(/^(\d{4})?-(\d{4})?$/);
    if (range) {
      var lo = range[1] ? +range[1] : -Infinity;
      var hi = range[2] ? +range[2] : Infinity;
      return r.yn >= lo && r.yn <= hi;
    }
    return r.y.toLowerCase().indexOf(value) === 0;
  }

  function matchTerm(index, r, t) {
    if (t.field === "year") return matchYear(r, t.value);
    if (t.field === "author") return r.fAuthor.indexOf(t.value) >= 0 || r.fRef.indexOf(t.value) >= 0;
    if (t.field === "drug") return r.fDrug.indexOf(t.value) >= 0;
    if (t.field) {
      var ids = facetIds(index, t.field, t.value);
      return (r.f[t.field] || []).some(function (id) { return ids[id]; });
    }
    return r.fCore.indexOf(t.value) >= 0 || r.fText.indexOf(t.value) >= 0;
  }

  // Records matching every term of `text` and the filters in `opts`
  // (`group`, `from`, `to`), those whose drug, model name, author or year
  // carries every free-text term first. `unknown` lists the facet terms that
  // name no facet value at all.
  function search(index, text, opts) {
    opts = opts || {};
    var terms = parseQuery(text);
    var free = terms.filter(function (t) { return !t.field; });
    var lo = opts.from ? +opts.from : null;
    var hi = opts.to ? +opts.to : null;
    var unknown = terms.filter(function (t) {
      return FACET_BY_KEY[t.field] && Object.keys(facetIds(index, t.field, t.value)).length === 0;
    });
    var first = [];
    var rest = [];
    index.records.forEach(function (r) {
      if (opts.group && r.c !== opts.group) return;
      if (lo !== null && !(r.yn >= lo)) return;
      if (hi !== null && !(r.yn <= hi)) return;
      if (!terms.every(function (t) { return matchTerm(index, r, t); })) return;
      var primary = free.length > 0 && free.every(function (t) {
        return r.fDrug.indexOf(t.value) >= 0 || r.fAuthor.indexOf(t.value) >= 0 || r.y === t.value;
      });
      (primary ? first : rest).push(r);
    });
    return { hits: first.concat(rest), terms: terms, unknown: unknown };
  }

  // Facet values the free-text terms of `text` could mean, best first: what
  // the page offers as "did you mean the covariate WT?".
  function suggest(index, text, limit) {
    var out = [];
    var seen = {};
    parseQuery(text).forEach(function (t) {
      if (t.field || t.value.length < 2) return;
      var valueWords = words(t.value);
      FACETS.forEach(function (f) {
        (index.facets[f.key] || []).forEach(function (v) {
          var s = facetScore(v, t.value, valueWords);
          var id = f.key + "\n" + v.k;
          if (s < 0 || seen[id]) return;
          seen[id] = true;
          out.push({ term: t.value, facet: f.key, facetLabel: f.label, key: v.k, label: v.l || "", n: v.n, score: s });
        });
      });
    });
    out.sort(function (a, b) {
      return a.score - b.score || b.n - a.n || (a.key < b.key ? -1 : a.key > b.key ? 1 : 0);
    });
    return out.slice(0, limit || 8);
  }

  // For each facet term of a search, the values of `r` that satisfied it.
  function matchedFacets(index, r, terms) {
    var out = [];
    terms.forEach(function (t) {
      var facet = FACET_BY_KEY[t.field];
      if (!facet) return;
      var ids = facetIds(index, t.field, t.value);
      var keys = (r.f[t.field] || []).filter(function (id) { return ids[id]; })
        .map(function (id) { return index.facets[t.field][id].k; });
      if (keys.length) out.push({ label: facet.label, keys: keys });
    });
    return out;
  }

  function esc(s) {
    return String(s).replace(/[&<>"]/g, function (c) {
      return { "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c];
    });
  }

  function rowHtml(index, r, terms) {
    var drugs = esc(r.d.join(", "));
    var title = r.v ? '<a href="' + esc(r.v) + '.html">' + drugs + "</a>" : drugs;
    var facets = matchedFacets(index, r, terms).map(function (m) {
      var keys = m.keys.slice(0, 6).join(", ") + (m.keys.length > 6 ? ", ..." : "");
      return '<div class="ms-facets">' + esc(m.label) + ": " + esc(keys) + "</div>";
    }).join("");
    return "<tr><td>" + title + '<div class="ms-models">' + esc(r.n.join(", ")) + "</div></td>" +
      "<td>" + esc(r.a) + "</td><td>" + esc(r.y) + "</td>" +
      '<td class="ms-desc" title="' + esc(r.ref) + '">' + esc(r.s) + facets + "</td></tr>";
  }

  /* Page wiring ----------------------------------------------------------- */

  var LIMIT = 200;

  function init(doc, baseUrl, fetchJson) {
    var el = function (id) { return doc.getElementById(id); };
    var q = el("model-search-q");
    var cat = el("model-search-cat");
    var yFrom = el("model-search-from");
    var yTo = el("model-search-to");
    var count = el("model-search-count");
    var chips = el("model-search-suggest");
    var tbody = doc.querySelector("#model-search-results tbody");
    var more = el("model-search-more");
    var index = null;
    var showAll = false;
    var failed = "";
    var offered = [];

    function render() {
      if (!index) return;
      var res = search(index, q.value, { group: cat.value, from: yFrom.value, to: yTo.value });
      var shown = showAll ? res.hits : res.hits.slice(0, LIMIT);
      tbody.innerHTML = shown.map(function (r) { return rowHtml(index, r, res.terms); }).join("");
      var msg = res.hits.length + " of " + index.records.length + " entries match" +
        (shown.length < res.hits.length ? " (showing the first " + shown.length + ")" : "") + ".";
      res.unknown.forEach(function (t) {
        msg += " No " + FACET_BY_KEY[t.field].label.toLowerCase() + ' is named "' + t.value + '".';
      });
      var needsText = res.terms.some(function (t) { return !t.field || t.field === "author"; });
      if (failed) {
        msg += " " + failed;
      } else if (needsText && textPending(index)) {
        msg += " Citations and full descriptions are still loading; more may match.";
      }
      count.textContent = msg;
      more.hidden = shown.length >= res.hits.length;
      offered = suggest(index, q.value, 8);
      chips.innerHTML = offered.map(function (s, i) {
        return '<button type="button" class="btn btn-outline-primary btn-sm" data-i="' + i + '" title="' +
          esc(s.label) + '">' + esc(s.facetLabel) + ": " + esc(s.key) +
          ' <span class="ms-n">' + s.n + "</span></button>";
      }).join(" ");
      chips.hidden = chips.innerHTML === "";
    }

    function syncUrl() {
      var url = new URL(window.location.href);
      [["q", q.value], ["group", cat.value === "specificDrugs" ? "" : cat.value || "all"],
        ["from", yFrom.value], ["to", yTo.value]].forEach(function (p) {
        if (p[1]) url.searchParams.set(p[0], p[1]); else url.searchParams.delete(p[0]);
      });
      window.history.replaceState(null, "", url);
    }

    var timer = null;
    function onInput() {
      clearTimeout(timer);
      timer = setTimeout(function () { showAll = false; render(); syncUrl(); }, 150);
    }

    var params = new URLSearchParams(window.location.search);
    q.value = params.get("q") || "";
    yFrom.value = params.get("from") || "";
    yTo.value = params.get("to") || "";
    if (params.get("group")) cat.value = params.get("group") === "all" ? "" : params.get("group");
    [q, yFrom, yTo].forEach(function (e) { e.addEventListener("input", onInput); });
    cat.addEventListener("change", onInput);
    more.addEventListener("click", function () { showAll = true; render(); });
    chips.addEventListener("click", function (e) {
      var b = e.target.closest("button[data-i]");
      if (!b) return;
      // The chips on screen, which a keystroke since may not have redrawn yet.
      var s = offered[+b.getAttribute("data-i")];
      if (!s) return;
      q.value = replaceTerm(q.value, s.term, s.facet, s.key);
      showAll = false;
      render();
      syncUrl();
      q.focus();
    });

    count.textContent = "Loading the model index...";
    return fetchJson(baseUrl + "index.json", { cache: "no-cache" }).then(function (data) {
      index = prepare(data);
      render();
      q.focus();
      return Promise.all(index.text.map(function (t) {
        return fetchJson(baseUrl + t.file + "?v=" + index.id).then(function (shard) {
          attachText(index, shard);
          render();
        });
      }));
    }).catch(function (e) {
      failed = "The search index could not be loaded (" + e.message + ").";
      if (index) render(); else count.textContent = failed;
    });
  }

  function fetchJson(url, options) {
    return fetch(url, options).then(function (r) {
      if (!r.ok) throw new Error(url + ": HTTP " + r.status);
      return r.json();
    });
  }

  if (typeof document !== "undefined" && document.currentScript) {
    var base = new URL("model-search/", document.currentScript.src).href;
    var start = function () {
      if (document.getElementById("model-search-q")) init(document, base, fetchJson);
    };
    if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", start);
    else start();
  }

  return {
    FACETS: FACETS,
    parseQuery: parseQuery,
    formatQuery: formatQuery,
    replaceTerm: replaceTerm,
    prepare: prepare,
    attachText: attachText,
    textPending: textPending,
    facetIds: facetIds,
    search: search,
    suggest: suggest,
    matchedFacets: matchedFacets,
    rowHtml: rowHtml,
    init: init
  };
});
