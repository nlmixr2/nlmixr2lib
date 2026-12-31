/* On-request detail for the register pages of the nlmixr2lib website.
 *
 * A register page (vignettes/covariate-columns.Rmd) lists each entry's
 * essentials. What it leaves out -- the notes, where each source alias came
 * from, the example models -- is one small JSON file per entry, written into
 * the site by nlmixr2lib:::.writeRegisterDetails(). This script gives each
 * entry a button that fetches its file and shows it in place.
 *
 * tests/testthat/test-registerDetails.R runs it under node.
 */
(function (root, factory) {
  if (typeof module === "object" && module.exports) {
    module.exports = factory();
  } else {
    root.RegisterDetails = factory();
  }
})(typeof self !== "undefined" ? self : this, function () {
  "use strict";

  var LABEL = "Notes, sources and example models";

  function esc(s) {
    return String(s).replace(/[&<>"]/g, function (c) {
      return { "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c];
    });
  }

  // Register prose marks names with backticks and uses no other markup.
  function inline(text) {
    return esc(text).replace(/`([^`]+)`/g, "<code>$1</code>");
  }

  // One entry's detail as HTML. `d` is the content of its JSON file: `notes`,
  // `aliases` (one sentence per source spelling) and `models` (`n` the model,
  // `v` its article when it has one), each optional.
  function renderDetail(d) {
    if (!d || !Array.isArray(d.names)) {
      throw new Error("the entry's detail file is malformed");
    }
    var parts = [];
    if (d.notes) {
      parts.push("<p><strong>Notes.</strong> " + inline(d.notes) + "</p>");
    }
    if (d.aliases && d.aliases.length) {
      parts.push("<p><strong>Source aliases</strong></p><ul>" +
        d.aliases.map(function (a) { return "<li>" + inline(a) + "</li>"; }).join("") + "</ul>");
    }
    if (d.models && d.models.length) {
      parts.push("<p><strong>Example models</strong> (" + d.models.length + "): " +
        d.models.map(function (m) {
          var name = "<code>" + esc(m.n) + "</code>";
          return m.v ? '<a href="' + esc(m.v) + '.html">' + name + "</a>" : name;
        }).join(", ") + "</p>");
    }
    if (parts.length === 0) {
      parts.push("<p>No notes, source aliases or example models are recorded for this entry.</p>");
    }
    return parts.join("");
  }

  // What to show when an entry's file cannot be fetched: the reason, and the
  // file the detail was compiled from.
  function renderFailure(key, message, sourceUrl) {
    var link = sourceUrl
      ? ' The entry is in <a href="' + esc(sourceUrl + key + ".yaml") + '">' + esc(key) + ".yaml</a>."
      : "";
    return '<p class="text-danger">The detail of this entry could not be loaded (' + esc(message) + ")." + link + "</p>";
  }

  /* Page wiring ----------------------------------------------------------- */

  // Put `nodes` at the end of the entry that `el` identifies. pandoc gives an
  // entry's id to the element wrapping it; pkgdown moves the id to the heading
  // inside, in which case the entry runs to the next heading or to the end of
  // the heading's parent.
  function place(el, nodes) {
    if (!/^H[1-6]$/.test(el.tagName || "")) {
      nodes.forEach(function (n) { el.appendChild(n); });
      return;
    }
    var next = el.nextElementSibling;
    while (next && !/^H[1-6]$/.test(next.tagName || "")) {
      next = next.nextElementSibling;
    }
    nodes.forEach(function (n) { el.parentNode.insertBefore(n, next || null); });
  }

  // Give the entry that `section` identifies (id `<prefix><key>`) its button
  // and panel. Returns the function that opens or closes the panel,
  // which resolves once the panel shows its final content.
  function attach(doc, section, key, opts) {
    var button = doc.createElement("button");
    button.type = "button";
    button.className = "btn btn-link btn-sm p-0 register-more";
    button.textContent = LABEL;
    button.setAttribute("aria-expanded", "false");
    var panel = doc.createElement("div");
    panel.className = "register-detail";
    panel.hidden = true;
    var loaded = false;

    function toggle() {
      if (loaded) {
        panel.hidden = !panel.hidden;
        button.setAttribute("aria-expanded", String(!panel.hidden));
        return Promise.resolve();
      }
      panel.hidden = false;
      panel.innerHTML = "<p>Loading...</p>";
      button.setAttribute("aria-expanded", "true");
      return opts.fetchJson(opts.base + key + ".json").then(function (d) {
        panel.innerHTML = renderDetail(d);
        loaded = true;
      }).catch(function (e) {
        // Not marked loaded, so the next click tries again.
        panel.innerHTML = renderFailure(key, e.message, opts.source);
      });
    }

    button.addEventListener("click", toggle);
    place(section, [button, panel]);
    return toggle;
  }

  // Wire every entry of the page, and open the one the address points at
  // (covariate-columns.html#cov-WT).
  function init(doc, opts) {
    var toggles = {};
    var sections = doc.querySelectorAll('[id^="' + opts.prefix + '"]');
    for (var i = 0; i < sections.length; i++) {
      var key = sections[i].id.slice(opts.prefix.length);
      toggles[sections[i].id] = attach(doc, sections[i], key, opts);
    }
    var target = (opts.hash || "").replace(/^#/, "");
    return {
      count: sections.length,
      opened: toggles[target] ? toggles[target]() : Promise.resolve()
    };
  }

  function fetchJson(url) {
    return fetch(url).then(function (r) {
      if (!r.ok) throw new Error("HTTP " + r.status);
      return r.json();
    });
  }

  if (typeof document !== "undefined" && document.currentScript) {
    var script = document.currentScript;
    var start = function () {
      var config = document.getElementById("register-config");
      if (!config) return;
      init(document, {
        prefix: config.getAttribute("data-prefix"),
        base: new URL("register/" + config.getAttribute("data-register") + "/", script.src).href,
        source: config.getAttribute("data-source"),
        hash: window.location.hash,
        fetchJson: fetchJson
      });
    };
    if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", start);
    else start();
  }

  return {
    LABEL: LABEL,
    inline: inline,
    renderDetail: renderDetail,
    renderFailure: renderFailure,
    place: place,
    attach: attach,
    init: init
  };
});
