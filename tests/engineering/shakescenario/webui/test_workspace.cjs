"use strict";

const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const test = require("node:test");
const vm = require("node:vm");

const root = path.resolve(__dirname,
    "../../../../shakelab/engineering/shakescenario/webui");

test("workspace tabs expose one panel and preserve the selected tab", () => {
    const elements = new Map();
    for (const key of ["impact", "source", "model", "asset"]) {
        elements.set("tab-" + key, {
            attributes: {}, setAttribute(k, v) {this.attributes[k] = v;},
            focus() {this.focused = true;}
        });
        elements.set("pane-" + key, {hidden: false});
    }
    const context = vm.createContext({
        document: {getElementById: id => elements.get(id) || null}
    });
    vm.runInContext(fs.readFileSync(
        path.join(root, "static/js/details.js"), "utf8"), context);
    vm.runInContext('selectWorkspaceTab("source", true)', context);
    for (const key of ["impact", "source", "model", "asset"]) {
        assert.equal(elements.get("pane-" + key).hidden, key !== "source");
        assert.equal(elements.get("tab-" + key).attributes["aria-selected"],
            String(key === "source"));
    }
    assert.equal(elements.get("tab-source").focused, true);
});

test("exports are in the run toolbar, not the scrollable detail panes", () => {
    const html = fs.readFileSync(path.join(root, "templates/index.html"), "utf8");
    const toolbar = html.slice(html.indexOf('class="run-toolbar'),
        html.indexOf('class="top-panel"'));
    for (const format of ["json", "csv", "geojson"]) {
        assert.match(toolbar, new RegExp('id="btn-download-' + format + '"'));
    }
    assert.match(html, /id="advanced-source"/);
    assert.doesNotMatch(html, /id="advanced-source"[^>]*\bopen\b/);
    for (const key of ["job-id", "mag-min", "mag-max", "status", "model",
        "date-from", "date-to"]) {
        assert.match(html, new RegExp('id="filter-' + key + '"'));
    }
});
