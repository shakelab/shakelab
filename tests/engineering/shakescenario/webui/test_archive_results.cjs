"use strict";

const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const test = require("node:test");
const vm = require("node:vm");

const scripts = path.resolve(
    __dirname, "../../../../shakelab/engineering/shakescenario/webui/static/js"
);

function fixture() {
    const panel = {textContent: "", innerHTML: ""};
    const context = vm.createContext({
        document: {getElementById: id => id === "impact-overview" ? panel : null}
    });
    for (const name of ["state.js", "filters.js", "archive.js",
        "details.js", "impact.js"]) {
        vm.runInContext(fs.readFileSync(path.join(scripts, name), "utf8"),
            context, {filename: name});
    }
    return {panel, run: source => vm.runInContext(source, context)};
}

test("pagination sorts all matches and clamps after deletions", () => {
    const f = fixture();
    f.run(`
        const runs = Array.from({length: 43}, (_, index) => ({
            job_id: String(index + 1).padStart(6, "0"),
            event: {magnitude: index}
        }));
        ArchiveSortState.key = "magnitude";
        ArchivePageState.page = 1;
    `);
    assert.equal(f.run("archivePage(runs).items[0].event.magnitude"), 22);
    assert.equal(f.run("archivePage(runs).total"), 43);
    f.run("ArchivePageState.page = 2");
    assert.equal(f.run("archivePage(runs).items.length"), 3);
    assert.equal(f.run("archivePage(runs.slice(0, 7)).items.length"), 7);
    assert.equal(f.run("ArchivePageState.page"), 0);
    f.run('archivePage(runs, "000001")');
    assert.equal(f.run("ArchivePageState.page"), 2);
});

test("model and inclusive UTC origin-date filters compose", () => {
    const f = fixture();
    const ids = f.run(`
        const rows = [
            {job_id: "A", model_id: "nei", event: {
                origin_time: "2026-12-01T23:30:00Z", magnitude: 5}},
            {job_id: "B", model_id: "nei", event: {
                origin_time: "2026-12-02T00:30:00+01:00", magnitude: 5}},
            {job_id: "C", model_id: "fvg", event: {
                origin_time: "2026-12-01T12:00:00Z", magnitude: 5}},
            {job_id: "D", model_id: "nei", event: {magnitude: 5}},
            {job_id: "E", model_id: "nei", event: {
                origin_time: "2026-12-02T00:00:00Z", magnitude: 5}}
        ];
        setFilters({modelId: "nei", dateFrom: "2026-12-01",
            dateTo: "2026-12-01", magnitudeMin: 4, magnitudeMax: 6});
        applyFilters(rows, AppState.filters).map(row => row.job_id).join(",");
    `);
    assert.equal(ids, "A,B");
    assert.equal(f.run('originTimestamp("2026-12-01T23:30:00")'),
        Date.parse("2026-12-01T23:30:00Z"));
    assert.match(f.run('validateFilters({dateFrom:"2026-12-02",dateTo:"2026-12-01"})'),
        /Invalid date range/);
});

test("aggregate display uses model levels, zero and escaped labels", () => {
    const f = fixture();
    f.run(`AppState.damageView = {group: "aggregated", mode: "state",
        metric: "count", damagedOnly: false, level: "<collapse>"};
        renderImpactSummary({
            damage_scale: {levels: ["none", "<collapse>"]},
            groups: {aggregated: {asset_count: 12, total_units: 100,
                evaluated_units: 100, coverage_fraction: 1,
                expected_counts: {none: 100, "<collapse>": 0}}}
        })`);
    assert.match(f.panel.innerHTML, /12/);
    assert.match(f.panel.innerHTML, /&lt;collapse&gt;/);
    assert.match(f.panel.innerHTML, /0\.0/);
    assert.doesNotMatch(f.panel.innerHTML, /NaN/);
    assert.doesNotMatch(f.panel.innerHTML, /<collapse>/);
});

test("mixed inventory ranks fractions and individual probabilities separately", () => {
    const f = fixture();
    f.run(`
        const view = {group: "all", mode: "exceed", level: "collapse",
            metric: "fraction"};
        const assets = [
            {id: "A", aggregated: true, damage: {
                expected_exceedance_fractions: {collapse: 0.02}}},
            {id: "B", aggregated: false, damage: {
                exceedance_probabilities: {collapse: 0.8}}},
            {id: "C", aggregated: true, damage: {
                expected_exceedance_fractions: {collapse: 0}}},
            {id: "D", aggregated: true, damage: {
                expected_exceedance_fractions: {}}}
        ];
        AppState.damageView = view;
    `);
    assert.equal(f.run("rankedDamageAssets(assets, 'aggregated').map(x => x.asset.id).join(',')"), "A,C");
    assert.equal(f.run("rankedDamageAssets(assets, 'individual')[0].value"), 0.8);
    assert.equal(f.run("damageMetricValue(assets[3])"), null);
    assert.equal(f.run("damageMetricValue(assets[2])"), 0);
});

test("metric selection reads precomputed state and exceedance independently", () => {
    const f = fixture();
    f.run(`
        const asset = {aggregated:true, damage:{
            expected_counts:{D2:20}, expected_exceedance_counts:{D2:30},
            expected_fractions:{D2:0.2}, expected_exceedance_fractions:{D2:0.3}
        }};
        const v = {group:"aggregated", level:"D2", mode:"state", metric:"count"};
    `);
    assert.equal(f.run("damageMetricValue(asset,v)"), 20);
    assert.equal(f.run("v.mode='exceed'; damageMetricValue(asset,v)"), 30);
    assert.equal(f.run("v.metric='fraction'; damageMetricValue(asset,v)"), 0.3);
});
