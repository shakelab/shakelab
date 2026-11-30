"use strict";

const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const test = require("node:test");
const vm = require("node:vm");

const root = path.resolve(__dirname,
    "../../../../shakelab/engineering/shakescenario/webui/static/js");

function fixture() {
    const values = {
        "scenario-model": "test", "scenario-tag": "",
        "scenario-event-id": "", "scenario-origin-time": "",
        "scenario-magnitude": "5.2", "scenario-longitude": "0",
        "scenario-latitude": "0", "scenario-depth": "0",
        "scenario-source-geometry": ""
    };
    const ctx = vm.createContext({
        document: { getElementById: (id) => ({ value: values[id] ?? "" }) }
    });
    vm.runInContext(fs.readFileSync(path.join(root, "scenario.js"), "utf8"),
        ctx);
    return { values, ctx, read: () => JSON.parse(JSON.stringify(
        vm.runInContext("readScenarioForm()", ctx)
    )), validate: () => vm.runInContext(
        "validateScenarioPayload(readScenarioForm())", ctx
    ) };
}

test("blank optional fields do not override source defaults", () => {
    const f = fixture();
    const data = f.read();
    assert.equal(data.depth, 0);
    assert.equal(data.longitude, 0);
    assert.equal(data.latitude, 0);
    assert.equal(data.source_geometry, undefined);
    assert.equal(data.source_parameters, undefined);
    assert.equal(f.validate(), null);
});

test("blank numeric fields are not zero", () => {
    const f = fixture();
    f.values["scenario-depth"] = "";
    assert.equal(f.read().depth, null);
    assert.match(f.validate(), /depth/);
});

test("source overrides preserve zero", () => {
    const f = fixture();
    f.values["scenario-source-geometry"] = "finite";
    f.values["scenario-source-strike"] = "0";
    f.values["scenario-source-dip"] = "35";
    f.values["scenario-source-rake"] = "0";
    f.values["scenario-source-ztor"] = "0";
    assert.deepEqual(f.read().source_parameters,
        { strike: 0, dip: 35, rake: 0, ztor: 0 });
    assert.equal(f.validate(), null);
});

test("invalid coordinates and source ranges are rejected", () => {
    const f = fixture();
    f.values["scenario-latitude"] = "91";
    assert.match(f.validate(), /Longitude or latitude/);
    f.values["scenario-latitude"] = "0";
    f.values["scenario-source-dip"] = "91";
    assert.match(f.validate(), /dip/);
    f.values["scenario-source-dip"] = "35";
    f.values["scenario-source-width"] = "0";
    assert.match(f.validate(), /width/);
});

test("origin time needs an explicit timezone", () => {
    const f = fixture();
    f.values["scenario-origin-time"] = "2026-11-30T14:00:00";
    assert.match(f.validate(), /timezone/);
    f.values["scenario-origin-time"] = "2026-11-30T14:00:00+01:00";
    assert.equal(f.validate(), null);
});


test("invalid geometry is rejected", () => {
    const f = fixture();
    f.values["scenario-source-geometry"] = "automatic";
    assert.match(f.validate(), /geometry/);
});
