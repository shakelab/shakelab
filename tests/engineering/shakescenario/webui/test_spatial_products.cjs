"use strict";
const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const test = require("node:test");
const vm = require("node:vm");
const script = path.resolve(__dirname,
    "../../../../shakelab/engineering/shakescenario/webui/static/js/spatial.js");
function fixture() {
    const ctx = vm.createContext({document: {getElementById: () => null}});
    vm.runInContext(fs.readFileSync(script, "utf8"), ctx);
    return source => JSON.parse(JSON.stringify(vm.runInContext(source, ctx)));
}

test("reference site omitted and native products never get a grid", () => {
    const run = fixture();
    const base = {id:"field",provider:"g",imts:"PGA,SA(0.2)",domain:"model_extent",
        spacing:"0.01",margin:"0.1",bounds:"",vs30:""};
    const p = {id:"g",backend:"gmpe",field_imts:["PGA","SA-0.20"]};
    const request = run("spatialProductRequest(" + JSON.stringify(base) + "," +
        JSON.stringify(p) + ")");
    assert.deepEqual(request.mesh,
        {type:"regular",spacing_deg:.01,domain:"model_extent",margin_deg:.1});
    assert.equal(request.site, undefined);
    const imported = run("spatialProductRequest(" + JSON.stringify(base) +
        ',{id:"g",backend:"imt"})');
    assert.equal(imported.mesh, undefined);
    assert.equal(imported.site, undefined);
    assert.throws(() => run("spatialProductRequest(" +
        JSON.stringify({...base, vs30:"0"}) + "," + JSON.stringify(p) + ")"),
        /positive/);
});

test("linear and log scales preserve zero versus missing", () => {
    const run = fixture();
    assert.equal(run("spatialScale([0,null,1], 'linear').count"), 2);
    assert.equal(run("spatialScale([0,null,1], 'log').count"), 1);
    assert.equal(run("spatialScale([0,null,1], 'log').color(0)"), null);
    assert.equal(run("spatialScale([0,null,1], 'linear').color(null)"), null);
    assert.throws(() => run("spatialScale([1,2], 'log', '0', '2')"),
        /Invalid colour/);
    assert.deepEqual(run("spatialAxisEdges([1,2,4])"), [.5,1.5,3,5]);
});

test("strict grid shape and station semantics", () => {
    const run = fixture();
    const data = {id:"a",imt:"PGA",quantity:"median",kind:"field",origin:"gmpe",
        order:"C",shape:[2,2],type:"regular_grid",longitude:[13,14],
        latitude:[46,47],values:[0.1,null,0.3,0.4]};
    const product = {id:"a",kind:"field",origin:"gmpe"};
    const valid = d => run("validSpatialData(" + JSON.stringify(d) + "," +
        JSON.stringify(product) + ',"PGA","median")');
    assert.equal(valid(data), true);
    assert.equal(valid({...data,values:[0.1]}), false);
    assert.equal(valid({...data,latitude:[47,46]}), false);
    assert.equal(valid({...data,type:"station_points"}), false);
});


test("selected field-only provider contributes independent source requirements", () => {
    const ctx = vm.createContext({document: {getElementById: () => ({
        children: [{querySelector: () => ({value: "field"})}]
    })}});
    vm.runInContext(fs.readFileSync(script, "utf8"), ctx);
    const capability = {providers: [
        {id:"impact",backend:"gmpe",potentially_used:true},
        {id:"field",backend:"gmpe",potentially_used:false,
            source_inputs:{native:{missing:[]}},
            field_source_inputs:{native:{missing:["rake"]}}},
        {id:"unused",backend:"gmpe",potentially_used:false}
    ]};
    const result = JSON.parse(JSON.stringify(vm.runInContext(
        "spatialSourceCapability(" + JSON.stringify(capability) + ")", ctx)));
    assert.equal(result.providers[1].potentially_used, true);
    assert.deepEqual(result.providers[1].source_inputs.native.missing, ["rake"]);
    assert.equal(result.providers[2].potentially_used, false);
});

test("stale asynchronous product response cannot replace a newer selection", async () => {
    const pending = [];
    const elements = new Map([
        ["map-spatial-enabled",{checked:true}],
        ["map-spatial-product",{value:"a"}],
        ["map-spatial-imt",{value:"PGA"}],
        ["map-spatial-quantity",{value:"median"}],
        ["map-spatial-note",{textContent:""}],
        ["spatial-legend",{replaceChildren(){}}]
    ]);
    const ctx = vm.createContext({
        document:{getElementById:id=>elements.get(id)||null},
        map:null, API_BASE:"/api/v1", URLSearchParams,
        requestJson:()=>new Promise(resolve=>pending.push(resolve))
    });
    vm.runInContext(fs.readFileSync(script,"utf8"),ctx);
    vm.runInContext('SpatialState.jobId="job_000001"; SpatialState.products=' +
        '[{id:"a",kind:"field",origin:"gmpe"},{id:"b",kind:"field",origin:"gmpe"}]',ctx);
    const first = vm.runInContext("loadSpatialSelection()",ctx);
    elements.get("map-spatial-product").value="b";
    const second = vm.runInContext("loadSpatialSelection()",ctx);
    const data = {imt:"PGA",quantity:"median",kind:"field",origin:"gmpe",
        order:"C",shape:[1],type:"field_points",longitude:[13],latitude:[46],
        values:[0.1]};
    pending[1]({...data,id:"b"});
    await second;
    pending[0]({...data,id:"a"});
    await first;
    assert.equal(vm.runInContext("SpatialState.data.id",ctx),"b");
});
