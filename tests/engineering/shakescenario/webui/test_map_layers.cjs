"use strict";

const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const test = require("node:test");
const vm = require("node:vm");

const scripts = path.resolve(__dirname,
    "../../../../shakelab/engineering/shakescenario/webui/static/js");

function fixture() {
    const context = vm.createContext({
        document: {getElementById: () => null}
    });
    for (const name of ["state.js", "details.js", "impact.js", "map.js"]) {
        vm.runInContext(fs.readFileSync(path.join(scripts, name), "utf8"),
            context, {filename: name});
    }
    return source => vm.runInContext(source, context);
}

test("project archived vertices with correct edges and dip direction", () => {
    const run = fixture();
    run(
        'const rupture = {strike:90,dip:35,ztor_km:2,vertices:[' +
        '{longitude:13,latitude:46,elevation_m:-2000},' +
        '{longitude:13.2,latitude:46,elevation_m:-2000},' +
        '{longitude:13.2,latitude:45.9,elevation_m:-7000},' +
        '{longitude:13,latitude:45.9,elevation_m:-7000}]};' +
        'const source = {source_geometry:"finite",provider_id:"A",rupture};'
    );
    assert.equal(run("sourceProjection(source,13).upper[0][0]"), 46);
    assert.ok(Math.abs(run("sourceProjection(source,13).upper[1][1]") - 13.2) < 1e-10);
    assert.equal(run("sourceProjection(source,13).bearing"), 180);
    assert.equal(run("sourceProjection(source,13).surface"), false);
    assert.equal(run('sourceProjection({...source,rupture:{...rupture,dip:90}},13).vertical'), true);
    assert.equal(run('sourceProjection({...source,rupture:{...rupture,dip:0}},13).bearing'), null);
    assert.equal(run('sourceProjection({...source,rupture:{...rupture,ztor_km:0}},13).surface'), true);
    assert.equal(run('sourceProjection({...source,rupture:{...rupture,vertices:[]}},13)'), null);
    assert.equal(run('sourceProjection({source_geometry:"point"},13)'), null);
    assert.ok(Math.abs(run("unwrapLongitude(-179,179)") - 181) < 1e-10);
    assert.equal(run('distinctSourceProjections([source,{...source,provider_id:"B"}],13).length'), 1);
    assert.equal(run('distinctSourceProjections([source,{...source,provider_id:"B"}],13)[0].providers.join(",")'), "A,B");
    assert.equal(run('distinctSourceProjections([source,{...source,rupture:{...rupture,vertices:rupture.vertices.map(v=>({...v,longitude:v.longitude+0.1}))}}],13).length'), 2);
});

test("IMT choices separate incompatible units and missing uncertainty", () => {
    const run = fixture();
    run(
        'const assets = [' +
        '{id:"A",ground_motion:{PGA:{median:0.1,unit:"g",provider_id:"X",sigma_ln:0}}},' +
        '{id:"B",ground_motion:{PGA:{median:0.2,unit:"g",provider_id:"Y",sigma_ln:null},' +
        'PGV:{median:2,unit:"cm/s",provider_id:"Y"}}},' +
        '{id:"C",ground_motion:{PGA:{median:20,unit:"percent_g",provider_id:"Z"}}},' +
        '{id:"D",ground_motion:{PGA:{median:0.4,provider_id:"X"}}},' +
        '{id:"E",ground_motion:{PGA:{median:0.4,provider_id:"Y"}}}];' +
        'const choices=groundMotionChoices(assets);' +
        'const g=choices.find(c=>c.imt==="PGA"&&c.unit==="g");'
    );
    assert.equal(run("choices.length"), 5);
    assert.equal(run('groundMotionScale(assets,g,"median").available'), 2);
    assert.equal(run('groundMotionScale(assets,g,"median").maximum'), 0.2);
    assert.equal(run('groundMotionValue(assets[2],g,"median")'), null);
    assert.equal(run('groundMotionValue(assets[0],g,"sigma_ln")'), 0);
    assert.equal(run('groundMotionValue(assets[1],g,"sigma_ln")'), null);
    assert.notEqual(run("groundMotionColor(0,0.2)"), run("groundMotionColor(null,0.2)"));
});

test("overlay visibility is independent and preserves other layers", () => {
    const run = fixture();
    run(
        'const visible=new Set();' +
        'map={hasLayer:layer=>visible.has(layer),removeLayer:layer=>visible.delete(layer)};' +
        'const makeLayer=name=>({name,addTo(){visible.add(this)}});' +
        'for(const name of ["source","aggregated","individual","exposure","groundMotion","additional"])' +
        ' installOverlay(name,makeLayer(name));'
    );
    assert.equal(run('Array.from(visible,x=>x.name).sort().join(",")'),
        "additional,aggregated,individual,source");
    run("AppState.mapVisibility.aggregated=false;AppState.mapVisibility.groundMotion=true;syncOverlayVisibility()");
    assert.equal(run('Array.from(visible,x=>x.name).sort().join(",")'),
        "additional,groundMotion,individual,source");
    run("clearAdditionalLayer()");
    assert.equal(run('Array.from(visible,x=>x.name).sort().join(",")'),
        "groundMotion,individual,source");
});
