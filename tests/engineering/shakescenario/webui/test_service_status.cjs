"use strict";

// Optional development checks using only the Node.js standard library.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const test = require("node:test");
const vm = require("node:vm");

const scripts = path.resolve(
    __dirname, "../../../../shakelab/engineering/shakescenario/webui/static/js"
);

function makeContext(responses) {
    const elements = new Map([
        "backend-status", "server-status", "archive-status",
        "selected-scenario", "btn-new-run", "btn-submit-scenario",
        "new-scenario-message", "submission-feedback", "header-server-status",
        "run-heading", "run-overview", "run-error"
    ].map((id) => [id, { textContent: "", disabled: false, dataset: {} }]));
    const requests = [];
    const context = vm.createContext({
        document: {
            getElementById: (id) => elements.get(id) || null,
            addEventListener: () => {}
        },
        console: { warn() {}, error() {} },
        fetch: async (url, options) => {
            requests.push({ url, options });
            const response = responses[url];
            if (response instanceof Error) {
                throw response;
            }
            if (!response) {
                throw new Error("Unexpected request: " + url);
            }
            return {
                ok: response.status >= 200 && response.status < 300,
                status: response.status,
                json: async () => response.body
            };
        },
        CONFIG: { autoSelectLatest: false },
        applyFilters: (runs) => runs,
        renderArchive: () => {},
        updateModelFilter: () => {},
        resetArchivePage: () => {},
        clearImpactSummary: () => {},
        renderImpactSummary: () => {},
        highlightSelectedRun: () => {},
        clearDetails: () => {},
        renderDetails: () => {},
        clearImpact: () => {},
        clearScenarioLayer: () => {},
        clearAssetHighlight: () => {},
        clearEpicenter: () => {},
        setEpicenter: () => {},
        setLegend: () => {},
        setActionButtonsEnabled: () => {},
        clearAdditionalLayer: () => {},
        updateMapLegend: () => {},
        updateGroundMotionLayers: () => {},
        restoreAssetHighlight: () => {},
        renderSelectedAsset: () => {},
        setScenarioLayer: () => {},
        renderImpactAssets: () => {},
        configureDamageControls: () => {},
        damageMetricLabel: () => "Damage"
    });
    for (const name of ["api.js", "state.js", "app.js", "scenario.js"]) {
        vm.runInContext(fs.readFileSync(path.join(scripts, name), "utf8"),
            context, { filename: name });
    }
    return {
        elements,
        requests,
        run: (source) => vm.runInContext(source, context)
    };
}

const online = { status: 200, body: { status: "online" } };
const offline = { status: 503, body: { status: "offline" } };

test("Flask and TCP verified, then offline and recovered", async () => {
    const responses = {
        "/api/v1/status": online,
        "/api/v1/server": online
    };
    const ctx = makeContext(responses);
    await ctx.run("loadStatus()");
    assert.equal(ctx.elements.get("backend-status").textContent,
        "WebUI: online");
    assert.equal(ctx.elements.get("server-status").textContent,
        "Calculation server: online");
    assert.equal(ctx.elements.get("btn-new-run").disabled, false);
    assert.equal(ctx.elements.get("btn-submit-scenario").disabled, false);
    assert.ok(ctx.requests.every((r) => r.options.cache === "no-store"));

    responses["/api/v1/server"] = offline;
    await ctx.run("loadStatus()");
    assert.equal(ctx.elements.get("backend-status").textContent,
        "WebUI: online");
    assert.equal(ctx.elements.get("server-status").textContent,
        "Calculation server: offline");
    assert.equal(ctx.elements.get("btn-new-run").disabled, true);
    assert.equal(ctx.elements.get("btn-submit-scenario").disabled, true);

    responses["/api/v1/server"] = online;
    await ctx.run("loadStatus()");
    assert.equal(ctx.elements.get("btn-new-run").disabled, false);
});

test("WebUI request failure cannot establish TCP status", async () => {
    const ctx = makeContext({
        "/api/v1/status": new Error("network error")
    });
    await ctx.run("loadStatus()");
    assert.equal(ctx.elements.get("backend-status").textContent,
        "WebUI: unavailable");
    assert.equal(ctx.elements.get("server-status").textContent,
        "Calculation server: unknown");
    assert.equal(ctx.elements.get("btn-new-run").disabled, true);
    assert.equal(ctx.requests.length, 1);
});

test("TCP status request failure is not an explicit offline reply",
    async () => {
        const ctx = makeContext({
            "/api/v1/status": online,
            "/api/v1/server": { status: 503, body: null }
        });
        await ctx.run("loadStatus()");
        assert.equal(ctx.elements.get("server-status").textContent,
            "Calculation server: unknown");
        assert.equal(ctx.elements.get("btn-new-run").disabled, true);
    }
);

test("filesystem archive remains available when TCP is offline",
    async () => {
        const ctx = makeContext({
            "/api/v1/status": online,
            "/api/v1/server": offline,
            "/api/v1/runs": {
                status: 200,
                body: { registry_available: false, runs: [
                    { job_id: "job_000001", status: "completed" }
                ] }
            }
        });
        await ctx.run("loadStatus()");
        await ctx.run("loadRuns()");
        assert.equal(ctx.elements.get("archive-status").textContent,
            "Archive: filesystem only");
        assert.equal(ctx.run("AppState.runs.length"), 1);
        assert.equal(ctx.elements.get("btn-new-run").disabled, true);
    }
);

test("registry and archive failures have distinct indicators", async () => {
    const responses = {
        "/api/v1/runs": {
            status: 200, body: { registry_available: true, runs: [] }
        }
    };
    const ctx = makeContext(responses);
    await ctx.run("loadRuns()");
    assert.equal(ctx.elements.get("archive-status").textContent,
        "Archive: registry verified");
    responses["/api/v1/runs"] = new Error("network error");
    await ctx.run("loadRuns()");
    assert.equal(ctx.elements.get("archive-status").textContent,
        "Archive: unavailable");
});

test("submission is guarded even if triggered programmatically", async () => {
    const ctx = makeContext({});
    await ctx.run("handleScenarioSubmit({ preventDefault() {} })");
    assert.match(ctx.elements.get("new-scenario-message").textContent,
        /Calculation service unavailable/);
    assert.equal(ctx.requests.length, 0);
});

test("concurrent submission is suppressed and accepted job selected",
    async () => {
        const ctx = makeContext({});
        ctx.run(`
            setBackendStatus("online");
            setServerStatus({status: "online"});
            readScenarioForm = () => ({ model_id: "test" });
            validateScenarioPayload = () => null;
            let calls = 0, selected = null, resolveSubmit;
            submitScenario = () => {
                calls++;
                return new Promise(resolve => { resolveSubmit = resolve; });
            };
            loadRuns = async id => { selected = id; };
        `);
        const first = ctx.run("handleScenarioSubmit({preventDefault() {}})");
        await ctx.run("handleScenarioSubmit({preventDefault() {}})");
        assert.equal(ctx.run("calls"), 1);
        assert.equal(ctx.elements.get("btn-submit-scenario").disabled, true);
        ctx.run("resolveSubmit({job_id: 42, status: 'queued'})");
        await first;
        assert.equal(ctx.run("selected"), "job_000042");
        assert.equal(ctx.elements.get("btn-submit-scenario").disabled, false);
        assert.match(ctx.elements.get("submission-feedback").textContent,
            /job_000042/);
    }
);

test("unconfirmed submission is not retried automatically", async () => {
    const ctx = makeContext({});
    ctx.run(`
        setBackendStatus("online");
        setServerStatus({status: "online"});
        readScenarioForm = () => ({ model_id: "test" });
        validateScenarioPayload = () => null;
        let calls = 0, refreshed = false;
        submitScenario = async () => { calls++; throw new Error("Network"); };
        loadRuns = async () => { refreshed = true; };
    `);
    await ctx.run("handleScenarioSubmit({preventDefault() {}})");
    assert.equal(ctx.run("calls"), 1);
    assert.equal(ctx.run("refreshed"), false);
    assert.equal(ctx.run("AppState.submittingScenario"), false);
    assert.match(ctx.elements.get("new-scenario-message").textContent,
        /Check the archive before retrying/);
});

test("multipart submission leaves boundary generation to the browser",
    async () => {
        const ctx = makeContext({
            "/api/v1/scenarios": {
                status: 202, body: {job_id: 1, status: "queued"}
            }
        });
        ctx.run(`
            class FormData {
                constructor() { this.parts = []; }
                append(key, value) { this.parts.push([key, value]); }
            }
        `);
        await ctx.run(`submitScenario({model_id: "test"},
            {kind: "imt", file: {name: "test.json"}})`);
        const request = ctx.requests[0];
        assert.equal(request.options.method, "POST");
        assert.equal(request.options.headers["Content-Type"], undefined);
        assert.equal(request.options.body.parts[0][0], "scenario");
        assert.equal(request.options.body.parts[0][1], '{"model_id":"test"}');
        assert.equal(request.options.body.parts[1][0], "imt_file");
    }
);


test("confirmed source rejection keeps form open without retry warning",
    async () => {
        const ctx = makeContext({});
        ctx.run(`
            setBackendStatus("online");
            setServerStatus({status: "online"});
            readScenarioForm = () => ({ model_id: "test" });
            validateScenarioPayload = () => null;
            let calls = 0, refreshed = false;
            submitScenario = async () => {
                calls++;
                const error = new Error("Provider finite: missing strike.");
                error.httpStatus = 422;
                error.payload = {error: "source_validation_failed"};
                throw error;
            };
            loadRuns = async () => { refreshed = true; };
        `);
        await ctx.run("handleScenarioSubmit({preventDefault() {}})");
        assert.equal(ctx.run("calls"), 1);
        assert.equal(ctx.run("refreshed"), false);
        assert.equal(ctx.run("AppState.submittingScenario"), false);
        const message = ctx.elements.get("new-scenario-message").textContent;
        assert.match(message, /missing strike/);
        assert.doesNotMatch(message, /Check the archive/);
    }
);


const runA = "job_000001";
const runB = "job_000002";
const summary = (job_id, status) => ({
    job_id, status, status_source: "server", registered: true,
    has_run_directory: true, event: {latitude: 46, longitude: 13}
});
const archive = (...runs) => ({
    status: 200, body: {registry_available: true, runs}
});
const response = body => ({status: 200, body});

test("queued selection waits for completion before requesting artifacts",
    async () => {
        const queued = summary(runA, "queued");
        const completed = summary(runA, "completed");
        const base = "/api/v1/runs/" + runA;
        const responses = {
            "/api/v1/runs": archive(queued),
            [base]: response(queued),
            [base + "/layers"]: response({layers: [{name: "damage"}]}),
            [base + "/impact-assets"]: response({assets: [{id: "A"}]}),
            [base + "/impact-summary"]: response({
                asset_count: 1, total_units: 2,
                damage_scale: {levels: ["D0"]}, expected_counts: {D0: 2}
            }),
            [base + "/layer/damage"]: response({
                type: "FeatureCollection", features: []
            })
        };
        const ctx = makeContext(responses);
        await ctx.run(`selectRun("${runA}")`);
        assert.equal(ctx.requests.length, 1);
        assert.equal(ctx.run("AppState.selectedRun.status"), "queued");
        responses[base] = response(completed);
        responses["/api/v1/runs"] = archive(completed);
        await ctx.run("loadRuns()");
        assert.equal(ctx.run("AppState.selectedRun.status"), "completed");
        assert.equal(ctx.run("AppState.impactAssets.length"), 1);
        assert.equal(ctx.requests.filter(r =>
            r.url.endsWith("/layer/damage")).length, 1);
        const before = ctx.requests.length;
        await ctx.run("loadRuns()");
        assert.equal(ctx.requests.length, before + 1);
    }
);

test("refresh preserves historical selection and last known archive",
    async () => {
        const selected = summary(runA, "completed");
        const responses = {
            "/api/v1/runs": archive(summary(runB, "completed"), selected)
        };
        const ctx = makeContext(responses);
        ctx.run(`setSelectedRun(${JSON.stringify(selected)});
            CONFIG.autoSelectLatest = true;`);
        await ctx.run("loadRuns()");
        assert.equal(ctx.run("AppState.selectedRunId"), runA);
        assert.equal(ctx.requests.length, 1);
        responses["/api/v1/runs"] = new Error("offline");
        await ctx.run("loadRuns()");
        assert.equal(ctx.run("AppState.selectedRunId"), runA);
        assert.equal(ctx.run("AppState.runs.length"), 2);
        assert.equal(ctx.run("AppState.archiveStatus"), "unavailable");
        responses["/api/v1/runs"] = archive(summary(runB, "completed"));
        await ctx.run("loadRuns()");
        assert.equal(ctx.run("AppState.selectedRunId"), null);
    }
);

test("late detail response cannot replace a newer selection", async () => {
    const ctx = makeContext({});
    ctx.run(`
        let resolveOld;
        getRun = id => id === "${runA}"
            ? new Promise(resolve => {resolveOld = resolve;})
            : Promise.resolve({job_id: id, status: "running"});
    `);
    const old = ctx.run(`selectRun("${runA}")`);
    await ctx.run(`selectRun("${runB}")`);
    ctx.run(`resolveOld({job_id: "${runA}", status: "completed"})`);
    await old;
    assert.equal(ctx.run("AppState.selectedRunId"), runB);
    assert.equal(ctx.run("AppState.selectedRun.status"), "running");
    assert.equal(ctx.requests.length, 0);
});

test("late additional layer response cannot overwrite a newer layer", async () => {
    const ctx = makeContext({});
    ctx.run(`
        setSelectedRun({job_id: "${runA}", status: "completed"});
        setAvailableLayers([{name: "damage"}, {name: "other"}, {name: "third"}]);
        setSelectedLayer("other");
        let resolveOld, rendered = [];
        getRunLayer = (id, name) => name === "other"
            ? new Promise(resolve => {resolveOld = resolve;})
            : Promise.resolve({type: "FeatureCollection", features: []});
        setScenarioLayer = (data, options) => rendered.push(options.layerName);
    `);
    const old = ctx.run(`loadAdditionalLayer("${runA}")`);
    await ctx.run('handleLayerChange({target:{value:"third"}})');
    ctx.run('resolveOld({type:"FeatureCollection",features:[]})');
    await old;
    assert.equal(ctx.run("rendered.join(',')"), "third");
});

test("damage and supplementary overlays load independently", async () => {
    const ctx = makeContext({});
    ctx.run(`
        setSelectedRun({job_id: "${runA}", status: "completed"});
        setAvailableLayers([{name: "damage"}, {name: "other"}]);
        let resolveDamage, rendered = [];
        getRunLayer = (id, name) => name === "damage"
            ? new Promise(resolve => {resolveDamage = resolve;})
            : Promise.resolve({type: "FeatureCollection", features: []});
        setScenarioLayer = (data, options) => rendered.push(options.layerName);
    `);
    const pending = ctx.run(`loadDamageLayer("${runA}")`);
    await ctx.run('handleLayerChange({target:{value:"other"}})');
    ctx.run('resolveDamage({type:"FeatureCollection",features:[]})');
    await pending;
    assert.equal(ctx.run("rendered.join(',')"), "other,damage");
    assert.equal(ctx.run("damageExportReady"), true);
});

test("polling selects active cadence and skips hidden tabs", async () => {
    const ctx = makeContext({});
    ctx.run(`
        let delay, scheduled, refreshes = 0;
        CONFIG.refreshInterval = 30000;
        CONFIG.activeRefreshInterval = 5000;
        const setTimeout = (callback, ms) => {
            scheduled = callback; delay = ms; return 1;
        };
        const clearTimeout = () => {};
        refreshApplication = async () => {refreshes++;};
        setRuns([{job_id: "${runA}", status: "running"}]);
        scheduleRefresh();
    `);
    assert.equal(ctx.run("delay"), 5000);
    ctx.run("document.hidden = true;");
    await ctx.run("scheduled()");
    assert.equal(ctx.run("refreshes"), 0);
    ctx.run('document.hidden = false; setRuns([]);');
    await ctx.run("scheduled()");
    assert.equal(ctx.run("refreshes"), 1);
    assert.equal(ctx.run("delay"), 30000);
});


test("missing aggregate summary does not hide completed asset results",
    async () => {
        const base = "/api/v1/runs/" + runA;
        const ctx = makeContext({
            [base]: response(summary(runA, "completed")),
            [base + "/layers"]: response({layers: []}),
            [base + "/impact-assets"]: response({assets: [{id: "A"}]}),
            [base + "/impact-summary"]: {status: 404, body: {
                error: "artifact_not_found"
            }}
        });
        ctx.run(`
            let summaryMessage = "";
            clearImpactSummary = message => {summaryMessage = message;};
        `);
        await ctx.run(`selectRun("${runA}")`);
        assert.equal(ctx.run("AppState.impactAssets.length"), 1);
        assert.match(ctx.run("summaryMessage"), /not available/);
    }
);

test("late aggregate response cannot replace newer scenario", async () => {
    const ctx = makeContext({});
    ctx.run(`
        setSelectedRun({job_id: "${runA}", status: "completed"});
        let resolveOld, rendered = false;
        getRunImpactSummary = () => new Promise(resolve => {
            resolveOld = resolve;
        });
        renderImpactSummary = () => {rendered = true;};
        getRun = id => Promise.resolve({job_id: id, status: "running"});
    `);
    const old = ctx.run(`loadImpactSummary("${runA}", selectionGeneration)`);
    await ctx.run(`selectRun("${runB}")`);
    ctx.run("resolveOld({asset_count: 2})");
    await old;
    assert.equal(ctx.run("rendered"), false);
});


test("header service indicator distinguishes online, offline and unknown",
    async () => {
        const responses = {
            "/api/v1/status": online, "/api/v1/server": online
        };
        const ctx = makeContext(responses);
        await ctx.run("loadStatus()");
        const indicator = ctx.elements.get("header-server-status");
        assert.equal(indicator.dataset.status, "online");
        responses["/api/v1/server"] = offline;
        await ctx.run("loadStatus()");
        assert.equal(indicator.dataset.status, "offline");
        responses["/api/v1/status"] = new Error("offline");
        await ctx.run("loadStatus()");
        assert.equal(indicator.dataset.status, "unknown");
    }
);

test("damage export survives switching the visible thematic layer", async () => {
    const ctx = makeContext({});
    ctx.run(`
        setSelectedRun({job_id: "job_000001", status: "completed"});
        setAvailableLayers([{name: "damage"}, {name: "other"}]);
        getRunLayer = async () => ({type:"FeatureCollection",features:[]});
        let actions;
        setActionButtonsEnabled = (...args) => {actions = args;};
        impactResultsReady = true;
    `);
    await ctx.run('loadDamageLayer("job_000001")');
    assert.equal(ctx.run("actions.join(',')"), "true,true");
    await ctx.run('handleLayerChange({target:{value:"other"}})');
    assert.equal(ctx.run("actions.join(',')"), "true,true");
});

test("stale damage export check cannot enable another run", async () => {
    const ctx = makeContext({});
    ctx.run(`
        setSelectedRun({job_id: "job_000001", status: "completed"});
        let resolveDamage;
        getRunLayer = () => new Promise(resolve => {resolveDamage = resolve;});
        getRun = id => Promise.resolve({job_id:id,status:"running"});
    `);
    const old = ctx.run('getVerifiedDamageLayer("job_000001", selectionGeneration)');
    await ctx.run('selectRun("job_000002")');
    ctx.run('resolveDamage({type:"FeatureCollection",features:[]})');
    await old;
    assert.equal(ctx.run("damageExportReady"), false);
});
