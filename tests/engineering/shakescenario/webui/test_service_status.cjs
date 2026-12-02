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
        "new-scenario-message", "submission-feedback"
    ].map((id) => [id, { textContent: "", disabled: false }]));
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
        clearDetails: () => {},
        clearImpact: () => {}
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
