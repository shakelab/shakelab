"use strict";

const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const test = require("node:test");
const vm = require("node:vm");

const source = fs.readFileSync(path.resolve(
    __dirname,
    "../../../../shakelab/engineering/shakescenario/webui/static/js/models.js"
), "utf8");

function fixture() {
    const ids = [
        "model-admin-controls", "inspect-model-id", "btn-model-archive",
        "btn-model-restore", "btn-model-import", "btn-close-models",
        "model-admin-message", "model-admin-token", "import-model-id",
        "import-model-zip", "model-manager", "model-inspection"
    ];
    const elements = Object.fromEntries(ids.map(id => [id, {
        value: "", files: [], disabled: false, hidden: false,
        textContent: "", open: true,
        replaceChildren() {}, appendChild() {}
    }]));
    const calls = [];
    let catalog = {
        model_ids: ["default", "test"], archived_ids: ["old"],
        administration_enabled: true, default_model_id: "default"
    };
    const context = vm.createContext({
        document: {
            getElementById: id => elements[id],
            addEventListener() {}, createElement: () => ({})
        },
        window: {isSecureContext: true, confirm: () => true},
        getModelCatalog: async () => catalog,
        getScenarioModelIds: payload => payload.model_ids,
        inspectModel: async id => ({model_id: id}),
        changeModelAvailability: async (id, archived, token) => {
            calls.push({id, archived, token});
            catalog = {
                ...catalog, model_ids: ["default"],
                archived_ids: ["old", "test"]
            };
        },
        importModelZip: async () => { throw new Error("Unexpected import"); }
    });
    vm.runInContext(source, context);
    const run = text => vm.runInContext(text, context);
    run("modelCatalog = " + JSON.stringify(catalog));
    return {elements, calls, run};
}

test("administration controls respect catalog and secure context", () => {
    const f = fixture();
    f.elements["inspect-model-id"].value = "default";
    f.run("updateModelAdminControls()");
    assert.equal(f.elements["btn-model-archive"].disabled, true);
    assert.equal(f.elements["btn-model-restore"].disabled, true);
    f.elements["inspect-model-id"].value = "old";
    f.run("updateModelAdminControls()");
    assert.equal(f.elements["btn-model-archive"].disabled, true);
    assert.equal(f.elements["btn-model-restore"].disabled, false);
    f.run("window.isSecureContext = false; updateModelAdminControls()");
    assert.equal(f.elements["model-admin-controls"].hidden, true);
    f.run("window.isSecureContext = true; " +
        "modelCatalog.administration_enabled = false; updateModelAdminControls()");
    assert.equal(f.elements["model-admin-controls"].hidden, true);
});

test("archive clears credential and reloads catalog", async () => {
    const f = fixture();
    f.elements["inspect-model-id"].value = "test";
    f.elements["model-admin-token"].value = "test-token";
    await f.run('runModelAdmin("archive")');
    assert.deepEqual(f.calls, [
        {id: "test", archived: true, token: "test-token"}
    ]);
    assert.equal(f.elements["model-admin-token"].value, "");
    assert.equal(f.elements["model-admin-message"].textContent,
        "Model operation completed.");
    assert.equal(f.run('modelCatalog.archived_ids.includes("test")'), true);
    assert.equal(f.run("modelAdminBusy"), false);
});
