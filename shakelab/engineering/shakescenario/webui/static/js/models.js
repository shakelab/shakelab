"use strict";

let modelInspectionGeneration = 0;
let modelAdminBusy = false;
let modelCatalog = {model_ids: [], archived_ids: []};

function updateModelAdminControls() {
    const byId = id => document.getElementById(id);
    const controls = byId("model-admin-controls");
    const selector = byId("inspect-model-id");
    if (!controls || !selector) return;
    const enabled = modelCatalog.administration_enabled === true &&
        window.isSecureContext;
    controls.hidden = !enabled;
    const selected = selector.value;
    const active = modelCatalog.model_ids.includes(selected);
    const archived = modelCatalog.archived_ids.includes(selected);
    byId("btn-model-archive").disabled = modelAdminBusy || !active ||
        selected === modelCatalog.default_model_id;
    byId("btn-model-restore").disabled = modelAdminBusy || !archived;
    byId("btn-model-import").disabled = modelAdminBusy;
    byId("btn-close-models").disabled = modelAdminBusy;
}

async function runModelAdmin(action) {
    if (modelAdminBusy || !modelCatalog.administration_enabled ||
            !window.isSecureContext) return;
    const byId = id => document.getElementById(id);
    const message = byId("model-admin-message");
    const tokenField = byId("model-admin-token");
    const token = tokenField.value;
    if (!token) {
        message.textContent = "Enter the administration token.";
        return;
    }
    const selected = byId("inspect-model-id").value;
    const id = byId("import-model-id").value.trim();
    const file = byId("import-model-zip").files[0];
    if (action === "import") {
        if (!/^[A-Za-z0-9][A-Za-z0-9._-]{0,63}$/.test(id) || !file ||
                !file.name.toLowerCase().endsWith(".zip") ||
                file.size <= 0 || file.size > 128 * 1024 * 1024) {
            message.textContent = "Enter a new model ID and a valid ZIP.";
            return;
        }
    } else {
        const archive = action === "archive";
        const allowed = archive
            ? modelCatalog.model_ids.includes(selected) &&
                selected !== modelCatalog.default_model_id
            : modelCatalog.archived_ids.includes(selected);
        if (!allowed) return;
        if (!window.confirm(action + " model " + selected + "?")) return;
    }
    tokenField.value = "";
    modelAdminBusy = true;
    byId("inspect-model-id").disabled = true;
    updateModelAdminControls();
    message.textContent = "Processing model operation...";
    try {
        if (action === "import") {
            await importModelZip(id, file, token);
            byId("import-model-id").value = "";
            byId("import-model-zip").value = "";
        } else {
            await changeModelAvailability(selected, action === "archive", token);
        }
        message.textContent = "Model operation completed.";
        await refreshModelCatalog(action === "import" ? id : selected);
    } catch (error) {
        message.textContent = error.message;
        await refreshModelCatalog(selected);
    } finally {
        modelAdminBusy = false;
        byId("inspect-model-id").disabled =
            !modelCatalog.model_ids.length && !modelCatalog.archived_ids.length;
        updateModelAdminControls();
    }
}

function modelInspectionText(model) {
    const revision = model.revision || {};
    const lines = [
        "Model: " + model.model_id,
        "Fingerprint (SHA-256): " + (revision.fingerprint || "Unavailable"),
        "Files: " + (revision.file_count ?? "Unknown"),
        "Bundle size: " + (Number.isFinite(revision.size_bytes)
            ? (revision.size_bytes / 1048576).toFixed(2) + " MiB" : "Unknown"),
        "Geometry: " + (revision.geometry_sha256 ? "Included" : "Asset points"),
        "Identity scope: local bundle files only.",
        "",
        "Ground-motion providers"
    ];
    for (const provider of model.providers || []) {
        lines.push("", provider.id + " — " +
            (provider.gmpe_name || provider.backend) +
            (provider.default ? " (default)" : "") +
            (provider.potentially_used === false ? " (not assigned)" : ""));
        if (provider.backend === "gmpe") {
            lines.push("Geometry: " + provider.source_geometry);
            lines.push("Scaling: " + (provider.source_scaling
                ? JSON.stringify(provider.source_scaling) : "Not configured"));
            lines.push("Source defaults: " +
                JSON.stringify(provider.source_parameters || {}));
            for (const key of ["rupture", "site", "distance"]) {
                const requirements = provider.requirements?.[key];
                if (requirements) {
                    lines.push(key + " — required: " +
                        (requirements.required.join(", ") || "none"));
                    if (requirements.optional.length) lines.push(
                        key + " — optional: " + requirements.optional.join(", "));
                }
            }
        }
    }
    return lines.join("\n");
}

async function loadModelInspection() {
    const dialog = document.getElementById("model-manager");
    const selector = document.getElementById("inspect-model-id");
    const output = document.getElementById("model-inspection");
    const generation = ++modelInspectionGeneration;
    updateModelAdminControls();
    const modelId = selector.value;
    if (!modelId) {
        output.textContent = "No model selected.";
        return;
    }
    output.textContent = "Inspecting model...";
    try {
        const model = await inspectModel(modelId);
        if (generation !== modelInspectionGeneration || !dialog.open) return;
        if (model.model_id !== modelId) throw new Error("Unexpected model ID.");
        output.textContent = modelInspectionText(model);
    } catch (error) {
        if (generation !== modelInspectionGeneration || !dialog.open) return;
        output.textContent = "Inspection unavailable: " + error.message;
    }
}

async function openModelManager() {
    const dialog = document.getElementById("model-manager");
    if (dialog.open) return;
    dialog.showModal();
    document.getElementById("model-admin-message").textContent = "";
    await refreshModelCatalog();
}

async function refreshModelCatalog(preferred = null) {
    const dialog = document.getElementById("model-manager");
    const selector = document.getElementById("inspect-model-id");
    const output = document.getElementById("model-inspection");
    const previous = preferred || selector.value;
    modelCatalog = {model_ids: [], archived_ids: []};
    updateModelAdminControls();
    const generation = ++modelInspectionGeneration;
    selector.disabled = true;
    selector.replaceChildren();
    output.textContent = "Loading models...";
    try {
        let payload;
        try {
            payload = await getModelCatalog();
        } catch (error) {
            // Older servers retain read-only inspection.
            payload = await getModels();
        }
        if (generation !== modelInspectionGeneration || !dialog.open) return;
        modelCatalog = {
            model_ids: getScenarioModelIds(payload),
            archived_ids: Array.isArray(payload.archived_ids)
                ? payload.archived_ids : [],
            administration_enabled: payload.administration_enabled === true,
            default_model_id: payload.default_model_id
        };
        const ids = [...modelCatalog.model_ids, ...modelCatalog.archived_ids];
        for (const id of ids) {
            const option = document.createElement("option");
            option.value = id;
            option.textContent = id +
                (modelCatalog.archived_ids.includes(id) ? " (archived)" : "");
            selector.appendChild(option);
        }
        if (ids.includes(previous)) selector.value = previous;
        selector.disabled = modelAdminBusy || !ids.length;
        updateModelAdminControls();
        await loadModelInspection();
    } catch (error) {
        if (generation !== modelInspectionGeneration || !dialog.open) return;
        modelCatalog = {model_ids: [], archived_ids: []};
        updateModelAdminControls();
        output.textContent = "Model list unavailable: " + error.message;
    }
}

function bindModelManager() {
    const dialog = document.getElementById("model-manager");
    const button = document.getElementById("btn-models");
    const selector = document.getElementById("inspect-model-id");
    if (!dialog || !button || !selector) return;
    button.addEventListener("click", openModelManager);
    selector.addEventListener("change", loadModelInspection);
    dialog.addEventListener("cancel", event => {
        if (modelAdminBusy) event.preventDefault();
    });
    dialog.addEventListener("close", () => {
        ++modelInspectionGeneration;
        document.getElementById("model-admin-token").value = "";
    });
    for (const action of ["import", "archive", "restore"]) {
        document.getElementById("btn-model-" + action).addEventListener(
            "click", () => runModelAdmin(action));
    }
    document.getElementById("btn-close-models").addEventListener(
        "click", () => dialog.close());
}
document.addEventListener("DOMContentLoaded", bindModelManager);
