"use strict";

let modelInspectionGeneration = 0;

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
    const selector = document.getElementById("inspect-model-id");
    const output = document.getElementById("model-inspection");
    if (dialog.open) return;
    dialog.showModal();
    const previous = selector.value;
    const generation = ++modelInspectionGeneration;
    selector.disabled = true;
    selector.replaceChildren();
    output.textContent = "Loading models...";
    try {
        const payload = await getModels();
        if (generation !== modelInspectionGeneration || !dialog.open) return;
        const ids = getScenarioModelIds(payload);
        for (const id of ids) {
            const option = document.createElement("option");
            option.value = id;
            option.textContent = id;
            selector.appendChild(option);
        }
        if (ids.includes(previous)) selector.value = previous;
        selector.disabled = !ids.length;
        await loadModelInspection();
    } catch (error) {
        if (generation !== modelInspectionGeneration || !dialog.open) return;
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
    dialog.addEventListener("close", () => { ++modelInspectionGeneration; });
    document.getElementById("btn-close-models").addEventListener(
        "click", () => dialog.close());
}
document.addEventListener("DOMContentLoaded", bindModelManager);
