"use strict";

function formatUtcNow() {
    return new Date().toISOString().replace(/\.\d{3}Z$/, "Z");
}

function getScenarioModelIds(payload) {
    if (!payload) {
        return [];
    }

    if (Array.isArray(payload)) {
        return payload;
    }

    if (Array.isArray(payload.model_ids)) {
        return payload.model_ids;
    }

    if (
        payload.models &&
        Array.isArray(payload.models.model_ids)
    ) {
        return payload.models.model_ids;
    }

    return [];
}

let scenarioCapabilities = {};
const MAX_SCENARIO_PRODUCT_BYTES = 128 * 1024 * 1024;

function availableProductKinds(capability) {
    const providers = capability?.providers;
    if (!Array.isArray(providers)) {
        return [];
    }
    return ["imt", "shakemap"].filter(kind =>
        providers.filter(provider => provider.backend === kind).length === 1
    );
}

function updateProductConfiguration() {
    const model = document.getElementById("scenario-model");
    const selector = document.getElementById("scenario-product-kind");
    const file = document.getElementById("scenario-product-file");
    const info = document.getElementById("scenario-product-info");
    if (!model || !selector || !file || !info) {
        return;
    }
    const kinds = availableProductKinds(scenarioCapabilities[model.value]);
    for (const option of selector.options) {
        option.disabled = option.value !== "" && !kinds.includes(option.value);
    }
    if (selector.value && !kinds.includes(selector.value)) {
        selector.value = "";
    }
    if (file.dataset.kind !== selector.value) {
        file.value = "";
        file.dataset.kind = selector.value;
    }
    file.disabled = !selector.value;
    file.accept = selector.value === "imt" ? ".json" : ".zip";
    info.textContent = kinds.length
        ? "Available uploads: " + kinds.join(", ") +
          ". One product, at most 128 MiB. The server verifies coverage."
        : "No unambiguous upload provider verified for this model.";
}

function validateScenarioProduct(kind, file) {
    if (!["imt", "shakemap"].includes(kind)) {
        return "Invalid product type.";
    }
    if (!file || !Number.isFinite(file.size) || file.size <= 0) {
        return "Select a nonempty product file.";
    }
    if (file.size > MAX_SCENARIO_PRODUCT_BYTES) {
        return "Product exceeds 128 MiB.";
    }
    const extension = kind === "imt" ? ".json" : ".zip";
    if (!file.name.toLowerCase().endsWith(extension)) {
        return `Expected a ${extension} file.`;
    }
    return null;
}

function setSubmissionFeedback(message) {
    const element = document.getElementById("submission-feedback");
    if (element) {
        element.textContent = message;
    }
}

function getSourceConfiguration(capability, geometry) {
    if (!capability || !Array.isArray(capability.providers)) {
        return "Provider settings not verified. Check the model configuration.";
    }
    const providers = capability.providers.filter(p => p.backend === "gmpe");
    if (!providers.length) {
        return "No GMPE provider configured. Source geometry overrides " +
            "do not construct a rupture for imported ground-motion products.";
    }
    return providers.map((provider) => {
        const mode = geometry || provider.source_geometry;
        const params = provider.source_parameters || {};
        const defaults = Object.entries(params).map(([key, value]) =>
            `${key} = ${value}`).join(", ");
        let message = `${provider.id}: ${mode}`;
        if (mode === "finite") {
            if (provider.source_scaling) {
                const scaling = provider.source_scaling;
                message += ` – automatic construction configured (${scaling.model}, ` +
                    `style: ${scaling.style}, epsilon: ${scaling.epsilon})`;
                if (Object.hasOwn(params, "area") ||
                        (Object.hasOwn(params, "length") &&
                         Object.hasOwn(params, "width"))) {
                    message += "; explicit model size may bypass scaling";
                }
                if (!["length", "width", "aspect_ratio"].some(
                    key => Object.hasOwn(params, key)
                )) {
                    message += "; shape constraint may be required";
                }
            } else {
                message += " – explicit geometry; scaling not configured";
            }
        }
        return message + (defaults ? `. Model defaults: ${defaults}.` : ".");
    }).join("\n");
}

function updateSourceConfiguration() {
    const model = document.getElementById("scenario-model");
    const geometry = document.getElementById("scenario-source-geometry");
    const info = document.getElementById("scenario-source-info");
    if (model && geometry && info) {
        info.textContent = getSourceConfiguration(
            scenarioCapabilities[model.value], geometry.value
        );
    }
    updateProductConfiguration();
}

function setScenarioMessage(text, cssClass = "") {
    const message = document.getElementById("new-scenario-message");

    if (!message) {
        return;
    }

    message.textContent = text || "";
    message.className = `form-message ${cssClass}`.trim();
}

async function populateScenarioModels() {
    const selector = document.getElementById("scenario-model");

    if (!selector) {
        return;
    }

    scenarioCapabilities = {};
    selector.innerHTML = `
        <option value="">Loading models...</option>
    `;
    updateSourceConfiguration();

    try {
        const payload = await getModels();
        const modelIds = getScenarioModelIds(payload);
        scenarioCapabilities = payload?.capabilities || {};

        if (modelIds.length === 0) {
            selector.innerHTML = `
                <option value="">No models available</option>
            `;
            return;
        }

        selector.replaceChildren();
        for (const modelId of modelIds) {
            const option = document.createElement("option");
            option.value = modelId;
            option.textContent = modelId;
            selector.appendChild(option);
        }
        updateSourceConfiguration();

    } catch (error) {
        selector.innerHTML = `
            <option value="">Unable to load models</option>
        `;

        setScenarioMessage(error.message, "error");
    }
}

function resetScenarioForm() {
    const originTime = document.getElementById("scenario-origin-time");

    if (originTime && !originTime.value) {
        originTime.value = formatUtcNow();
    }

    setScenarioMessage("");
}

async function openNewScenarioDialog() {
    if (AppState.submittingScenario || !isCalculationAvailable()) {
        return;
    }

    const modal = document.getElementById("new-scenario-modal");

    if (!modal) {
        return;
    }

    resetScenarioForm();
    modal.classList.remove("hidden");

    await populateScenarioModels();
}

function closeNewScenarioDialog() {
    if (AppState.submittingScenario) {
        return;
    }
    const modal = document.getElementById("new-scenario-modal");

    if (!modal) {
        return;
    }

    modal.classList.add("hidden");
    setScenarioMessage("");
}

const SOURCE_FIELDS = [
    "strike", "dip", "rake", "length", "width", "ztor",
    "along_fraction", "down_fraction", "area", "aspect_ratio",
    "upper_seismogenic_depth", "lower_seismogenic_depth"
];

function readScenarioForm() {
    const value = (id) => document.getElementById(id).value.trim();
    const number = (id) => {
        const input = value(id);
        return input === "" ? null : Number(input);
    };
    const payload = {
        tag: value("scenario-tag"),
        model_id: value("scenario-model"),
        origin_time: value("scenario-origin-time"),
        event_id: value("scenario-event-id"),
        magnitude: number("scenario-magnitude"),
        longitude: number("scenario-longitude"),
        latitude: number("scenario-latitude"),
        depth: number("scenario-depth")
    };
    const geometry = value("scenario-source-geometry");
    if (geometry) {
        payload.source_geometry = geometry;
    }
    const parameters = {};
    for (const name of SOURCE_FIELDS) {
        const input = number("scenario-source-" + name);
        if (input !== null) {
            parameters[name] = input;
        }
    }
    // A fully specified expert rectangle supersedes inherited size/shape.
    // Other model constraints (e.g. depth bounds) remain in force.
    if (parameters.length > 0 && parameters.width > 0) {
        if (!Object.hasOwn(parameters, "aspect_ratio")) {
            parameters.aspect_ratio = parameters.length / parameters.width;
        }
        if (!Object.hasOwn(parameters, "area")) {
            parameters.area = parameters.length * parameters.width;
        }
    }
    if (Object.keys(parameters).length) {
        payload.source_parameters = parameters;
    }
    return payload;
}

function validateScenarioPayload(payload) {
    if (!payload.model_id) {
        return "Select a model.";
    }
    for (const key of ["magnitude", "longitude", "latitude", "depth"]) {
        if (!Number.isFinite(payload[key])) {
            return `Missing or invalid field: ${key}`;
        }
    }
    if (Math.abs(payload.longitude) > 180 ||
            Math.abs(payload.latitude) > 90) {
        return "Longitude or latitude is outside its valid range.";
    }
    if (!Number.isFinite(payload.depth * 1000)) {
        return "Depth in metres must be finite.";
    }
    if (payload.origin_time &&
            (!/^\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}(\.\d{1,6})?(Z|[+-]\d{2}:\d{2})$/.test(payload.origin_time)
            || !Number.isFinite(Date.parse(payload.origin_time)))) {
        return "Use an ISO-8601 origin time with timezone.";
    }
    if (payload.source_geometry &&
            !["native", "point", "finite"].includes(payload.source_geometry)) {
        return "Invalid source geometry.";
    }
    const bounds = {
        strike: [0, 360], dip: [0, 90], rake: [-180, 180],
        along_fraction: [0, 1], down_fraction: [0, 1]
    };
    for (const [name, value] of Object.entries(
        payload.source_parameters || {}
    )) {
        if (!Number.isFinite(value)) {
            return `Invalid source parameter: ${name}`;
        }
        if (bounds[name] &&
                (value < bounds[name][0] || value > bounds[name][1])) {
            return `Source parameter outside its range: ${name}`;
        }
        if (["length", "width", "area", "aspect_ratio"].includes(name) &&
                value <= 0) {
            return `Source parameter must be positive: ${name}`;
        }
        if (["ztor", "upper_seismogenic_depth",
            "lower_seismogenic_depth"].includes(name) && value < 0) {
            return `Source parameter must be nonnegative: ${name}`;
        }
    }
    return null;
}

async function handleScenarioSubmit(event) {
    event.preventDefault();

    if (AppState.submittingScenario) {
        return;
    }
    if (!isCalculationAvailable()) {
        setScenarioMessage(
            "Calculation service unavailable. Refresh before submitting.",
            "error"
        );
        return;
    }

    const payload = readScenarioForm();
    const error = validateScenarioPayload(payload);

    if (error) {
        setScenarioMessage(error, "error");
        return;
    }

    const kind = document.getElementById("scenario-product-kind")?.value;
    const file = document.getElementById("scenario-product-file")?.files?.[0];
    let product = null;
    if (kind) {
        if (!availableProductKinds(
            scenarioCapabilities[payload.model_id]
        ).includes(kind)) {
            setScenarioMessage("No unique matching upload provider.", "error");
            return;
        }
        const productError = validateScenarioProduct(kind, file);
        if (productError) {
            setScenarioMessage(productError, "error");
            return;
        }
        product = { kind, file };
    }

    AppState.submittingScenario = true;
    updateFooter();
    setScenarioMessage(product
        ? "Uploading product and submitting scenario..."
        : "Submitting scenario...");
    let runId;

    try {
        const response = await submitScenario(payload, product);
        if (!Number.isSafeInteger(response?.job_id) || response.job_id <= 0) {
            throw new Error("Missing or invalid job ID.");
        }
        runId = "job_" + String(response.job_id).padStart(6, "0");
    } catch (submitError) {
        const fields = submitError.payload?.fields;
        let message = fields
            ? Object.entries(fields).map(([field, reason]) =>
                `${field}: ${reason}`).join("; ")
            : submitError.message;
        if (![400, 413].includes(submitError.httpStatus)) {
            message += " Check the archive before retrying; no automatic retry.";
            setSubmissionFeedback(message);
        }
        setScenarioMessage(message, "error");
        return;
    } finally {
        AppState.submittingScenario = false;
        updateFooter();
    }

    setSubmissionFeedback(`Scenario accepted: ${runId}`);
    const form = document.getElementById("new-scenario-form");
    if (form) {
        form.reset();
    }
    updateProductConfiguration();
    closeNewScenarioDialog();
    await loadRuns(runId);
}

function bindNewScenarioDialog() {
    const newButton = document.getElementById("btn-new-run");
    const closeButton = document.getElementById("btn-close-new-scenario");
    const cancelButton = document.getElementById("btn-cancel-new-scenario");
    const form = document.getElementById("new-scenario-form");
    const modal = document.getElementById("new-scenario-modal");

    if (newButton) {
        newButton.addEventListener("click", openNewScenarioDialog);
    }

    if (closeButton) {
        closeButton.addEventListener("click", closeNewScenarioDialog);
    }

    if (cancelButton) {
        cancelButton.addEventListener("click", closeNewScenarioDialog);
    }

    if (form) {
        form.addEventListener("submit", handleScenarioSubmit);
    }
    ["scenario-model", "scenario-source-geometry",
        "scenario-product-kind"].forEach((id) => {
        const control = document.getElementById(id);
        if (control) {
            control.addEventListener("change", updateSourceConfiguration);
        }
    });

    if (modal) {
        modal.addEventListener("click", (event) => {
            if (event.target === modal) {
                closeNewScenarioDialog();
            }
        });
    }
}