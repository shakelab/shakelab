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
    const capability = scenarioCapabilities[model.value];
    const verified = Array.isArray(capability?.providers);
    const hide = verified && !kinds.length;
    const section = document.getElementById("scenario-product-section");
    if (section) section.hidden = hide;
    selector.closest("label").hidden = hide;
    file.closest("label").hidden = hide;
    info.hidden = hide;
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
    const providers = capability.providers.filter(p =>
        p.backend === "gmpe" && p.potentially_used !== false);
    const other = capability.providers.filter(p =>
        p.backend !== "gmpe" || p.potentially_used === false).map(p =>
        p.id + ": " + (p.gmpe_name || p.backend) +
        (p.potentially_used === false ? " (not assigned)" : ""));
    if (!providers.length) {
        return ["No GMPE provider configured for use. Source geometry overrides " +
            "do not construct a rupture for imported ground-motion products.",
            ...other].join("\n");
    }
    return providers.map((provider) => {
        const mode = geometry || provider.source_geometry;
        const params = provider.source_parameters || {};
        const defaults = Object.entries(params).map(([key, value]) =>
            `${key} = ${value}`).join(", ");
        let message = `${provider.id}${provider.gmpe_name
            ? " (" + provider.gmpe_name + ")" : ""}: ${mode}`;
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
    }).concat(other).join("\n");
}

// Aggregate shared event inputs without merging provider defaults.
function getSourceFormPlan(capability, geometry) {
    if (!Array.isArray(capability?.providers)) {
        return null;
    }
    const providers = capability.providers.filter(p =>
        p.backend === "gmpe" && p.potentially_used !== false);
    const fields = new Map();
    const notes = [];
    const modes = new Set();
    let hasScaling = false;
    for (const provider of providers) {
        const mode = geometry || provider.source_geometry;
        const inputs = provider.source_inputs?.[mode];
        modes.add(mode);
        hasScaling ||= mode === "finite" && !!provider.source_scaling;
        if (!inputs) {
            return null;  // Older server or incomplete metadata.
        }
        for (const name of [...inputs.required, ...inputs.optional]) {
            if (!fields.has(name)) {
                fields.set(name, { needed: [], defaults: [], derived: [],
                    assigned: [] });
            }
            const field = fields.get(name);
            if (inputs.missing.includes(name)) {
                field.needed.push(provider.id);
            }
            if (Object.hasOwn(provider.source_parameters || {}, name)) {
                field.defaults.push(
                    provider.id + ": " + provider.source_parameters[name]);
            } else if (inputs.derived.includes(name)) {
                field.derived.push(provider.id);
            }
            if (inputs.assignment_dependent.includes(name)) {
                field.assigned.push(provider.id);
            }
        }
        for (const note of inputs.notes) {
            notes.push(provider.id + ": " + note);
        }
    }
    return { fields, notes, hasGmpe: providers.length > 0,
        hasFinite: modes.has("finite"), hasScaling, modes: [...modes] };
}

function sourceFieldHint(field) {
    if (!field) {
        return "";
    }
    const parts = [];
    if (field.needed.length) {
        parts.push("Needed by " + field.needed.join(", "));
    }
    if (field.defaults.length) {
        parts.push("Model: " + field.defaults.join("; "));
    }
    if (field.derived.length) {
        parts.push("Auto: " + field.derived.join(", "));
    }
    if (field.assigned.length) {
        parts.push("Assignment-dependent: " + field.assigned.join(", "));
    }
    return parts.join(" · ");
}

function applySourceField(input, field, visible) {
    if (!input) {
        return;
    }
    const label = input.closest("label");
    label.hidden = !visible;
    input.disabled = !visible;
    if (!visible) {
        input.value = "";
    }
    let hint = label.querySelector(".source-field-hint");
    if (!hint) {
        hint = document.createElement("span");
        hint.className = "source-field-hint";
        label.appendChild(hint);
    }
    hint.textContent = sourceFieldHint(field);
    hint.hidden = !hint.textContent;
    input.placeholder = field?.needed.length ? "Needed by provider" :
        field?.defaults.length ? "Model default" :
        field?.derived.length ? "Automatic" : "";
}

let lastSourceModel = null;

function updateSourceConfiguration() {
    const model = document.getElementById("scenario-model");
    const geometry = document.getElementById("scenario-source-geometry");
    const info = document.getElementById("scenario-source-info");
    if (model && geometry && info) {
        const extra = document.getElementById("scenario-extra-source");
        const advanced = document.getElementById("scenario-source-advanced");
        const guidance = document.getElementById("scenario-source-guidance");
        const section = document.getElementById("scenario-source-section");
        const modelChanged = model.value && model.value !== lastSourceModel;
        if (modelChanged) {
            geometry.value = "";
            for (const name of SOURCE_FIELDS) {
                const input = document.getElementById("scenario-source-" + name);
                if (input) input.value = "";
            }
            if (extra) extra.replaceChildren();
            if (advanced) advanced.open = false;
            const product = document.getElementById("scenario-product-file");
            const kind = document.getElementById("scenario-product-kind");
            if (product) product.value = "";
            if (kind) kind.value = "";
            lastSourceModel = model.value;
        }
        if (typeof syncSpatialForm === "function") syncSpatialForm();
        const originalCapability = scenarioCapabilities[model.value];
        const capability = typeof spatialSourceCapability === "function"
            ? spatialSourceCapability(originalCapability) : originalCapability;
        const plan = getSourceFormPlan(capability, geometry.value);
        const showSource = !plan || plan.hasGmpe;
        if (!showSource) geometry.value = "";
        if (section) section.hidden = !showSource ||
            (!!plan && !plan.fields.size);
        if (advanced) advanced.hidden = !showSource;
        geometry.disabled = !showSource;
        info.textContent = getSourceConfiguration(capability, geometry.value);
        for (const name of SOURCE_FIELDS) {
            const field = plan?.fields.get(name);
            applySourceField(
                document.getElementById("scenario-source-" + name),
                field, !plan || !!field);
        }
        if (extra) {
            const custom = [...(plan?.fields.keys() || [])]
                .filter(name => !SOURCE_FIELDS.includes(name));
            for (const label of Array.from(extra.children)) {
                if (!custom.includes(label.dataset.parameter)) label.remove();
            }
            for (const name of custom) {
                let input = document.getElementById("scenario-source-" + name);
                if (!input) {
                    const label = document.createElement("label");
                    label.dataset.parameter = name;
                    label.textContent = name;
                    input = document.createElement("input");
                    input.id = "scenario-source-" + name;
                    input.type = "number";
                    input.step = "any";
                    label.appendChild(input);
                    extra.appendChild(label);
                }
                applySourceField(input, plan.fields.get(name), true);
            }
            extra.hidden = !custom.length;
        }
        const missing = plan ? [...plan.fields].filter(
            ([, field]) => field.needed.length).map(([name]) => name) : [];
        if (guidance) {
            guidance.textContent = plan ? [
                plan.hasScaling ? "Automatic finite-source construction configured." :
                    plan.hasGmpe ? "Geometry: " + plan.modes.join(", ") + "." : "",
                missing.length ? "Inputs needed by configured providers: " +
                    missing.join(", ") + "." : "",
                ...plan.notes
            ].filter(Boolean).join(" ") : "Model requirements not verified.";
            guidance.hidden = !guidance.textContent;
        }
        if (advanced && plan && (
            missing.some(name => SOURCE_FIELDS.slice(3).includes(name)) ||
            plan.notes.length
        )) {
            advanced.open = true;
        }
    }
    updateProductConfiguration();
    if (typeof syncSpatialForm === "function") syncSpatialForm();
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
    const originalCapability = scenarioCapabilities[payload.model_id];
    const capability = typeof spatialSourceCapability === "function"
        ? spatialSourceCapability(originalCapability) : originalCapability;
    const plan = getSourceFormPlan(capability, geometry);
    if (geometry && (!plan || plan.hasGmpe)) {
        payload.source_geometry = geometry;
    }
    const parameters = {};
    const names = plan ? [...plan.fields.keys()] : SOURCE_FIELDS;
    for (const name of names) {
        const input = number("scenario-source-" + name);
        if (input !== null) {
            parameters[name] = input;
        }
    }
    // A fully specified expert rectangle supersedes inherited size/shape.
    // Other model constraints (e.g. depth bounds) remain in force.
    if ((!plan || plan.hasFinite) &&
            parameters.length > 0 && parameters.width > 0) {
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

    try {
        if (typeof readSpatialForm === "function") {
            const products = readSpatialForm();
            if (products.length) payload.ground_motion = products;
        }
    } catch (error) {
        setScenarioMessage(error.message, "error");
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
        const rejected = submitError.httpStatus === 422 &&
            ["invalid_scenario", "model_invalid", "source_validation_failed",
                "invalid_ground_motion"]
                .includes(submitError.payload?.error);
        if (!rejected && ![400, 413].includes(submitError.httpStatus)) {
            message += " Check the archive before retrying; no automatic retry.";
            setSubmissionFeedback(message);
        }
        setScenarioMessage(message, "error");
        return;
    } finally {
        AppState.submittingScenario = false;
        updateFooter();
    }

    rememberAcceptedJob(runId);
    setFollowLatest(false);
    setSubmissionFeedback(`Scenario accepted: ${runId}`);
    const form = document.getElementById("new-scenario-form");
    if (form) {
        form.reset();
    }
    updateProductConfiguration();
    if (typeof resetSpatialForm === "function") {
        resetSpatialForm();
        updateSourceConfiguration();
    }
    closeNewScenarioDialog();
    await loadRuns(runId);
    scheduleRefresh();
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