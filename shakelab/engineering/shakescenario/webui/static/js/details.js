"use strict";

/**
 * Return a safe string representation.
 */
function safeValue(value, fallback = "-") {
    if (value === null || value === undefined || value === "") {
        return fallback;
    }

    return String(value).replace(/[&<>"']/g, (char) => ({
        "&": "&amp;", "<": "&lt;", ">": "&gt;",
        '"': "&quot;", "'": "&#39;"
    }[char]));
}

/**
 * Format a floating-point coordinate.
 */
function formatCoordinate(value) {
    if (value === null || value === undefined) {
        return "-";
    }

    return Number(value).toFixed(4);
}

/**
 * Format depth.
 */
function formatDepth(value) {
    if (value === null || value === undefined) {
        return "-";
    }

    return `${Number(value).toFixed(1)} km`;
}

/**
 * Render one row.
 */
function detailRow(label, value) {
    return `
        <div class="detail-item">
            <div class="detail-label">${label}</div>
            <div class="detail-value">${safeValue(value)}</div>
        </div>
    `;
}

/**
 * Clear panel.
 */
function clearDetails(message = "No scenario selected.") {

    const panel = document.getElementById("event-details");

    if (panel) panel.innerHTML = `
        <div class="empty-state">
            ${safeValue(message)}
        </div>
    `;
    for (const id of ["source-details", "model-details"]) {
        const element = document.getElementById(id);
        if (element) element.textContent = message;
    }

    setActionButtonsEnabled(false);
}

/**
 * Enable or disable action buttons.
 */
function setActionButtonsEnabled(json, geojson = false) {
    const states = {
        "btn-download-json": json,
        "btn-download-csv": json,
        "btn-download-geojson": geojson,
        "btn-report": false
    };
    for (const [id, enabled] of Object.entries(states)) {
        const button = document.getElementById(id);
        if (button) button.disabled = !enabled;
    }
}

/**
 * Render the selected run.
 */
function renderDetails(run) {

    if (!run) {
        clearDetails();
        return;
    }

    const event = run.event || {};

    const resolved = (run.resolved_sources || []).map((source) => {
        const rupture = source.rupture;
        const scaling = source.scaling;
        const quantity = (value, units) => Number.isFinite(value)
            ? `${value.toFixed(2)} ${units}` : "not available";
        const size = rupture ? [
            `L = ${quantity(rupture.length_km, "km")}`,
            `W = ${quantity(rupture.width_km, "km")}`,
            `Ztor = ${quantity(rupture.ztor_km, "km")}`,
            `A = ${quantity(rupture.area_km2, "km²")}`
        ].join("; ") : "No finite rupture";
        const law = scaling?.used_model
            ? `Scaling: ${scaling.used_model} (${scaling.used_style})` +
                (scaling.estimate?.extrapolated ? " [extrapolated]" : "")
            : "Scaling not used";
        return `${source.provider_id}: ${source.source_geometry}; ` +
            `${size}; ${law}`;
    });

    const renderRows = (id, rows) => {
        const element = document.getElementById(id);
        if (element) element.innerHTML = rows.join("");
    };
    renderRows("event-details", [
        detailRow("Event ID", event.event_id),
        detailRow("Date and Time", event.origin_time),
        detailRow("Magnitude", event.magnitude),
        detailRow("Longitude", formatCoordinate(event.longitude)),
        detailRow("Latitude", formatCoordinate(event.latitude)),
        detailRow("Depth", formatDepth(event.depth_km)),
        detailRow("Source geometry", event.source_geometry || "Model default"),
        detailRow("Status", run.status)
    ]);
    renderRows("source-details", [
        detailRow("Source overrides", Object.entries(
            event.source_parameters || {}
        ).map(([name, value]) => `${name} = ${value}`).join("; ")),
        ...resolved.map(value => detailRow("Resolved source", value)),
        ...(run.source_trace_error ? [
            detailRow("Source trace", run.source_trace_error)
        ] : [])
    ]);
    renderRows("model-details", [
        detailRow("Scenario ID", run.job_id),
        detailRow("Model", run.model_id),
        detailRow("Model fingerprint", run.model_provenance?.revision
            ?.fingerprint || "Not recorded (legacy run)"),
        detailRow("Geometry provenance", {
            run_snapshot: "Archived model geometry",
            asset_points: "Asset reference coordinates",
            legacy_model: "Current model (unverified revision)"
        }[run.model_provenance?.geometry_source] || "Not recorded"),
        detailRow("Status source", {
            server: "Calculation server",
            manifest: "Archived manifest",
            error_log: "Archived error log",
            unknown: "Not available"
        }[run.status_source] || "Not available"),
        detailRow("Registered", run.registered === true ? "Yes" :
            (run.registered === false ? "No" : "Not verified")),
        detailRow("Run directory", run.has_run_directory ?
            "Available" : "Missing")
    ]);
    const panel = document.getElementById("event-details");

    if (String(run.status || "").toLowerCase() === "failed") {
        const error = run.error;
        const message = error && typeof error.message === "string"
            ? error.message
            : "Scenario calculation failed. No further details available.";

        const diagnostic = document.createElement("div");
        diagnostic.className = "detail-item";
        diagnostic.setAttribute("role", "alert");

        const label = document.createElement("div");
        label.className = "detail-label";
        label.textContent = "Calculation error";

        const value = document.createElement("div");
        value.className = "detail-value";
        value.textContent = message;

        diagnostic.appendChild(label);
        diagnostic.appendChild(value);
        panel.appendChild(diagnostic);
    }

    setActionButtonsEnabled(false);
}

function downloadBlob(blob, filename) {
    const url = URL.createObjectURL(blob);
    const link = document.createElement("a");

    link.href = url;
    link.download = filename;

    document.body.appendChild(link);
    link.click();
    document.body.removeChild(link);

    URL.revokeObjectURL(url);
}

async function downloadSelectedJson() {
    if (!AppState.selectedRunId) {
        return;
    }

    const jobId = AppState.selectedRunId;
    try {
        const blob = await getRunJsonBlob(jobId);
        downloadBlob(blob, `${jobId}_impact_assets.json`);
    } catch (error) {
        window.alert("JSON download failed: " + error.message);
    }
}

async function downloadSelectedGeoJson() {
    if (!AppState.selectedRunId) {
        return;
    }

    const jobId = AppState.selectedRunId;
    try {
        const blob = await getRunGeoJsonBlob(jobId);
        downloadBlob(blob, `${jobId}_damage.geojson`);
    } catch (error) {
        window.alert("GeoJSON download failed: " + error.message);
    }
}

async function downloadSelectedCsv() {
    const jobId = AppState.selectedRunId;
    if (!jobId) return;
    try {
        const blob = await getRunCsvBlob(jobId);
        downloadBlob(blob, `${jobId}_impact_assets.csv`);
    } catch (error) {
        window.alert("CSV download failed: " + error.message);
    }
}

function bindDownloadButtons() {
    const csvButton = document.getElementById("btn-download-csv");
    if (csvButton) csvButton.addEventListener("click", downloadSelectedCsv);
    const jsonButton = document.getElementById("btn-download-json");
    const geojsonButton = document.getElementById("btn-download-geojson");
    const reportButton = document.getElementById("btn-report");

    if (jsonButton) {
        jsonButton.addEventListener("click", downloadSelectedJson);
    }

    if (geojsonButton) {
        geojsonButton.addEventListener("click", downloadSelectedGeoJson);
    }

    if (reportButton) {
        reportButton.disabled = true;
    }
}

const WORKSPACE_TABS = ["impact", "source", "model", "asset"];

function selectWorkspaceTab(name, focus = false) {
    if (!WORKSPACE_TABS.includes(name)) return;
    for (const key of WORKSPACE_TABS) {
        const tab = document.getElementById("tab-" + key);
        const pane = document.getElementById("pane-" + key);
        if (!tab || !pane) continue;
        const active = name === key;
        tab.setAttribute("aria-selected", String(active));
        tab.tabIndex = active ? 0 : -1;
        pane.hidden = !active;
        if (active && focus) tab.focus();
    }
}

function bindWorkspaceControls() {
    for (const [index, name] of WORKSPACE_TABS.entries()) {
        const tab = document.getElementById("tab-" + name);
        if (!tab) continue;
        tab.addEventListener("click", () => selectWorkspaceTab(name));
        tab.addEventListener("keydown", event => {
            const last = WORKSPACE_TABS.length - 1;
            const target = {
                ArrowLeft: (index + last) % WORKSPACE_TABS.length,
                ArrowRight: (index + 1) % WORKSPACE_TABS.length,
                Home: 0, End: last
            }[event.key];
            if (target === undefined) return;
            event.preventDefault();
            selectWorkspaceTab(WORKSPACE_TABS[target], true);
        });
    }
    const toggle = document.getElementById("btn-toggle-archive");
    const archive = document.getElementById("archive-panel");
    const content = document.getElementById("archive-content");
    const main = document.querySelector(".app-main");
    const size = document.getElementById("archive-height");
    if (toggle && archive && content && main) {
        toggle.addEventListener("click", () => {
            const collapsed = !content.hidden;
            content.hidden = collapsed;
            archive.classList.toggle("collapsed", collapsed);
            main.classList.toggle("archive-collapsed", collapsed);
            toggle.setAttribute("aria-expanded", String(!collapsed));
            toggle.textContent = collapsed ? "Expand" : "Collapse";
            if (size) size.disabled = collapsed;
            refreshMapSize();
        });
    }
    if (size && main) {
        size.addEventListener("input", () => {
            main.style.setProperty("--archive-height", size.value + "vh");
            refreshMapSize();
        });
    }
}
