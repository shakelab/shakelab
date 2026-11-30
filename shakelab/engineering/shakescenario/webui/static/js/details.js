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
function clearDetails() {

    const panel = document.getElementById("event-details");

    panel.innerHTML = `
        <div class="empty-state">
            No scenario selected.
        </div>
    `;

    setActionButtonsEnabled(false);
}

/**
 * Enable or disable action buttons.
 */
function setActionButtonsEnabled(enabled) {

    [
        "btn-download-json",
        "btn-download-geojson",
        "btn-report"
    ].forEach((id) => {

        const button = document.getElementById(id);

        if (button) {
            button.disabled = !enabled;
        }

    });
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

    const html = [
        detailRow("Scenario ID", run.job_id),
        detailRow("Model", run.model_id),
        detailRow("Event ID", event.event_id),
        detailRow("Date and Time", event.origin_time),
        detailRow("Magnitude", event.magnitude),
        detailRow("Longitude", formatCoordinate(event.longitude)),
        detailRow("Latitude", formatCoordinate(event.latitude)),
        detailRow("Depth", formatDepth(event.depth_km)),
        detailRow("Source geometry", event.source_geometry ||
            "Model default"),
        detailRow("Source overrides", Object.entries(
            event.source_parameters || {}
        ).map(([name, value]) => `${name} = ${value}`).join("; ")),
        ...resolved.map(value => detailRow("Resolved source", value)),
        ...(run.source_trace_error ? [
            detailRow("Source trace", run.source_trace_error)
        ] : []),
        detailRow("Status", run.status),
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
    ].join("");

    const panel = document.getElementById("event-details");
    panel.innerHTML = html;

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

    setActionButtonsEnabled(true);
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

    const blob = await getRunJsonBlob(AppState.selectedRunId);
    downloadBlob(blob, `${AppState.selectedRunId}_impact_assets.json`);
}

async function downloadSelectedGeoJson() {
    if (!AppState.selectedRunId) {
        return;
    }

    const blob = await getRunGeoJsonBlob(AppState.selectedRunId);
    downloadBlob(blob, `${AppState.selectedRunId}_damage.geojson`);
}

function bindDownloadButtons() {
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