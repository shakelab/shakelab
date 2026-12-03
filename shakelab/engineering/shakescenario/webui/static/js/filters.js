"use strict";

/**
 * Read filters from the form.
 */
function getFilters() {
    const jobId = document.getElementById("filter-job-id");
    const magMin = document.getElementById("filter-mag-min");
    const magMax = document.getElementById("filter-mag-max");
    const status = document.getElementById("filter-status");

    return {
        jobId: jobId ? jobId.value.trim() : "",
        magnitudeMin: magMin && magMin.value !== ""
            ? Number(magMin.value)
            : null,
        magnitudeMax: magMax && magMax.value !== ""
            ? Number(magMax.value)
            : null,
        status: status ? status.value : "",
        modelId: document.getElementById("filter-model")?.value || "",
        dateFrom: document.getElementById("filter-date-from")?.value || "",
        dateTo: document.getElementById("filter-date-to")?.value || ""
    };
}

// Canonical origin times carry a timezone. Interpret legacy naive
// ISO timestamps as UTC, consistently with the archive's UTC filter.
function originTimestamp(value) {
    if (typeof value !== "string" || !value.trim()) return NaN;
    const time = value.trim().replace(" ", "T");
    const naive = /^\d{4}-\d{2}-\d{2}T\d{2}:\d{2}(?::\d{2}(?:\.\d+)?)?$/.test(time);
    return Date.parse(naive ? time + "Z" : time);
}

/**
 * Apply filters locally to the loaded runs.
 */
function applyFilters(runs, filters) {
    if (!Array.isArray(runs)) {
        return [];
    }

    return runs.filter((run) => {
        const event = run.event || {};
        const magnitude = event.magnitude === null ||
            event.magnitude === undefined || event.magnitude === ""
            ? NaN : Number(event.magnitude);

        if (filters.jobId) {
            const jobId = String(run.job_id || "").toLowerCase();
            const query = filters.jobId.toLowerCase();

            if (!jobId.includes(query)) {
                return false;
            }
        }

        if (filters.modelId && run.model_id !== filters.modelId) return false;

        if (filters.dateFrom || filters.dateTo) {
            const time = originTimestamp(event.origin_time);
            if (!Number.isFinite(time)) return false;
            const date = new Date(time).toISOString().slice(0, 10);
            if (filters.dateFrom && date < filters.dateFrom) return false;
            if (filters.dateTo && date > filters.dateTo) return false;
        }

        if (filters.status) {
            const status = String(run.status || "").toLowerCase();

            if (status !== filters.status.toLowerCase()) {
                return false;
            }
        }

        if (
            filters.magnitudeMin !== null &&
            !Number.isNaN(filters.magnitudeMin)
        ) {
            if (Number.isNaN(magnitude) ||
                magnitude < filters.magnitudeMin) {
                return false;
            }
        }

        if (
            filters.magnitudeMax !== null &&
            !Number.isNaN(filters.magnitudeMax)
        ) {
            if (Number.isNaN(magnitude) ||
                magnitude > filters.magnitudeMax) {
                return false;
            }
        }

        return true;
    });
}

/**
 * Clear filter controls.
 */
function clearFilters() {
    const jobId = document.getElementById("filter-job-id");
    const magMin = document.getElementById("filter-mag-min");
    const magMax = document.getElementById("filter-mag-max");
    const status = document.getElementById("filter-status");

    if (jobId) {
        jobId.value = "";
    }

    if (magMin) {
        magMin.value = "";
    }

    if (magMax) {
        magMax.value = "";
    }

    if (status) {
        status.value = "";
    }
    for (const id of ["filter-model", "filter-date-from", "filter-date-to"]) {
        const input = document.getElementById(id);
        if (input) input.value = "";
    }
}

function updateModelFilter(runs) {
    const selector = document.getElementById("filter-model");
    if (!selector) return;
    const selected = selector.value;
    const models = new Set(runs.map(run => run.model_id).filter(
        id => typeof id === "string" && id));
    // Preserve both pending and applied selections across archive refreshes.
    if (selected) models.add(selected);
    if (AppState.filters.modelId) models.add(AppState.filters.modelId);
    const ids = ["", ...Array.from(models).sort()];
    if (JSON.stringify(Array.from(selector.options, option => option.value))
            === JSON.stringify(ids)) return;
    selector.replaceChildren();
    for (const id of ids) {
        const option = document.createElement("option");
        option.value = id;
        option.textContent = id || "Any model";
        selector.appendChild(option);
    }
    selector.value = selected;
}

function validateFilters(filters) {
    if (filters.dateFrom && filters.dateTo &&
            filters.dateFrom > filters.dateTo) return "Invalid date range.";
    if (filters.magnitudeMin !== null && filters.magnitudeMax !== null &&
            filters.magnitudeMin > filters.magnitudeMax) {
        return "Invalid magnitude range.";
    }
    return "";
}

/**
 * Bind filter form events.
 */
function bindFilterEvents(callback) {
    const form = document.getElementById("scenario-filters");
    const clearButton = document.getElementById("btn-clear-filters");

    if (form) {
        form.addEventListener("submit", (event) => {
            event.preventDefault();

            const filters = getFilters();
            const error = validateFilters(filters);
            const feedback = document.getElementById("filter-feedback");
            if (feedback) feedback.textContent = error;
            if (!error && callback) callback(filters);
        });
    }

    if (clearButton) {
        clearButton.addEventListener("click", () => {
            clearFilters();
            const feedback = document.getElementById("filter-feedback");
            if (feedback) feedback.textContent = "";

            if (callback) {
                callback(getFilters());
            }
        });
    }
}