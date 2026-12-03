"use strict";

/**
 * Update independent service and archive indicators.
 */
function updateFooter() {
    const backendStatus = document.getElementById("backend-status");
    const serverStatus = document.getElementById("server-status");
    const archiveStatus = document.getElementById("archive-status");
    const selectedScenario = document.getElementById("selected-scenario");

    if (backendStatus) {
        backendStatus.textContent = `WebUI: ${AppState.backendStatus}`;
    }

    if (serverStatus) {
        const status = AppState.serverStatus?.status || "unknown";
        serverStatus.textContent = `Calculation server: ${status}`;
    }

    const headerStatus = document.getElementById("header-server-status");
    if (headerStatus) {
        const status = AppState.backendStatus === "online"
            ? AppState.serverStatus?.status : "unknown";
        const value = ["online", "offline"].includes(status)
            ? status : "unknown";
        headerStatus.dataset.status = value;
        headerStatus.textContent = `Server: ${value}`;
    }
    const heading = document.getElementById("run-heading");
    const overview = document.getElementById("run-overview");
    const error = document.getElementById("run-error");
    if (heading) heading.textContent = AppState.selectedRunId ||
        "No scenario selected";
    const run = AppState.selectedRun;
    const event = run?.event;
    if (overview) overview.textContent = [
        event?.magnitude == null ? null : "M " + event.magnitude,
        event?.depth_km == null ? null : event.depth_km + " km depth",
        event?.origin_time, run?.model_id, run?.status
    ].filter(value => value != null && value !== "").join(" · ");
    if (error) error.textContent = AppState.detailRefreshError ||
        (run?.status === "failed"
            ? (run.error?.message || "Calculation failed. See Source details.")
            : "");

    if (archiveStatus) {
        const label = {
            registry: "registry verified",
            filesystem: "filesystem only",
            unavailable: "unavailable",
            unknown: "not verified"
        }[AppState.archiveStatus] || "not verified";
        archiveStatus.textContent = `Archive: ${label}`;
    }

    if (selectedScenario) {
        selectedScenario.textContent = AppState.selectedRunId
            ? `Selected scenario: ${AppState.selectedRunId}`
            : "No selected scenario";
    }

    const enabled = isCalculationAvailable() && !AppState.submittingScenario;
    ["btn-new-run", "btn-submit-scenario"].forEach((id) => {
        const button = document.getElementById(id);
        if (button) {
            button.disabled = !enabled;
            button.title = AppState.submittingScenario ? "Submission in progress." :
                (enabled ? "" :
                 "Calculation service unavailable or not verified. Refresh.");
        }
    });
    ["btn-close-new-scenario", "btn-cancel-new-scenario"].forEach((id) => {
        const button = document.getElementById(id);
        if (button) {
            button.disabled = AppState.submittingScenario;
        }
    });
}

/**
 * Check Flask first; a failed web request does not prove TCP is offline.
 */
async function loadStatus() {
    try {
        const status = await getStatus();
        if (status?.status !== "online") {
            throw new Error("Unexpected WebUI status response.");
        }
        setBackendStatus("online");
    } catch (error) {
        console.warn("Unable to verify WebUI backend:", error);
        setBackendStatus("unavailable");
        setServerStatus(null);
        updateFooter();
        return;
    }

    try {
        const status = await getServer();
        if (status?.status !== "online") {
            throw new Error("Unexpected calculation status response.");
        }
        setServerStatus(status);
    } catch (error) {
        console.warn("Unable to verify calculation service:", error);
        const offline = error.httpStatus === 503 &&
            error.payload?.status === "offline";
        setServerStatus({ status: offline ? "offline" : "unknown" });
    }

    updateFooter();
}

/**
 * Return true for completed runs.
 */
function isCompletedRun(run) {
    return String(run.status || "").toLowerCase() === "completed";
}

/**
 * Select default run after archive loading.
 */
function getDefaultRun(runs) {
    if (!Array.isArray(runs) || runs.length === 0) {
        return null;
    }

    if (!CONFIG.autoSelectLatest) {
        return null;
    }

    const completed = runs.filter(isCompletedRun);

    if (completed.length > 0) {
        return completed[0];
    }

    return runs[0];
}

let archiveGeneration = 0;
let selectionGeneration = 0;
let layerGeneration = 0;
let refreshInFlight = null;
let pollTimer = null;
let selectedDetailLoading = false;
let initialArchiveLoaded = false;

function selectionIsCurrent(jobId, generation) {
    return generation === selectionGeneration &&
        AppState.selectedRunId === jobId;
}

function setMapMessage(message) {
    const subtitle = document.getElementById("map-subtitle");
    if (subtitle) subtitle.textContent = message;
}

function clearRunResults(message = "No impact results available.") {
    ++layerGeneration;
    if (typeof clearSpatialProducts === "function") clearSpatialProducts();
    impactResultsReady = false;
    damageExportReady = false;
    damageLayerPromise = null;
    const feedback = document.getElementById("asset-selection-feedback");
    if (feedback) feedback.textContent = "";
    setAvailableLayers([]);
    setImpactAssets([]);
    AppState.damageScale = null;
    AppState.impactSummary = null;
    AppState.selectedAssetId = null;
    renderLayerSelector();
    clearScenarioLayer();
    clearAssetHighlight();
    setLegend([]);
    clearImpact(message);
    clearImpactSummary(message);
    setActionButtonsEnabled(false);
}

function clearRunSelection() {
    ++selectionGeneration;
    selectedDetailLoading = false;
    setSelectedRun(null);
    AppState.detailRefreshError = "";
    clearDetails();
    clearRunResults();
    clearEpicenter();
    highlightSelectedRun(null);
    setMapMessage("No scenario selected");
    updateFooter();
}

/** Refresh archive without replacing the user's current selection. */
async function loadRuns(preferredJobId = null, { manual = false } = {}) {
    // Select accepted submissions immediately; a poll may supersede
    // the archive request but must not supersede this explicit selection.
    const preferredSelection = preferredJobId
        ? selectRun(preferredJobId) : null;
    const generation = ++archiveGeneration;
    const selectionAtStart = selectionGeneration;
    try {
        const payload = await getRuns();
        if (generation !== archiveGeneration) return;
        const runs = Array.isArray(payload) ? payload : payload?.runs;
        if (!Array.isArray(runs)) {
            throw new Error("Unexpected scenario archive response.");
        }
        setArchiveStatus(
            payload.registry_available === true ? "registry" :
                (payload.registry_available === false ? "filesystem" :
                    "unknown")
        );
        setRuns(runs);
        const initial = !initialArchiveLoaded;
        initialArchiveLoaded = true;
        observeRegisteredJobs(runs, payload.registry_available === true);
        updateModelFilter(runs);
        renderArchive(applyFilters(AppState.runs, AppState.filters),
            preferredJobId === AppState.selectedRunId ? preferredJobId : null);
        highlightSelectedRun(AppState.selectedRunId);
        updateFooter();

        if (preferredSelection || selectionAtStart !== selectionGeneration ||
                selectedDetailLoading || operatorBusy()) return;
        const follow = takeFollowCandidate(runs);
        if (follow && follow.job_id !== AppState.selectedRunId) {
            acknowledgeJob(follow.job_id);
            await selectRun(follow.job_id);
            return;
        }
        const selectedId = AppState.selectedRunId;
        if (selectedId) {
            const current = runs.find(run => run.job_id === selectedId);
            if (!current) {
                if (payload.registry_available === true &&
                        !selectedDetailLoading &&
                        selectionAtStart === selectionGeneration) {
                    clearRunSelection();
                }
                return;
            }
            // A filesystem fallback must not replace verified results
            // merely because status provenance changed.
            if (manual || (payload.registry_available === true &&
                    (current.status !== AppState.selectedRun?.status ||
                    AppState.detailRefreshError))) {
                await selectRun(selectedId, { refresh: true });
            }
        } else if (initial && selectionAtStart === selectionGeneration) {
            const defaultRun = getDefaultRun(
                applyFilters(AppState.runs, AppState.filters));
            if (defaultRun) {
                renderArchive(applyFilters(AppState.runs, AppState.filters),
                    defaultRun.job_id);
                await selectRun(defaultRun.job_id);
            }
        }
    } catch (error) {
        if (generation !== archiveGeneration) return;
        console.error("Unable to load runs:", error);
        // Keep the last successful snapshot; its status is now unverified.
        setArchiveStatus("unavailable");
        renderMonitor();
        renderArchive(applyFilters(AppState.runs, AppState.filters));
        highlightSelectedRun(AppState.selectedRunId);
        updateFooter();
    } finally {
        if (preferredSelection) await preferredSelection;
    }
}

async function refreshApplication({ manual = false } = {}) {
    if (refreshInFlight) return refreshInFlight;
    refreshInFlight = (async () => {
        await loadStatus();
        await loadRuns(null, { manual });
    })();
    try {
        await refreshInFlight;
    } finally {
        refreshInFlight = null;
    }
}

function scheduleRefresh() {
    if (pollTimer !== null) clearTimeout(pollTimer);
    const active = AppState.runs.some(run =>
        ["queued", "running"].includes(run.status)) ||
        ["queued", "running"].includes(AppState.selectedRun?.status);
    const interval = active
        ? (CONFIG.activeRefreshInterval || 5000)
        : CONFIG.refreshInterval;
    if (!Number.isFinite(interval) || interval <= 0) return;
    pollTimer = setTimeout(async () => {
        pollTimer = null;
        try {
            if (!document.hidden && !AppState.submittingScenario) {
                await refreshApplication();
            }
        } finally {
            scheduleRefresh();
        }
    }, interval);
}

/** Load available layers only for the current completed run. */
async function loadLayers(jobId, generation, {preserve = false} = {}) {
    try {
        const payload = await getRunLayers(jobId);
        if (!selectionIsCurrent(jobId, generation)) return false;
        const layers = Array.isArray(payload) ? payload : payload?.layers;
        if (!Array.isArray(layers)) throw new Error("Invalid layer list.");
        setAvailableLayers(layers);
        return true;
    } catch (error) {
        if (!selectionIsCurrent(jobId, generation)) return false;
        console.warn("Unable to load run layers:", error);
        if (!preserve) setAvailableLayers([]);
        setMapMessage("Result layers unavailable: " + error.message);
        return false;
    }
}

function renderLayerSelector() {
    const selector = document.getElementById("layer-selector");
    const control = document.getElementById("additional-layer-control");
    if (!selector) return;
    const layers = AppState.availableLayers.filter(layer => layer.name !== "damage");
    selector.replaceChildren();
    const none = document.createElement("option");
    none.value = "damage";
    none.textContent = "None";
    selector.appendChild(none);
    for (const layer of layers) {
        const option = document.createElement("option");
        option.value = layer.name;
        option.textContent = layer.title || layer.name;
        selector.appendChild(option);
    }
    if (!layers.some(layer => layer.name === AppState.selectedLayer)) {
        setSelectedLayer("damage");
    }
    selector.value = AppState.selectedLayer;
    selector.disabled = layers.length === 0;
    if (control) control.hidden = layers.length === 0;
}

async function loadDamageLayer(jobId, generation = selectionGeneration,
    {fit = true} = {}) {
    if (!selectionIsCurrent(jobId, generation) ||
            !AppState.availableLayers.some(layer => layer.name === "damage")) {
        return false;
    }
    try {
        const data = await getVerifiedDamageLayer(jobId, generation);
        if (!selectionIsCurrent(jobId, generation)) return false;
        setScenarioLayer(data, {layerName: "damage", fit});
        setMapMessage(`Scenario ${jobId} — impact and reference sites`);
        return true;
    } catch (error) {
        if (!selectionIsCurrent(jobId, generation)) return false;
        console.warn("Unable to load damage layer:", error);
        setMapMessage("Impact geometry unavailable: " + error.message);
        return false;
    }
}

// Supplementary archived overlays never replace the source, damage,
// exposure or ground-motion groups. Late responses cannot re-enable them.
async function loadAdditionalLayer(jobId, generation = selectionGeneration,
    {preserve = false} = {}) {
    const request = ++layerGeneration;
    const name = AppState.selectedLayer;
    const current = () => selectionIsCurrent(jobId, generation) &&
        request === layerGeneration && AppState.selectedLayer === name;
    if (!current()) return false;
    if (!preserve) clearAdditionalLayer();
    if (name === "damage" || !AppState.availableLayers.some(
            layer => layer.name === name)) {
        clearAdditionalLayer();
        updateMapLegend();
        return false;
    }
    try {
        const data = await getRunLayer(jobId, name);
        if (!current()) return false;
        if (data?.type !== "FeatureCollection" || !Array.isArray(data.features))
            throw new Error("Invalid GeoJSON result layer.");
        setScenarioLayer(data, {layerName: name, fit: false});
        updateMapLegend();
        return true;
    } catch (error) {
        if (!current()) return false;
        console.warn("Unable to load additional layer:", error);
        setMapMessage("Additional layer unavailable: " + error.message);
        updateMapLegend();
        return false;
    }
}

let impactResultsReady = false;
let damageExportReady = false;
let damageLayerPromise = null;

function updateResultActions() {
    setActionButtonsEnabled(impactResultsReady, damageExportReady);
}

// Share the current run's damage request between export verification
// and rendering, independently of the active layer request generation.
function getVerifiedDamageLayer(jobId, generation) {
    if (!selectionIsCurrent(jobId, generation)) {
        return Promise.reject(new Error("Scenario selection changed."));
    }
    if (!damageLayerPromise) {
        damageLayerPromise = getRunLayer(jobId, "damage").then(data => {
            if (data?.type !== "FeatureCollection" ||
                    !Array.isArray(data.features)) {
                throw new Error("Invalid GeoJSON result layer.");
            }
            if (selectionIsCurrent(jobId, generation)) {
                damageExportReady = true;
                updateResultActions();
            }
            return data;
        }).catch(error => {
            if (selectionIsCurrent(jobId, generation)) {
                damageLayerPromise = null;
                damageExportReady = false;
                updateResultActions();
            }
            throw error;
        });
    }
    return damageLayerPromise;
}

async function loadImpactAssets(jobId, generation, {preserve = false} = {}) {
    try {
        const payload = await getRunImpactAssets(jobId);
        if (!selectionIsCurrent(jobId, generation)) return false;
        const items = Array.isArray(payload) ? payload : payload?.assets;
        if (!Array.isArray(items)) throw new Error("Invalid asset list.");
        setImpactAssets(items);
        configureDamageControls(payload?.damage_scale, items);
        renderImpactAssets(AppState.impactAssets);
        updateGroundMotionLayers();
        if (AppState.impactSummary) renderImpactSummary(AppState.impactSummary);
        impactResultsReady = true;
        updateResultActions();
        return true;
    } catch (error) {
        if (!selectionIsCurrent(jobId, generation)) return false;
        console.warn("Unable to load impact assets:", error);
        if (!preserve) {
            setImpactAssets([]);
            clearImpact("Impact results unavailable: " + error.message);
            updateGroundMotionLayers();
        }
        return false;
    }
}

async function loadImpactSummary(jobId, generation, {preserve = false} = {}) {
    try {
        const summary = await getRunImpactSummary(jobId);
        if (!selectionIsCurrent(jobId, generation)) return;
        AppState.impactSummary = summary;
        renderImpactSummary(summary);
        return true;
    } catch (error) {
        if (!selectionIsCurrent(jobId, generation)) return;
        if (!preserve || !AppState.impactSummary) {
            clearImpactSummary(error.httpStatus === 404
                ? "Aggregate summary not available for this run."
                : "Aggregate summary unavailable: " + error.message);
        }
        return false;
    }
}

/** Select a run; late responses cannot overwrite a newer selection. */
async function selectRun(jobId, { refresh = false } = {}) {
    if (!jobId) return;
    const generation = ++selectionGeneration;
    selectedDetailLoading = true;
    const previous = AppState.selectedRun;
    const wasCompleted = refresh && previous?.job_id === jobId &&
        isCompletedRun(previous);
    const previousAsset = refresh && previous?.job_id === jobId
        ? AppState.selectedAssetId : null;
    const previousLayer = AppState.selectedLayer;
    AppState.detailRefreshError = "";
    if (!refresh) setSelectedRun({ job_id: jobId });
    highlightSelectedRun(jobId);
    if (!refresh) {
        setSelectedLayer(CONFIG.defaultLayer || "damage");
        // A newly selected mixed scenario starts with both inventories.
        AppState.damageView.group = "all";
        AppState.damageView.metric = "fraction";
        AppState.damageView.level = "";
    }
    // During same-run refresh leave the last verified display intact
    // until the new detail request has succeeded.
    if (!refresh) {
        clearDetails("Loading scenario...");
        clearRunResults("Loading scenario...");
        clearEpicenter();
        setMapMessage(`Scenario ${jobId} — loading`);
    }
    updateFooter();

    try {
        const run = await getRun(jobId);
        if (!selectionIsCurrent(jobId, generation)) return;
        if (run?.job_id !== jobId) throw new Error("Unexpected scenario ID.");
        // A nonterminal/unknown filesystem snapshot must not erase a
        // previously completed view during a transient service failure.
        if (refresh && wasCompleted && !isCompletedRun(run) &&
                run.status_source !== "server") {
            AppState.detailRefreshError = "Scenario status unverified; showing last known results.";
            return;
        }
        const preserve = wasCompleted && isCompletedRun(run);
        if (refresh && !preserve) {
            clearRunResults("Loading scenario...");
            setSelectedLayer(previousLayer);
        } else if (preserve) {
            // Completed runs are immutable. Re-read products on explicit
            // refresh, but retain previous successful views on failure.
            damageLayerPromise = null;
        }
        setSelectedRun(run);
        renderDetails(run);
        setEpicenter(run.event, run.resolved_sources);
        setMapMessage(`Scenario ${jobId} — ${run.status || "unknown"}`);
        if (!isCompletedRun(run)) {
            clearRunResults(["queued", "running"].includes(run.status)
                ? "Calculation in progress. Results will appear automatically."
                : "No completed results available.");
            return;
        }
        // Result panels are independent: a missing map must not hide assets.
        const [layersOK, assetsOK, summaryOK, spatialOK] = await Promise.all([
            loadLayers(jobId, generation, {preserve}),
            loadImpactAssets(jobId, generation, {preserve}),
            loadImpactSummary(jobId, generation, {preserve}),
            typeof loadSpatialCatalog === "function"
                ? loadSpatialCatalog(jobId, generation, {preserve}) : true
        ]);
        if (!selectionIsCurrent(jobId, generation)) return;
        let productsOK = layersOK && assetsOK && summaryOK && spatialOK;
        if (layersOK) renderLayerSelector();
        if (layersOK && AppState.availableLayers.length) {
            const [damageOK, additionalOK] = await Promise.all([
                loadDamageLayer(jobId, generation, {fit: !refresh}),
                loadAdditionalLayer(jobId, generation, {preserve})
            ]);
            if (!selectionIsCurrent(jobId, generation)) return;
            productsOK &&= damageOK || !AppState.availableLayers.some(
                layer => layer.name === "damage");
            productsOK &&= additionalOK || AppState.selectedLayer === "damage";
        } else if (layersOK) {
            setMapMessage(`Scenario ${jobId} — no archived geometry layers`);
        }
        if (preserve && !productsOK) {
            AppState.detailRefreshError =
                "Some results could not be refreshed; available views retained.";
        }
        if (previousAsset != null && selectionIsCurrent(jobId, generation) &&
                AppState.impactAssets.some(asset => asset.id === previousAsset)) {
            renderSelectedAsset(previousAsset);
            restoreAssetHighlight();
        }
    } catch (error) {
        if (!selectionIsCurrent(jobId, generation)) return;
        console.error(`Unable to select run ${jobId}:`, error);
        if (refresh) {
            AppState.detailRefreshError =
                "Refresh failed; showing last available scenario: " + error.message;
            return;
        }
        clearDetails("Scenario details unavailable: " + error.message);
        clearRunResults();
        clearEpicenter();
        setMapMessage("Scenario details unavailable");
    } finally {
        if (selectionIsCurrent(jobId, generation)) {
            selectedDetailLoading = false;
            updateFooter();
        }
    }
}

/** Filters change the archive only, not the scenario being inspected. */
function handleFilters(filters) {
    setFilters(filters);
    resetArchivePage();
    renderArchive(applyFilters(AppState.runs, AppState.filters));
    highlightSelectedRun(AppState.selectedRunId);
}

async function handleLayerChange(event) {
    setSelectedLayer(event.target.value);
    const jobId = AppState.selectedRunId;
    if (jobId && isCompletedRun(AppState.selectedRun || {})) {
        await loadAdditionalLayer(jobId, selectionGeneration);
    }
}

async function handleRunDeletion(jobId) {
    const confirmed = window.confirm(
        `Delete scenario ${jobId}?\n\n` +
        "This operation cannot be undone."
    );

    if (!confirmed) {
        return;
    }

    try {
        await deleteRun(jobId);

        if (AppState.selectedRunId === jobId) clearRunSelection();
        await loadRuns();

    } catch (error) {
        window.alert(`Unable to delete scenario ${jobId}:\n${error.message}`);
    }
}

/**
 * Bind global UI events.
 */
function bindAppEvents() {
    const refreshButton = document.getElementById("btn-refresh");
    const layerSelector = document.getElementById("layer-selector");

    if (refreshButton) {
        refreshButton.addEventListener("click", async () => {
            refreshButton.disabled = true;
            try {
                await refreshApplication({ manual: true });
            } finally {
                refreshButton.disabled = false;
            }
        });
    }

    if (layerSelector) {
        layerSelector.addEventListener("change", handleLayerChange);
    }

    bindRunSelection(jobId => {
        setFollowLatest(false);
        acknowledgeJob(jobId);
        return selectRun(jobId);
    });
    bindMonitorControls();
    bindRunDeletion(handleRunDeletion);
    bindFilterEvents(handleFilters);

    bindImpactAssetSelection((assetId) => {
        renderSelectedAsset(assetId);
        const found = highlightImpactAsset(assetId);
        const info = document.getElementById("asset-selection-feedback");
        if (info) info.textContent = found
            ? "" : "Asset not present in the visible map layers.";
    });

    bindMapControls();
    if (typeof bindSpatialControls === "function") bindSpatialControls();
    bindDamageControls(() => {
        // The impact-panel group is a summary/ranking scope. Map layer
        // visibility is independent; the selected metric is shared.
        rebuildDamageOverlays({fit: false});
    });

    const redrawArchive = () => {
        renderArchive(applyFilters(AppState.runs, AppState.filters));
        highlightSelectedRun(AppState.selectedRunId);
    };
    bindArchiveSorting(redrawArchive);
    bindArchivePagination(redrawArchive);

    bindDownloadButtons();
    bindWorkspaceControls();
    bindNewScenarioDialog();
}

/**
 * Initialize application.
 */
async function initApp() {
    initMap();
    setLegend([]);
    renderLayerSelector();

    bindAppEvents();

    clearDetails();
    clearImpact();
    updateFooter();

    await refreshApplication();
    scheduleRefresh();
    document.addEventListener("visibilitychange", () => {
        if (!document.hidden && !AppState.submittingScenario) {
            refreshApplication().finally(scheduleRefresh);
        }
    });
}

document.addEventListener("DOMContentLoaded", () => {
    initApp();
});