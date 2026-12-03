"use strict";

const AppState = {
    runs: [],
    selectedRunId: null,
    selectedRun: null,
    selectedLayer: "damage",
    mapVisibility: {
        source: true, aggregated: true, individual: true,
        exposure: false, groundMotion: false
    },
    mapImpactOpacity: 0.65,
    mapGroundMotionOpacity: 0.9,
    groundMotionChoice: "",
    groundMotionQuantity: "median",
    filters: {
        jobId: "",
        magnitudeMin: null,
        magnitudeMax: null,
        status: "",
        modelId: "",
        dateFrom: "",
        dateTo: ""
    },
    backendStatus: "unknown",
    serverStatus: null,
    archiveStatus: "unknown",
    submittingScenario: false,
    followLatest: false,
    detailRefreshError: "",
    impactAssets: [],
    impactSummary: null,
    damageScale: null,
    damageView: {group: "all", mode: "exceed", level: "",
        metric: "fraction", damagedOnly: false},
    selectedAssetId: null,
    availableLayers: []
};

function setRuns(runs) {
    AppState.runs = Array.isArray(runs) ? runs : [];
}

function setSelectedRun(run) {
    AppState.selectedRun = run || null;
    AppState.selectedRunId = run && run.job_id ? run.job_id : null;
}

function setSelectedLayer(layerName) {
    AppState.selectedLayer = layerName || "damage";
}

function setFilters(filters) {
    AppState.filters = {
        jobId: filters.jobId || "",
        magnitudeMin: filters.magnitudeMin,
        magnitudeMax: filters.magnitudeMax,
        status: filters.status || "",
        modelId: filters.modelId || "",
        dateFrom: filters.dateFrom || "",
        dateTo: filters.dateTo || ""
    };
}

function setBackendStatus(status) {
    AppState.backendStatus = status;
}

function setArchiveStatus(status) {
    AppState.archiveStatus = status;
}

function isCalculationAvailable() {
    return AppState.backendStatus === "online" &&
        AppState.serverStatus?.status === "online";
}

function setServerStatus(status) {
    AppState.serverStatus = status || null;
}

function setImpactAssets(items) {
    AppState.impactAssets = Array.isArray(items) ? items : [];
}

function setAvailableLayers(layers) {
    AppState.availableLayers = Array.isArray(layers) ? layers : [];
}