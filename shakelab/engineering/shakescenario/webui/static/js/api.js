"use strict";

const API_BASE = "/api/v1";

async function requestJson(url, options = {}) {
    const response = await fetch(url, {
        headers: {
            "Accept": "application/json",
            ...(options.headers || {})
        },
        ...options
    });

    let payload = null;

    try {
        payload = await response.json();
    } catch (error) {
        payload = null;
    }

    if (!response.ok) {
        const message = payload && payload.message
            ? payload.message
            : payload && payload.error
                ? payload.error
                : `HTTP error ${response.status}`;

        const error = new Error(message);
        error.httpStatus = response.status;
        error.payload = payload;
        throw error;
    }

    return payload;
}

async function getStatus() {
    return requestJson(`${API_BASE}/status`, { cache: "no-store" });
}

async function getServer() {
    return requestJson(`${API_BASE}/server`, { cache: "no-store" });
}

async function getModels() {
    return requestJson(`${API_BASE}/models`, { cache: "no-store" });
}

async function submitScenario(data, product = null) {
    if (product) {
        const body = new FormData();
        body.append("scenario", JSON.stringify(data));
        body.append(product.kind === "imt" ? "imt_file" : "shakemap",
            product.file);
        return requestJson(`${API_BASE}/scenarios`, {
            method: "POST", body
        });
    }
    return requestJson(`${API_BASE}/scenarios`, {
        method: "POST",
        headers: {
            "Content-Type": "application/json"
        },
        body: JSON.stringify(data)
    });
}

async function getRuns() {
    return requestJson(`${API_BASE}/runs`, { cache: "no-store" });
}

async function getRun(jobId) {
    return requestJson(
        `${API_BASE}/runs/${encodeURIComponent(jobId)}`,
        { cache: "no-store" }
    );
}

async function deleteRun(jobId) {
    return requestJson(
        `${API_BASE}/runs/${encodeURIComponent(jobId)}`,
        {
            method: "DELETE"
        }
    );
}

async function getRunLayers(jobId) {
    return requestJson(
        `${API_BASE}/runs/${encodeURIComponent(jobId)}/layers`,
        { cache: "no-store" }
    );
}

async function getRunLayer(jobId, layerName) {
    return requestJson(
        `${API_BASE}/runs/${encodeURIComponent(jobId)}` +
        `/layer/${encodeURIComponent(layerName)}`,
        { cache: "no-store" }
    );
}

async function getRunImpactAssets(jobId) {
    return requestJson(
        `${API_BASE}/runs/${encodeURIComponent(jobId)}/impact-assets`,
        { cache: "no-store" }
    );
}

async function requestBlob(url) {
    const response = await fetch(url);

    if (!response.ok) {
        throw new Error(`HTTP error ${response.status}`);
    }

    return response.blob();
}

async function getRunJsonBlob(jobId) {
    return requestBlob(
        `${API_BASE}/runs/${encodeURIComponent(jobId)}/download/json`
    );
}

async function getRunGeoJsonBlob(jobId) {
    return requestBlob(
        `${API_BASE}/runs/${encodeURIComponent(jobId)}/download/geojson`
    );
}

async function getRunImpactSummary(jobId) {
    return requestJson(
        `${API_BASE}/runs/${encodeURIComponent(jobId)}/impact-summary`,
        { cache: "no-store" }
    );
}

async function getRunCsvBlob(jobId) {
    return requestBlob(
        `${API_BASE}/runs/${encodeURIComponent(jobId)}/download/csv`
    );
}


async function inspectModel(modelId) {
    return requestJson(
        `${API_BASE}/models/${encodeURIComponent(modelId)}`,
        { cache: "no-store" }
    );
}


async function getModelCatalog() {
    return requestJson(`${API_BASE}/model-catalog`, {cache: "no-store"});
}

async function changeModelAvailability(modelId, archived, token) {
    return requestJson(
        `${API_BASE}/models/${encodeURIComponent(modelId)}/` +
            (archived ? "archive" : "restore"),
        {method: "POST", headers: {"X-ShakeScenario-Admin": token}}
    );
}

async function importModelZip(modelId, file, token) {
    const body = new FormData();
    body.append("model_id", modelId);
    body.append("model_zip", file);
    return requestJson(`${API_BASE}/models/import`, {
        method: "POST", body, headers: {"X-ShakeScenario-Admin": token}
    });
}
