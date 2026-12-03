"use strict";

/**
 * Clear the impact panel.
 */
function clearImpact(message = "No impact results available.") {
    renderSelectedAsset(null);
    const panel = document.getElementById("impact-assets-summary");

    if (!panel) {
        return;
    }

    panel.innerHTML = `
        <div class="empty-state">
            ${safeValue(message)}
        </div>
    `;
}

function formatNumber(value, decimals = 1) {
    if (value === null || value === undefined || value === "") return "-";
    const number = Number(value);

    if (!Number.isFinite(number)) {
        return "-";
    }

    return number.toFixed(decimals);
}

/**
 * Return the first available property from an object.
 */
function getProperty(object, keys, fallback = "-") {
    if (!object) {
        return fallback;
    }

    for (const key of keys) {
        if (object[key] !== undefined && object[key] !== null) {
            return object[key];
        }
    }

    return fallback;
}

/**
 * Render asset-level impact summary.
 */
function renderImpactAssets(items) {
    const panel = document.getElementById("impact-assets-summary");

    if (!panel) {
        return;
    }

    if (!Array.isArray(items) || items.length === 0) {
        clearImpact();
        return;
    }

    const rows = items.map((item) => {
        const assetId = getProperty(item, [
            "asset_id",
            "id"
        ]);
        
        const name = getProperty(item, [
            "name"
        ]);

        const totalBuildings = getProperty(item, [
            "n_units",
            "total_units",
            "count"
        ]);

        const severe = getProperty(item, [
            "damage_d4_d5",
            "d4_d5",
            "D4_D5"
        ]);

        const pga = getProperty(item, [
            "pga",
            "PGA"
        ]);

        return `
            <tr tabindex="0" data-asset-id="${safeValue(assetId)}">
                <td>${safeValue(assetId)}</td>
                <td>${safeValue(name)}</td>
                <td>${formatNumber(totalBuildings, 1)}</td>
                <td>${formatNumber(severe, 1)}</td>
                <td>${formatNumber(pga, 3)}</td>
            </tr>
        `;
    }).join("");

    panel.innerHTML = `
        <div class="table-wrapper">
            <table class="impact-assets-table">
                <thead>
                    <tr>
                        <th>Asset ID</th>
                        <th>Name</th>
                        <th>Units</th>
                        <th>Expected D4+D5</th>
                        <th>PGA (g)</th>
                    </tr>
                </thead>
                <tbody>
                    ${rows}
                </tbody>
            </table>
        </div>
    `;
}

/**
 * Bind click events on impact asset rows.
 */
function bindImpactAssetSelection(callback) {
    const panel = document.getElementById("impact-assets-summary");

    if (!panel) {
        return;
    }

    const select = (event) => {
        const row = event.target.closest("tr[data-asset-id]");

        if (!row) {
            return;
        }

        const assetId = row.getAttribute("data-asset-id");
        
        if (callback) {
            callback(assetId);
        }
    };
    panel.addEventListener("click", select);
    panel.addEventListener("keydown", event => {
        if (event.key !== "Enter" && event.key !== " ") return;
        if (!event.target.closest("tr[data-asset-id]")) return;
        event.preventDefault();
        select(event);
    });
}

function clearImpactSummary(message = "No aggregate summary available.") {
    const panel = document.getElementById("impact-overview");
    if (panel) panel.textContent = message;
}

function renderImpactSummary(summary) {
    const panel = document.getElementById("impact-overview");
    if (!panel) return;
    const levels = summary?.damage_scale?.levels;
    const counts = summary?.expected_counts;
    const units = summary?.total_units;
    if (!Array.isArray(levels) || !levels.length || !counts ||
            !Number.isFinite(units) || units < 0 ||
            levels.some(level => !Number.isFinite(counts[level]) ||
                counts[level] < 0)) {
        clearImpactSummary("Invalid aggregate summary.");
        return;
    }
    const maximum = levels.reduce((max, level) =>
        Math.max(max, counts[level]), 0);
    const number = value => formatNumber(value, 1);
    const rows = levels.map(level => {
        const count = counts[level];
        const width = maximum > 0 ? count / maximum * 100 : 0;
        return `<div class="impact-state-row">
            <span>${safeValue(level)}</span>
            <div class="impact-state-track">
                <div class="impact-state-fill" style="width:${width}%"></div>
            </div>
            <span>${number(count)}</span>
        </div>`;
    }).join("");
    panel.innerHTML = `
        <div class="impact-overview-totals">
            <div><strong>${formatNumber(summary.asset_count, 0)}</strong> Assets</div>
            <div><strong>${number(units)}</strong> Exposure units</div>
        </div>
        <div class="impact-state-caption">Expected units by damage state</div>
        ${rows}
    `;
}


// Display only fields available from the current asset-summary endpoint.
function renderSelectedAsset(assetId) {
    const panel = document.getElementById("asset-details");
    if (!panel) return;
    const item = assetId == null ? null : AppState.impactAssets.find(
        asset => String(asset.asset_id ?? asset.id) === String(assetId));
    if (!item) {
        panel.textContent = "Select an asset in Impact.";
        return;
    }
    panel.innerHTML = [
        detailRow("Asset ID", item.asset_id ?? item.id),
        detailRow("Name", item.name),
        detailRow("Exposure units", formatNumber(item.n_units, 1)),
        detailRow("Expected D4+D5", formatNumber(item.damage_d4_d5, 1)),
        detailRow("PGA (g)", formatNumber(item.pga, 3))
    ].join("");
}
