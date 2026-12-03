"use strict";

function formatNumber(value, decimals = 1) {
    if (value === null || value === undefined || value === "") return "-";
    const number = Number(value);

    if (!Number.isFinite(number)) {
        return "-";
    }

    return number.toFixed(decimals);
}


function clearImpact(message = "No impact results available.") {
    renderSelectedAsset(null);
    const panel = document.getElementById("impact-assets-summary");
    if (panel) panel.textContent = message;
    syncDamageControls();
}

function clearImpactSummary(message = "No aggregate summary available.") {
    const panel = document.getElementById("impact-overview");
    if (panel) panel.textContent = message;
}

function assetInDamageGroup(asset, group = AppState.damageView.group) {
    return group === "all" ||
        (group === "aggregated" && asset.aggregated === true) ||
        (group === "individual" && asset.aggregated === false);
}

function damageMetricKey(aggregated, view = AppState.damageView) {
    const exceed = view.mode === "exceed";
    if (!aggregated) {
        return exceed ? "exceedance_probabilities" : "state_probabilities";
    }
    if (view.metric === "count") {
        return exceed ? "expected_exceedance_counts" : "expected_counts";
    }
    return exceed ? "expected_exceedance_fractions" : "expected_fractions";
}

function damageMetricValue(asset, view = AppState.damageView) {
    if (typeof asset.aggregated !== "boolean") return null;
    const value = asset.damage?.[damageMetricKey(asset.aggregated, view)]
        ?.[view.level];
    return Number.isFinite(value) ? value : null;
}

function isCountView(view = AppState.damageView) {
    return view.group === "aggregated" && view.metric === "count";
}

function formatDamageMetric(value, count = isCountView()) {
    if (!Number.isFinite(value)) return "Unavailable";
    const number = count ? value : value * 100;
    const digits = count ? 1 : 2;
    const formatted = number > 0 && number < 10 ** -digits
        ? number.toExponential(2) : formatNumber(number, digits);
    return formatted + (count ? "" : "%");
}

function damageLevelLabel(level, mode = AppState.damageView.mode) {
    return mode === "exceed" ? "≥ " + level : level;
}

function damageMetricLabel(view = AppState.damageView) {
    const metric = isCountView(view) ? "Expected units" :
        view.group === "individual" ? "Probability" :
        view.group === "aggregated" ? "Fraction of evaluated units" :
        "Fraction / probability";
    return metric + " · " + damageLevelLabel(view.level, view.mode);
}

function configureDamageControls(scale, items) {
    AppState.damageScale = scale || null;
    const previous = AppState.damageView;
    const aggregated = items.some(asset => asset.aggregated === true);
    const individual = items.some(asset => asset.aggregated === false);
    const groups = [
        ...(aggregated && individual ? ["all"] : []),
        ...(aggregated ? ["aggregated"] : []),
        ...(individual ? ["individual"] : [])
    ];
    const group = groups.includes(previous.group)
        ? previous.group : groups[0] || "all";
    const mode = previous.mode === "state" ? "state" : "exceed";
    const levels = scale?.levels || [];
    const choices = mode === "exceed" ? levels.slice(1) : levels;
    AppState.damageView = {
        group, mode,
        level: choices.includes(previous.level)
            ? previous.level : choices[choices.length - 1] || "",
        metric: group === "aggregated" ? previous.metric : "fraction",
        damagedOnly: previous.damagedOnly
    };
    syncDamageControls();
}

function syncDamageControls() {
    const view = AppState.damageView;
    const scale = AppState.damageScale;
    const groups = document.getElementById("damage-group");
    const mode = document.getElementById("damage-mode");
    const level = document.getElementById("damage-level");
    const metric = document.getElementById("damage-metric");
    const damaged = document.getElementById("damage-damaged-only");
    const enabled = !!scale?.levels?.length && AppState.impactAssets.length > 0;
    for (const control of [groups, mode, level, metric, damaged]) {
        if (control) control.disabled = !enabled;
    }
    if (groups) {
        const agg = AppState.impactAssets.some(a => a.aggregated === true);
        const single = AppState.impactAssets.some(a => a.aggregated === false);
        for (const option of groups.options) {
            option.disabled = option.value === "all" ? !(agg && single) :
                option.value === "aggregated" ? !agg : !single;
        }
        groups.value = view.group;
    }
    if (mode) mode.value = view.mode;
    if (level) {
        const levels = scale?.levels || [];
        const names = view.mode === "exceed" ? levels.slice(1) : levels;
        const existing = Array.from(level.options).map(option => option.value);
        if (JSON.stringify(existing) !== JSON.stringify(names) ||
                level.dataset.mode !== view.mode) {
            level.replaceChildren();
            for (const name of names) {
                const option = document.createElement("option");
                option.value = name;
                option.textContent = damageLevelLabel(name);
                level.appendChild(option);
            }
            level.dataset.mode = view.mode;
        }
        level.value = view.level;
    }
    if (metric) {
        metric.options[1].disabled = view.group !== "aggregated";
        metric.value = view.metric;
    }
    if (damaged) {
        damaged.checked = view.damagedOnly;
        damaged.disabled = !enabled || view.mode === "exceed";
    }
}

function bindDamageControls(callback) {
    const controls = {
        "damage-group": "group", "damage-mode": "mode",
        "damage-level": "level", "damage-metric": "metric",
        "damage-damaged-only": "damagedOnly"
    };
    for (const [id, key] of Object.entries(controls)) {
        const control = document.getElementById(id);
        if (!control) continue;
        control.addEventListener("change", () => {
            AppState.damageView[key] = key === "damagedOnly"
                ? control.checked : control.value;
            configureDamageControls(AppState.damageScale, AppState.impactAssets);
            renderImpactAssets(AppState.impactAssets);
            if (AppState.impactSummary) renderImpactSummary(AppState.impactSummary);
            renderSelectedAsset(AppState.selectedAssetId);
            if (key !== "damagedOnly") callback();
        });
    }
}

function rankedDamageAssets(items, group, view = AppState.damageView) {
    return items.filter(asset => assetInDamageGroup(asset, group))
        .map(asset => ({asset, value: damageMetricValue(asset, view)}))
        .filter(item => item.value !== null)
        .sort((a, b) => b.value - a.value ||
            String(a.asset.id).localeCompare(String(b.asset.id)))
        .slice(0, 10);
}

function renderImpactAssets(items) {
    const panel = document.getElementById("impact-assets-summary");
    if (!panel) return;
    if (!items.length || !AppState.damageScale) {
        clearImpact();
        return;
    }
    const view = AppState.damageView;
    const groups = view.group === "all"
        ? ["aggregated", "individual"] : [view.group];
    panel.innerHTML = groups.map(group => {
        const ranked = rankedDamageAssets(items, group, view);
        const title = group === "aggregated" ? "Aggregated assets" :
            "Individual buildings";
        const rows = ranked.map(({asset, value}) =>
            `<tr tabindex="0" data-asset-id="${safeValue(asset.id)}">
                <td>${safeValue(asset.id)}</td>
                <td>${safeValue(asset.name)}</td>
                <td>${formatNumber(asset.evaluated_units, 0)}</td>
                <td>${formatDamageMetric(value)}</td>
            </tr>`).join("");
        const column = group === "individual" ? "Probability" :
            isCountView() ? "Expected units" : "Evaluated-unit fraction";
        return `<h3 class="impact-group-heading">${title} — top 10</h3>
            <div class="table-wrapper"><table class="impact-assets-table">
            <thead><tr><th>Asset ID</th><th>Name</th><th>Evaluated</th>
            <th>${column} · ${safeValue(damageLevelLabel(view.level))}</th>
            </tr></thead><tbody>${rows || '<tr><td colspan="4">No evaluated assets.</td></tr>'}
            </tbody></table></div>`;
    }).join("");
}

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


function renderImpactSummary(summary) {
    const panel = document.getElementById("impact-overview");
    if (!panel) return;
    const view = AppState.damageView;
    const levels = summary?.damage_scale?.levels;
    if (!Array.isArray(levels) || !levels.length || !summary.groups) {
        clearImpactSummary("Invalid aggregate summary.");
        return;
    }
    const choices = view.mode === "exceed" || view.damagedOnly
        ? levels.slice(1) : levels;
    const groups = view.group === "all"
        ? ["aggregated", "individual"] : [view.group];
    const count = isCountView();
    const key = count ?
        (view.mode === "exceed" ? "expected_exceedance_counts" : "expected_counts") :
        (view.mode === "exceed" ? "expected_exceedance_fractions" : "expected_fractions");
    // All displayed groups share one visual scale. Hiding the no-damage
    // state rescales the bars, never the numerical fraction denominator.
    const rescale = count || (view.mode === "state" && view.damagedOnly);
    const maximum = rescale ? Math.max(0, ...groups.flatMap(group =>
        choices.map(level => {
            const value = summary.groups[group]?.[key]?.[level];
            return Number.isFinite(value) ? value : 0;
        }))) : 1;
    panel.innerHTML = groups.map(group => {
        const result = summary.groups[group];
        if (!result?.asset_count) return "";
        const title = group === "aggregated" ? "Aggregated inventory" :
            "Individual inventory";
        const values = result[key] || {};
        const rows = choices.map(level => {
            const value = values[level];
            const width = Number.isFinite(value) && maximum > 0
                ? Math.min(100, Math.max(0, value / maximum * 100)) : 0;
            return `<div class="impact-state-row">
                <span>${safeValue(damageLevelLabel(level))}</span>
                <div class="impact-state-track">
                    <div class="impact-state-fill" style="width:${width}%"></div>
                </div>
                <span>${formatDamageMetric(value, count)}</span>
            </div>`;
        }).join("");
        return `<h3 class="impact-state-caption">${title}</h3>
            <div class="impact-overview-totals">
                <div><strong>${formatNumber(result.asset_count, 0)}</strong> assets</div>
                <div>${formatNumber(result.evaluated_units, 0)} / ${formatNumber(result.total_units, 0)} units evaluated</div>
                <div>Coverage ${formatDamageMetric(result.coverage_fraction, false)}</div>
            </div>
            <div class="impact-state-caption">${count ? "Expected units" : "Fraction of evaluated units"}
            · ${view.mode === "state" ? "Exclusive states" : "Exceedance thresholds"}
            ${rescale ? " · Bars scaled to visible maximum" : ""}</div>
            ${rows}`;
    }).join("") + (view.group === "all" ?
        '<p class="impact-coverage-note">Inventories shown separately; overlap has not been assessed.</p>' : "");
}

function renderSelectedAsset(assetId) {
    AppState.selectedAssetId = assetId;
    const panel = document.getElementById("asset-details");
    if (!panel) return;
    const item = assetId == null ? null : AppState.impactAssets.find(
        asset => String(asset.id) === String(assetId));
    if (!item) {
        panel.textContent = "Select an asset on the map or in Impact.";
        return;
    }
    const view = AppState.damageView;
    const key = damageMetricKey(item.aggregated, view);
    const distribution = item.damage?.[key] || {};
    const count = item.aggregated && view.metric === "count";
    const title = item.aggregated ? (count ? "Expected units" :
        "Fraction of evaluated units") : "Damage probability";
    const levels = AppState.damageScale?.levels || [];
    const selected = view.mode === "exceed" ? levels.slice(1) : levels;
    panel.innerHTML = [
        detailRow("Asset ID", item.id),
        detailRow("Name", item.name),
        detailRow("Type", item.aggregated ? "Aggregated" : "Individual"),
        detailRow("Critical", item.critical == null ? "Not specified" :
            item.critical ? "Yes" : "No"),
        detailRow("Exposure units", formatNumber(item.n_units, 0)),
        detailRow("Evaluated units", formatNumber(item.evaluated_units, 0)),
        detailRow("Coverage", formatDamageMetric(item.coverage_fraction, false)),
        `<div class="ground-motion-details">
            <h3 class="impact-state-caption">Ground motion used in impact</h3>
            ${Object.entries(item.ground_motion || {}).map(([imt, value]) =>
                detailRow(safeValue(imt), [
                    formatGroundMotionValue(value.median) + " " +
                        (value.unit || "unit unspecified"),
                    "σ ln(IM): " + formatGroundMotionValue(value.sigma_ln),
                    "Provider: " + (value.provider_id || "unspecified")
                ].join(" · "))).join("") || "Unavailable"}
        </div>`,
        `<div class="asset-damage-distribution">
            <h3 class="impact-state-caption">${title} · ${view.mode === "exceed" ?
                "Exceedance" : "State"}</h3>
            ${selected.map(level => detailRow(safeValue(damageLevelLabel(level)),
                formatDamageMetric(distribution[level], count))).join("")}
        </div>`
    ].join("");
}
