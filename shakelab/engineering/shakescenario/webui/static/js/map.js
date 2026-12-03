"use strict";

let map = null;
let scenarioLayer = null;
let assetHighlightLayer = null;
let epicenterLayer = null;

const DEFAULT_MAP_CENTER = [46.15, 13.10];
const DEFAULT_MAP_ZOOM = 8;

function initMap() {
    map = L.map("map", {
        zoomControl: true
    }).setView(DEFAULT_MAP_CENTER, DEFAULT_MAP_ZOOM);

    L.tileLayer("https://{s}.tile.openstreetmap.org/{z}/{x}/{y}.png", {
        maxZoom: 19,
        attribution: "&copy; OpenStreetMap contributors"
    }).addTo(map);

    if (typeof ResizeObserver !== "undefined") {
        const observer = new ResizeObserver(() => refreshMapSize());
        observer.observe(document.getElementById("map"));
    }
    setTimeout(refreshMapSize, 100);
    setTimeout(refreshMapSize, 500);

    return map;
}

function clearScenarioLayer() {
    if (scenarioLayer !== null) {
        map.removeLayer(scenarioLayer);
        scenarioLayer = null;
    }
}

function clearAssetHighlight() {
    if (assetHighlightLayer !== null) {
        map.removeLayer(assetHighlightLayer);
        assetHighlightLayer = null;
    }
}

function clearEpicenter() {
    if (epicenterLayer !== null) {
        map.removeLayer(epicenterLayer);
        epicenterLayer = null;
    }
}

function setEpicenter(event) {
    clearEpicenter();

    if (!event) {
        return;
    }

    if (event.latitude === null || event.latitude === undefined ||
            event.longitude === null || event.longitude === undefined) return;
    const lat = Number(event.latitude);
    const lon = Number(event.longitude);

    if (!Number.isFinite(lat) || !Number.isFinite(lon) ||
            Math.abs(lat) > 90 || Math.abs(lon) > 180) {
        return;
    }

    const icon = L.divIcon({
        className: "epicenter-marker",
        html: "★",
        iconSize: [28, 28],
        iconAnchor: [14, 14]
    });

    epicenterLayer = L.marker([lat, lon], {
        icon: icon,
        zIndexOffset: 1000
    }).addTo(map);
}

function getFeatureValue(feature, keys) {
    if (!feature || !feature.properties) {
        return null;
    }

    for (const key of keys) {
        if (feature.properties[key] !== undefined) {
            return feature.properties[key];
        }
    }

    return null;
}

function formatPopupNumber(value, decimals = 1) {
    if (value === null || value === undefined || value === "") return "-";
    const number = Number(value);

    if (!Number.isFinite(number)) {
        return "-";
    }

    return number.toFixed(decimals);
}

const COUNT_BREAKS = [5, 20, 50, 100, 200, 500];
const FRACTION_BREAKS = [0.01, 0.05, 0.10, 0.25, 0.50, 0.75];
const DAMAGE_COLORS = [
    "#fff3c9", "#fee8a8", "#fdd17a", "#fdae61",
    "#f46d43", "#d73027", "#a50026"
];

function getDamageColor(value, count = isCountView()) {
    if (!Number.isFinite(value) || value < 0) return "#9ca3af";
    if (value === 0) return "#ffffff";
    const breaks = count ? COUNT_BREAKS : FRACTION_BREAKS;
    const index = breaks.findIndex(limit => value < limit);
    return DAMAGE_COLORS[index < 0 ? DAMAGE_COLORS.length - 1 : index];
}

function styleScenarioFeature(feature, layerName = "damage") {
    const asset = feature.properties || {};
    return {
        color: asset.critical ? "#111827" : "#374151",
        weight: asset.critical ? 2 : 0.7,
        opacity: 0.8,
        fillColor: layerName === "damage" ?
            getDamageColor(damageMetricValue(asset)) : "#64748b",
        fillOpacity: 0.65
    };
}

function bindScenarioPopup(feature, layer) {
    const asset = feature.properties || {};
    const html = `
        <div class="popup-title">${safeValue(asset.name)}</div>
        <div class="popup-row"><span class="popup-label">Asset ID</span>
            <span>${safeValue(asset.id ?? feature.id)}</span></div>
        <div class="popup-row"><span class="popup-label">Type</span>
            <span>${asset.aggregated === true ? "Aggregated" :
                asset.aggregated === false ? "Individual" : "Unavailable"}</span></div>
        <div class="popup-row"><span class="popup-label">Evaluated / inventory</span>
            <span>${formatPopupNumber(asset.evaluated_units, 0)} /
                ${formatPopupNumber(asset.n_units, 0)}</span></div>
        <div class="popup-row"><span class="popup-label">${safeValue(damageMetricLabel())}</span>
            <span>${formatDamageMetric(damageMetricValue(asset))}</span></div>
        <div class="popup-row"><span class="popup-label">Geometry</span>
            <span>${asset.geometry_source === "reference_location" ?
                "Reference point" : "Model geometry"}</span></div>`;
    layer.bindPopup(html);
    layer.on("click", () => renderSelectedAsset(asset.id ?? feature.id));
}

function pointToLayer(feature, latlng, layerName = "damage") {
    const asset = feature.properties || {};
    const style = styleScenarioFeature(feature, layerName);
    // Geometry does not determine asset semantics. A dashed aggregate
    // reference point differs from a solid single-building marker.
    return L.circleMarker(latlng, {
        ...style,
        radius: asset.aggregated === true ? 8 : 5,
        dashArray: asset.aggregated === true ? "3 2" : null,
        weight: asset.critical ? 3 : 1.5,
        fillOpacity: 0.9
    });
}

function setScenarioLayer(geojson, { layerName = "damage", fit = true } = {}) {
    clearScenarioLayer();
    clearAssetHighlight();

    if (!geojson) {
        return;
    }

    scenarioLayer = L.geoJSON(geojson, {
        filter: feature => layerName !== "damage" ||
            assetInDamageGroup(feature.properties || {}),
        style: feature => styleScenarioFeature(feature, layerName),
        pointToLayer: (feature, latlng) => pointToLayer(feature, latlng, layerName),
        onEachFeature: bindScenarioPopup
    }).addTo(map);

    try {
        const bounds = scenarioLayer.getBounds();
        if (fit && bounds.isValid()) {
            map.fitBounds(bounds, {
                padding: [20, 20]
            });
        }
    } catch (error) {
        console.warn("Unable to fit map bounds:", error);
    }

    setTimeout(refreshMapSize, 100);
}

function highlightImpactAsset(assetId) {
    clearAssetHighlight();
    if (!scenarioLayer || !assetId) return false;
    let match = null;
    scenarioLayer.eachLayer(layer => {
        const feature = layer.feature;
        const id = getFeatureValue(feature, ["asset_id", "id"]) ??
            feature?.id;
        if (id !== null && id !== undefined &&
                String(id) === String(assetId)) match = layer;
    });
    if (!match) return false;
    assetHighlightLayer = L.geoJSON(match.feature, {
        interactive: false,
        style: { color: "#2563eb", weight: 3, fillOpacity: 0.08 },
        pointToLayer: (_, latlng) => L.circleMarker(latlng, {
            radius: 11, color: "#2563eb", weight: 3, fillOpacity: 0.08,
            interactive: false
        })
    }).addTo(map);
    if (typeof match.getLatLng === "function") {
        map.panTo(match.getLatLng());
    } else if (typeof match.getBounds === "function") {
        const bounds = match.getBounds();
        if (bounds.isValid()) map.fitBounds(bounds, { padding: [30, 30] });
    }
    match.openPopup();
    return true;
}

function setLegend(items) {
    const legend = document.getElementById("legend-content");

    if (!legend) {
        return;
    }

    if (!items || items.length === 0) {
        legend.innerHTML = "<div class=\"empty-state\">No legend</div>";
        return;
    }

    legend.innerHTML = items.map((item) => {
        return `
            <div class="legend-row">
                <span class="legend-color${item.marker === "aggregate" ?
                    " legend-aggregate-point" : item.marker === "individual" ?
                    " legend-individual-point" : item.marker === "critical" ?
                    " legend-critical" : ""}"
                      style="background:${item.color};"></span>
                <span>${safeValue(item.label)}</span>
            </div>
        `;
    }).join("");
}

function setDefaultDamageLegend() {
    const count = isCountView();
    const breaks = count ? COUNT_BREAKS : FRACTION_BREAKS;
    const format = value => count ? String(value) : Math.round(value * 100) + "%";
    const items = [{label: damageMetricLabel(), color: "transparent"},
        {label: "0", color: "#ffffff"}];
    for (let i = 0; i <= breaks.length; i++) {
        const lower = i === 0 ? ">0" : format(breaks[i - 1]);
        const label = i === breaks.length ? lower + "+" :
            lower + " – <" + format(breaks[i]);
        items.push({label, color: DAMAGE_COLORS[i]});
    }
    items.push({label: "Unavailable", color: "#9ca3af"});
    if (AppState.damageView.group !== "individual") {
        items.push({label: "Aggregate reference point", color: "#ffffff",
            marker: "aggregate"});
    }
    if (AppState.damageView.group !== "aggregated") {
        items.push({label: "Individual building", color: "#ffffff",
            marker: "individual"});
    }
    items.push({label: "Critical asset outline", color: "transparent",
        marker: "critical"});
    setLegend(items);
}

function toggleLegend() {
    const legend = document.getElementById("map-legend");

    if (legend) {
        legend.classList.toggle("collapsed");
    }
}

function bindMapControls() {
    const legendButton = document.getElementById("btn-toggle-legend");

    if (legendButton) {
        legendButton.addEventListener("click", toggleLegend);
    }
}

function refreshMapSize() {
    if (map) {
        map.invalidateSize({pan: false});
    }
}