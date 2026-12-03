"use strict";

let map = null;
let assetHighlightLayer = null;
let damageData = null;
let sourceLayers = null;
let additionalLayer = null;
const mapLayers = new Map();

const DEFAULT_MAP_CENTER = [46.15, 13.10];
const DEFAULT_MAP_ZOOM = 8;
const MAP_PANES = {
    spatial: 405, exposure: 410, aggregated: 420, additional: 425,
    individual: 430, groundMotion: 440, source: 450, highlight: 460
};
const MAP_CHECKS = {
    source: "map-source", aggregated: "map-aggregated",
    individual: "map-individual", exposure: "map-exposure",
    groundMotion: "map-ground-motion"
};

function initMap() {
    map = L.map("map", {zoomControl: true})
        .setView(DEFAULT_MAP_CENTER, DEFAULT_MAP_ZOOM);
    for (const [name, zIndex] of Object.entries(MAP_PANES)) {
        const pane = map.createPane(name);
        pane.style.zIndex = zIndex;
        if (name === "highlight" || name === "spatial")
            pane.style.pointerEvents = "none";
    }
    L.tileLayer("https://{s}.tile.openstreetmap.org/{z}/{x}/{y}.png", {
        maxZoom: 19, attribution: "&copy; OpenStreetMap contributors"
    }).addTo(map);
    if (typeof ResizeObserver !== "undefined") {
        const observer = new ResizeObserver(() => refreshMapSize());
        observer.observe(document.getElementById("map"));
    }
    setTimeout(refreshMapSize, 100);
    return map;
}

function removeOverlay(name) {
    const layer = mapLayers.get(name);
    if (layer && map) map.removeLayer(layer);
    mapLayers.delete(name);
}

function installOverlay(name, layer) {
    removeOverlay(name);
    if (layer) mapLayers.set(name, layer);
    syncOverlayVisibility();
}

function syncOverlayVisibility() {
    if (!map) return;
    for (const [name, layer] of mapLayers) {
        const visible = name === "additional" || AppState.mapVisibility[name];
        if (visible && !map.hasLayer(layer)) layer.addTo(map);
        if (!visible && map.hasLayer(layer)) map.removeLayer(layer);
    }
}

function clearScenarioLayer() {
    damageData = null;
    additionalLayer = null;
    for (const name of ["aggregated", "individual", "exposure",
        "groundMotion", "additional"]) removeOverlay(name);
    clearAssetHighlight();
    syncMapControls();
}

function clearAssetHighlight() {
    if (assetHighlightLayer && map) map.removeLayer(assetHighlightLayer);
    assetHighlightLayer = null;
}

function clearEpicenter() {
    sourceLayers = null;
    removeOverlay("source");
    const note = document.getElementById("map-source-note");
    if (note) note.textContent = "";
}

function validCoordinates(lon, lat) {
    return Number.isFinite(lon) && Number.isFinite(lat) &&
        Math.abs(lon) <= 180 && Math.abs(lat) <= 90;
}

function unwrapLongitude(lon, reference) {
    return reference + ((((lon - reference + 180) % 360) + 360) % 360) - 180;
}

// Display the archived corners; never reconstruct a scientific rupture.
// Their order is upper-start, upper-end, lower-end, lower-start.
function sourceProjection(source, referenceLongitude) {
    const rupture = source?.rupture;
    const vertices = rupture?.vertices;
    if (source?.source_geometry !== "finite" || !Array.isArray(vertices) ||
            vertices.length !== 4 || vertices.some(point =>
                !validCoordinates(point?.longitude, point?.latitude) ||
                !Number.isFinite(point?.elevation_m))) return null;
    const reference = Number.isFinite(referenceLongitude)
        ? referenceLongitude : vertices[0].longitude;
    const points = vertices.map(point => [point.latitude,
        unwrapLongitude(point.longitude, reference)]);
    const dip = rupture.dip;
    if (!Number.isFinite(dip) || dip < 0 || dip > 90 ||
            !Number.isFinite(rupture.strike)) return null;
    const vertical = Number.isFinite(dip) && Math.abs(dip - 90) < 1e-6;
    const horizontal = Number.isFinite(dip) && Math.abs(dip) < 1e-6;
    const bearing = !horizontal && Number.isFinite(rupture.strike)
        ? ((rupture.strike + 90) % 360 + 360) % 360 : null;
    const surface = Number.isFinite(rupture.ztor_km) &&
        Math.abs(rupture.ztor_km) <= 1e-6;
    const midpoint = (a, b) => [(a[0] + b[0]) / 2, (a[1] + b[1]) / 2];
    return {points, upper: points.slice(0, 2), lower: points.slice(2),
        vertical, horizontal, bearing, surface,
        dipStart: midpoint(points[0], points[1]),
        dipEnd: midpoint(points[2], points[3])};
}

function distinctSourceProjections(sources, referenceLongitude) {
    const result = new Map();
    for (const source of Array.isArray(sources) ? sources : []) {
        const projection = sourceProjection(source, referenceLongitude);
        if (!projection) continue;
        const rupture = source.rupture;
        const key = JSON.stringify([rupture.vertices.map(point =>
            [point.longitude, point.latitude, point.elevation_m]),
            rupture.strike, rupture.dip, rupture.ztor_km]);
        if (!result.has(key)) result.set(key, {projection, rupture, providers: []});
        const entry = result.get(key);
        if (!entry.providers.includes(source.provider_id))
            entry.providers.push(source.provider_id);
    }
    return Array.from(result.values());
}

function setEpicenter(event, sources = []) {
    clearEpicenter();
    if (!map) return;
    const group = L.layerGroup();
    const lat = event?.latitude;
    const lon = event?.longitude;
    if (validCoordinates(lon, lat)) {
        const icon = L.divIcon({className: "epicenter-marker", html: "★",
            iconSize: [28, 28], iconAnchor: [14, 14]});
        L.marker([lat, lon], {icon, pane: "source", zIndexOffset: 1000})
            .bindTooltip("Epicenter").addTo(group);
    }
    const projections = distinctSourceProjections(sources, lon);
    for (const [index, entry] of projections.entries()) {
        const {projection: p, rupture: r, providers} = entry;
        const color = ["#155e75", "#7c3aed", "#9a3412", "#166534"][index % 4];
        const description = `<strong>Resolved rupture</strong><br>
            Provider: ${safeValue(providers.join(", "))}<br>
            Strike: ${formatPopupNumber(r.strike, 1)}° · Dip: ${formatPopupNumber(r.dip, 1)}°<br>
            Upper edge depth: ${formatPopupNumber(r.ztor_km, 2)} km<br>
            ${p.bearing == null ? "" : "Dip azimuth: " + formatPopupNumber(p.bearing, 1) + "°<br>"}
            Projected on map; not a topographic intersection.`;
        const style = {pane: "source", color, weight: 2, opacity: 0.95};
        if (!p.vertical) {
            L.polygon(p.points, {...style, fillColor: color,
                fillOpacity: 0.12, dashArray: "5 4"})
                .bindPopup(description).addTo(group);
            L.polyline(p.lower, {...style, dashArray: "3 4"})
                .bindPopup(description).addTo(group);
        }
        L.polyline(p.upper, {...style, weight: 3,
            dashArray: p.surface ? null : "7 4"})
            .bindTooltip(p.surface ?
                "Upper edge reaches reference surface (not terrain trace)" :
                p.vertical ? "Vertical rupture: projected upper edge" :
                "Projected upper rupture edge")
            .bindPopup(description).addTo(group);
        if (!p.vertical && !p.horizontal && p.bearing != null) {
            L.polyline([p.dipStart, p.dipEnd], {...style, weight: 2})
                .addTo(group);
            const icon = L.divIcon({className: "source-dip-marker",
                html: '<span style="display:inline-block;transform:rotate(' +
                    p.bearing + 'deg);color:' + color + '">↑</span>',
                iconSize: [24, 24], iconAnchor: [12, 12]});
            L.marker(p.dipEnd, {icon, pane: "source", interactive: false})
                .addTo(group);
        }
    }
    sourceLayers = {projections, epicenter: validCoordinates(lon, lat)};
    installOverlay("source", group);
    const note = document.getElementById("map-source-note");
    if (note) {
        const finite = Array.isArray(sources) ?
            sources.filter(s => s.source_geometry === "finite") : [];
        const invalid = finite.filter(s => !sourceProjection(s, lon)).length;
        note.textContent = projections.length ?
            projections.length + " distinct archived rupture projection(s)." +
                (invalid ? " Some finite geometry unavailable." : "") :
            finite.length ? "Finite rupture vertices unavailable; epicenter only." :
            sources?.length ? "No finite rupture reported; epicenter only." :
            "Resolved rupture unavailable; epicenter only if coordinates exist.";
    }
    updateMapLegend();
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
const INDIVIDUAL_COLORS = [
    "#f1e8fa", "#e0c8f2", "#c5a1e5", "#a779d5",
    "#8950bf", "#6e35a6", "#4c1d75"
];
const GM_COLORS = ["#d9f0e9", "#9bd8d2", "#55b7bd", "#277d9e", "#174b78"];

function getDamageColor(value, count = isCountView(), colors = DAMAGE_COLORS) {
    if (!Number.isFinite(value) || value < 0) return "#9ca3af";
    if (value === 0) return "#ffffff";
    const breaks = count ? COUNT_BREAKS : FRACTION_BREAKS;
    const index = breaks.findIndex(limit => value < limit);
    return colors[index < 0 ? colors.length - 1 : index];
}

function damageStyle(feature, pane) {
    const asset = feature.properties || {};
    const count = asset.aggregated === true && isCountView();
    const colors = asset.aggregated === false && isCountView()
        ? INDIVIDUAL_COLORS : DAMAGE_COLORS;
    return {pane, color: asset.critical ? "#111827" : "#374151",
        weight: asset.critical ? 2 : 0.7, opacity: 0.85,
        fillColor: getDamageColor(damageMetricValue(asset), count, colors),
        fillOpacity: AppState.mapImpactOpacity};
}

function bindScenarioPopup(feature, layer) {
    const asset = feature.properties || {};
    const count = asset.aggregated === true && isCountView();
    const metric = count ? "Expected units" : asset.aggregated ?
        "Fraction of evaluated units" : "Probability";
    const html = `<div class="popup-title">${safeValue(asset.name)}</div>
        <div>Asset ID: ${safeValue(asset.id ?? feature.id)}</div>
        <div>Type: ${asset.aggregated ? "Aggregated" : "Individual"}</div>
        <div>Evaluated / inventory: ${formatPopupNumber(asset.evaluated_units, 0)} /
            ${formatPopupNumber(asset.n_units, 0)}</div>
        <div>${metric} · ${safeValue(damageLevelLabel(AppState.damageView.level))}:
            ${formatDamageMetric(damageMetricValue(asset), count)}</div>
        <div>Geometry: ${asset.geometry_source === "reference_location" ?
            "Reference point" : "Model geometry"}</div>`;
    layer.bindPopup(html);
    layer.on("click", () => {
        renderSelectedAsset(asset.id ?? feature.id);
        restoreAssetHighlight();
    });
}

function makeDamageOverlay(data, pane) {
    const aggregated = pane === "aggregated";
    return L.geoJSON(data, {
        pane, filter: feature => feature.properties?.aggregated === aggregated,
        style: feature => damageStyle(feature, pane),
        pointToLayer: (feature, latlng) => L.circleMarker(latlng, {
            ...damageStyle(feature, pane),
            radius: aggregated ? 8 : 5, dashArray: aggregated ? "3 2" : null,
            weight: feature.properties?.critical ? 3 : 1.5
        }),
        onEachFeature: bindScenarioPopup
    });
}

function referenceFeatures(assets) {
    return {type: "FeatureCollection", features: assets.flatMap(asset => {
        const location = asset.reference_location;
        if (!validCoordinates(location?.longitude, location?.latitude)) return [];
        return [{type: "Feature", id: asset.id,
            properties: {...asset, geometry_source: "reference_location"},
            geometry: {type: "Point", coordinates:
                [location.longitude, location.latitude]}}];
    })};
}

function rebuildExposure() {
    if (!map) return;
    if (!AppState.mapVisibility.exposure) {
        removeOverlay("exposure");
        return;
    }
    const data = damageData || referenceFeatures(AppState.impactAssets);
    const style = {pane: "exposure", color: "#475569", weight: 1.2,
        opacity: 0.8, fill: false, dashArray: "4 3"};
    installOverlay("exposure", L.geoJSON(data, {
        pane: "exposure", style: () => style,
        pointToLayer: (feature, latlng) => L.circleMarker(latlng, {
            ...style, radius: feature.properties?.aggregated ? 8 : 5
        }),
        onEachFeature: (feature, layer) => {
            const asset = feature.properties || {};
            layer.bindPopup(`Exposure · ${safeValue(asset.name)}<br>
                Asset ID: ${safeValue(asset.id)}<br>
                Inventory units: ${formatPopupNumber(asset.n_units, 0)}`);
            layer.on("click", () => {
                renderSelectedAsset(asset.id);
                restoreAssetHighlight();
            });
        }
    }));
}

function rebuildDamageOverlays({fit = false} = {}) {
    if (!map || !damageData) return;
    for (const pane of ["aggregated", "individual"]) {
        installOverlay(pane, makeDamageOverlay(damageData, pane));
    }
    rebuildExposure();
    if (fit) {
        const bounds = L.latLngBounds([]);
        for (const name of ["aggregated", "individual"]) {
            const layer = mapLayers.get(name);
            if (layer?.getBounds().isValid()) bounds.extend(layer.getBounds());
        }
        if (bounds.isValid()) map.fitBounds(bounds, {padding: [20, 20], maxZoom: 15});
    }
    syncMapControls();
    updateMapLegend();
    restoreAssetHighlight();
}

function setScenarioLayer(geojson, {layerName = "damage", fit = true} = {}) {
    if (!map || !geojson) return;
    if (layerName === "damage") {
        damageData = geojson;
        rebuildDamageOverlays({fit});
    } else {
        additionalLayer = layerName;
        const style = {pane: "additional", color: "#64748b",
            weight: 1.5, fillOpacity: 0.18};
        installOverlay("additional", L.geoJSON(geojson, {
            pane: "additional", style: () => style,
            pointToLayer: (_, latlng) => L.circleMarker(latlng, {...style, radius: 5})
        }));
    }
    refreshMapSize();
}

function clearAdditionalLayer() {
    additionalLayer = null;
    removeOverlay("additional");
}

// Known identical units can share a scale across providers. Undeclared
// units are never merged across provider IDs.
function groundMotionChoices(assets) {
    const choices = new Map();
    for (const asset of assets) {
        for (const [imt, value] of Object.entries(asset.ground_motion || {})) {
            if (!Number.isFinite(value?.median)) continue;
            const unit = typeof value.unit === "string" && value.unit.trim()
                ? value.unit : null;
            const provider = unit ? null : value.provider_id || "unspecified";
            const key = JSON.stringify([imt, unit, provider]);
            if (!choices.has(key)) choices.set(key, {key, imt, unit, provider});
        }
    }
    return Array.from(choices.values()).sort((a, b) =>
        (a.imt === "PGA" ? 0 : 1) - (b.imt === "PGA" ? 0 : 1) ||
        a.key.localeCompare(b.key));
}

function groundMotionValue(asset, choice, quantity = AppState.groundMotionQuantity) {
    if (!choice) return null;
    const value = asset.ground_motion?.[choice.imt];
    if (!value) return null;
    const unit = typeof value.unit === "string" && value.unit.trim()
        ? value.unit : null;
    if (unit !== choice.unit || (!unit &&
            (value.provider_id || "unspecified") !== choice.provider)) return null;
    const number = value[quantity];
    return Number.isFinite(number) && number >= 0 ? number : null;
}

function formatGroundMotionValue(value) {
    return Number.isFinite(value) ? Number(value.toPrecision(4)).toString() :
        "Unavailable";
}

function groundMotionScale(assets, choice, quantity) {
    let maximum = 0, available = 0;
    for (const asset of assets) {
        const value = groundMotionValue(asset, choice, quantity);
        if (value === null) continue;
        maximum = Math.max(maximum, value);
        available++;
    }
    return {maximum, available};
}

function groundMotionColor(value, maximum) {
    if (!Number.isFinite(value) || value < 0) return "#9ca3af";
    if (maximum <= 0) return GM_COLORS[0];
    const index = Math.min(GM_COLORS.length - 1,
        Math.floor(value / maximum * GM_COLORS.length));
    return GM_COLORS[index];
}

function selectedGroundMotionChoice() {
    return groundMotionChoices(AppState.impactAssets).find(
        item => item.key === AppState.groundMotionChoice) || null;
}

function groundMotionTitle(choice) {
    if (!choice) return "Ground motion unavailable";
    return choice.imt + (AppState.groundMotionQuantity === "sigma_ln"
        ? " · σ ln(IM)" : " median · " + (choice.unit || "unit unspecified")) +
        (choice.provider ? " · " + choice.provider : "");
}

function rebuildGroundMotion() {
    if (!map) return;
    removeOverlay("groundMotion");
    const choice = selectedGroundMotionChoice();
    if (!choice || !AppState.mapVisibility.groundMotion) {
        updateMapLegend();
        return;
    }
    const quantity = AppState.groundMotionQuantity;
    const {maximum, available} = groundMotionScale(
        AppState.impactAssets, choice, quantity);
    // Draw only at the reference sites actually associated with the impact
    // values. No area filling, smoothing, or interpolation is performed.
    const data = referenceFeatures(AppState.impactAssets);
    installOverlay("groundMotion", L.geoJSON(data, {
        pane: "groundMotion",
        pointToLayer: (feature, latlng) => L.circleMarker(latlng, {
            pane: "groundMotion", radius: 5,
            color: "#16354b", weight: 1,
            dashArray: feature.properties?.aggregated ? "3 2" : null,
            fillColor: groundMotionColor(
                groundMotionValue(feature.properties, choice, quantity), maximum),
            fillOpacity: AppState.mapGroundMotionOpacity
        }),
        onEachFeature: (feature, layer) => {
            const asset = feature.properties;
            const value = groundMotionValue(asset, choice, quantity);
            const gm = value === null ? null : asset.ground_motion[choice.imt];
            layer.bindPopup(`<strong>${safeValue(groundMotionTitle(choice))}</strong><br>
                ${safeValue(asset.name)} · ${safeValue(asset.id)}<br>
                Value: ${formatGroundMotionValue(value)}<br>
                Median: ${formatGroundMotionValue(gm?.median)} ${safeValue(gm?.unit || "")}<br>
                σ ln(IM): ${formatGroundMotionValue(gm?.sigma_ln)}<br>
                Provider: ${safeValue(gm?.provider_id)}<br>
                Impact reference location, not a continuous field.`);
            layer.on("click", () => {
                renderSelectedAsset(asset.id);
                restoreAssetHighlight();
            });
        }
    }));
    const note = document.getElementById("map-gm-note");
    if (note) note.textContent = available + " / " + data.features.length +
        " reference assets with selected values; no interpolation.";
    updateMapLegend();
    restoreAssetHighlight();
}

function syncMapControls() {
    const choices = groundMotionChoices(AppState.impactAssets);
    if (!choices.some(item => item.key === AppState.groundMotionChoice))
        AppState.groundMotionChoice = choices[0]?.key || "";
    const selector = document.getElementById("map-imt");
    if (selector) {
        const current = Array.from(selector.options, option => option.value);
        if (JSON.stringify(current) !== JSON.stringify(choices.map(c => c.key))) {
            selector.replaceChildren();
            for (const choice of choices) {
                const option = document.createElement("option");
                option.value = choice.key;
                option.textContent = choice.imt + " · " +
                    (choice.unit || "unit unspecified") +
                    (choice.provider ? " · " + choice.provider : "");
                selector.appendChild(option);
            }
        }
        selector.value = AppState.groundMotionChoice;
        selector.disabled = choices.length === 0;
    }
    for (const [name, id] of Object.entries(MAP_CHECKS)) {
        const control = document.getElementById(id);
        if (!control) continue;
        control.checked = AppState.mapVisibility[name];
        control.disabled = name === "groundMotion" ? !choices.length :
            name === "exposure" ? !AppState.impactAssets.length && !damageData :
            name === "source" ? false :
            !damageData?.features.some(f => f.properties?.aggregated ===
                (name === "aggregated"));
    }
    const quantity = document.getElementById("map-gm-quantity");
    if (quantity) {
        quantity.disabled = !choices.length;
        quantity.value = AppState.groundMotionQuantity;
    }
    const note = document.getElementById("map-gm-note");
    if (note && (!choices.length || !AppState.mapVisibility.groundMotion))
        note.textContent = choices.length ?
            "Values used in impact; displayed only at reference sites." :
            "No archived IMT values available.";
}

function updateGroundMotionLayers() {
    syncMapControls();
    rebuildExposure();
    rebuildGroundMotion();
    syncOverlayVisibility();
    updateMapLegend();
}

function findVisibleAssetLayer(assetId) {
    if (!map || assetId == null) return null;
    for (const name of ["individual", "aggregated", "groundMotion", "exposure"]) {
        const layer = mapLayers.get(name);
        if (!layer || !map.hasLayer(layer)) continue;
        let match = null;
        layer.eachLayer(item => {
            if (String(item.feature?.properties?.id ?? item.feature?.id) ===
                    String(assetId)) match = item;
        });
        if (match) return match;
    }
    return null;
}

function highlightImpactAsset(assetId, navigate = true) {
    clearAssetHighlight();
    const match = findVisibleAssetLayer(assetId);
    if (!match) return false;
    const style = {pane: "highlight", color: "#2563eb", weight: 3,
        fillOpacity: 0.08, interactive: false};
    assetHighlightLayer = L.geoJSON(match.feature, {
        pane: "highlight", interactive: false, style: () => style,
        pointToLayer: (_, latlng) => L.circleMarker(latlng, {...style, radius: 11})
    }).addTo(map);
    if (navigate) {
        if (typeof match.getLatLng === "function") map.panTo(match.getLatLng());
        else if (typeof match.getBounds === "function" && match.getBounds().isValid())
            map.fitBounds(match.getBounds(), {padding: [30, 30], maxZoom: 16});
        match.openPopup();
    }
    return true;
}

function restoreAssetHighlight() {
    if (AppState.selectedAssetId != null)
        highlightImpactAsset(AppState.selectedAssetId, false);
}

function setLegend(items) {
    const legend = document.getElementById("legend-content");
    if (!legend) return;
    legend.innerHTML = items.length ? items.map(item => item.heading
        ? `<div class="legend-heading">${safeValue(item.label)}</div>`
        : `<div class="legend-row"><span class="legend-color${item.marker ?
            " legend-" + item.marker : ""}" style="background:${item.color};"></span>
            <span>${safeValue(item.label)}</span></div>`).join("") :
        '<div class="empty-state">No visible thematic layers</div>';
}

function damageLegend(count, colors, heading) {
    const breaks = count ? COUNT_BREAKS : FRACTION_BREAKS;
    const format = value => count ? String(value) : Math.round(value * 100) + "%";
    const items = [{heading: true, label: heading}, {label: "0", color: "#ffffff"}];
    for (let i = 0; i <= breaks.length; i++) {
        const lower = i === 0 ? ">0" : format(breaks[i - 1]);
        items.push({label: i === breaks.length ? lower + "+" :
            lower + " – <" + format(breaks[i]), color: colors[i]});
    }
    items.push({label: "Unavailable", color: "#9ca3af"});
    return items;
}

function updateMapLegend() {
    const items = [];
    const shown = name => !!AppState.mapVisibility[name] &&
        mapLayers.has(name) && mapLayers.get(name).getLayers().length > 0;
    const aggregated = shown("aggregated");
    const individual = shown("individual");
    const count = isCountView();
    const level = damageLevelLabel(AppState.damageView.level);
    if (aggregated && individual && !count) {
        items.push(...damageLegend(false, DAMAGE_COLORS, "Fraction / probability · " + level));
    } else {
        if (aggregated) items.push(...damageLegend(count, DAMAGE_COLORS,
            (count ? "Expected units" : "Evaluated-unit fraction") + " · " + level));
        if (individual) items.push(...damageLegend(false,
            count ? INDIVIDUAL_COLORS : DAMAGE_COLORS, "Individual probability · " + level));
    }
    if (aggregated) items.push({label: "Aggregate reference point", color: "#fff",
        marker: "aggregate-point"});
    if (individual) items.push({label: "Individual point", color: "#fff",
        marker: "individual-point"});
    if (aggregated || individual) items.push({label: "Critical asset outline",
        color: "transparent", marker: "critical"});
    if (shown("exposure")) items.push({heading: true, label: "Exposure outlines"});
    if (shown("groundMotion")) {
        const choice = selectedGroundMotionChoice();
        const {maximum, available} = groundMotionScale(
            AppState.impactAssets, choice, AppState.groundMotionQuantity);
        items.push({heading: true, label: groundMotionTitle(choice)});
        if (available && maximum === 0) items.push({label: "0", color: GM_COLORS[0]});
        else if (available) {
            for (let i = 0; i < GM_COLORS.length; i++) {
                const lo = formatGroundMotionValue(i * maximum / GM_COLORS.length);
                const hi = formatGroundMotionValue((i + 1) * maximum / GM_COLORS.length);
                items.push({label: lo + (i === GM_COLORS.length - 1 ?
                    " – " : " – <") + hi, color: GM_COLORS[i]});
            }
        }
        items.push({label: "Unavailable / different unit", color: "#9ca3af"});
        items.push({heading: true, label: "Relative scale · reference sites only"});
    }
    if (AppState.mapVisibility.source && sourceLayers?.projections.length) {
        items.push({heading: true, label: "Source · projected rupture"});
        items.push({label: "Upper edge / reference surface edge",
            color: "#155e75"});
    }
    if (additionalLayer) items.push({heading: true, label: "Archived layer: " + additionalLayer});
    setLegend(items);
}

function toggleLegend() {
    document.getElementById("map-legend")?.classList.toggle("collapsed");
}

function bindMapControls() {
    document.getElementById("btn-toggle-legend")?.addEventListener("click", toggleLegend);
    for (const [name, id] of Object.entries(MAP_CHECKS)) {
        const control = document.getElementById(id);
        if (!control) continue;
        control.addEventListener("change", () => {
            AppState.mapVisibility[name] = control.checked;
            if (name === "groundMotion") rebuildGroundMotion();
            if (name === "exposure") rebuildExposure();
            syncMapControls();
            syncOverlayVisibility();
            updateMapLegend();
            restoreAssetHighlight();
        });
    }
    document.getElementById("map-imt")?.addEventListener("change", event => {
        AppState.groundMotionChoice = event.target.value;
        rebuildGroundMotion();
    });
    document.getElementById("map-gm-quantity")?.addEventListener("change", event => {
        AppState.groundMotionQuantity = event.target.value;
        rebuildGroundMotion();
    });
    document.getElementById("map-impact-opacity")?.addEventListener("input", event => {
        AppState.mapImpactOpacity = Number(event.target.value);
        for (const name of ["aggregated", "individual"])
            mapLayers.get(name)?.setStyle({fillOpacity: AppState.mapImpactOpacity});
    });
    document.getElementById("map-gm-opacity")?.addEventListener("input", event => {
        AppState.mapGroundMotionOpacity = Number(event.target.value);
        mapLayers.get("groundMotion")?.setStyle({fillOpacity: AppState.mapGroundMotionOpacity});
    });
}

function refreshMapSize() {
    if (map) map.invalidateSize({pan: false});
}
