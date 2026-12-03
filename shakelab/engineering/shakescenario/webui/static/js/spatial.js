"use strict";

// Optional spatial products are independent of impact reference sites.
const SPATIAL_COLORS = ["#440154", "#414487", "#2a788e", "#22a884",
    "#7ad151", "#fde725"];
const SpatialState = {
    jobId: null, products: [], data: null, layer: null, source: null,
    request: 0, catalogRequest: 0
};
const spatialElement = id => document.getElementById(id);
let spatialFormModel = null;

function spatialProviders(capability) {
    return (Array.isArray(capability?.providers) ? capability.providers : [])
        .filter(p => ["gmpe", "shakemap", "imt"].includes(p.backend) &&
            p.spatial_product);
}

function spatialNumber(value, name) {
    if (String(value).trim() === "" || !Number.isFinite(Number(value)))
        throw new Error(name + " must be a finite number.");
    return Number(value);
}

function spatialProductRequest(input, provider) {
    const id = input.id.trim();
    if (!/^[A-Za-z0-9][A-Za-z0-9_-]{0,63}$/.test(id))
        throw new Error("Invalid spatial product ID.");
    if (!provider || provider.id !== input.provider)
        throw new Error("Select an available provider.");
    const imts = input.imts.split(",").map(s => s.trim()).filter(Boolean);
    if (!imts.length || imts.length > 16 || new Set(imts).size !== imts.length)
        throw new Error("Select distinct IMTs (at most 16).");
    if (provider.backend === "gmpe" &&
            Array.isArray(provider.field_imts) &&
            imts.some(imt => !provider.field_imts.includes(imt))) {
        // SA(period) is also supported by the scientific adapter.
        const spectral = key => {
            const match = /^SA(?:-([0-9.]+)|\(([0-9.]+)\))$/i.exec(key);
            return match ? Number(match[1] || match[2]) : null;
        };
        if (imts.some(imt => !provider.field_imts.includes(imt) &&
            !(spectral(imt) !== null && provider.field_imts.some(key =>
                spectral(key) === spectral(imt)))))
            throw new Error("IMT unavailable for the selected GMPE.");
    }
    const result = {id, provider_id: provider.id, imts};
    if (provider.backend !== "gmpe") {
        if (provider.backend === "shakemap" &&
                imts.some(imt => imt.toUpperCase() === "MMI"))
            throw new Error("MMI is not supported as a lognormal field.");
        return result;
    }
    const spacing = spatialNumber(input.spacing, "Grid spacing");
    if (spacing <= 0) throw new Error("Grid spacing must be positive.");
    const mesh = {type: "regular", spacing_deg: spacing};
    if (input.domain === "bounds") {
        const bounds = input.bounds.split(",").map(v => spatialNumber(v, "Bounds"));
        const [w, s, e, n] = bounds;
        if (bounds.length !== 4 || !(w >= -180 && w < e && e <= 180 &&
                s >= -90 && s < n && n <= 90 && e - w <= 180))
            throw new Error("Use regional bounds: west, south, east, north.");
        mesh.bounds = bounds;
    } else {
        const margin = spatialNumber(input.margin, "Margin");
        if (margin < 0) throw new Error("Margin must be nonnegative.");
        mesh.domain = "model_extent";
        mesh.margin_deg = margin;
    }
    result.mesh = mesh;
    if (input.vs30.trim() !== "") {
        const vs30 = spatialNumber(input.vs30, "Vs30");
        if (vs30 <= 0) throw new Error("Vs30 must be positive.");
        result.site = {type: "constant", parameters: {vs30}};
    }
    return result;
}

function spatialFormProviders() {
    return spatialProviders(scenarioCapabilities[
        spatialElement("scenario-model")?.value]);
}

// Only selected field providers extend the shared event source form.
function spatialSourceCapability(capability) {
    const list = spatialElement("scenario-spatial-products");
    const selected = new Set(Array.from(list?.children || [], row =>
        row.querySelector('[data-field="provider"]').value));
    if (!selected.size || !Array.isArray(capability?.providers)) return capability;
    return {...capability, providers: capability.providers.map(provider =>
        provider.backend === "gmpe" && selected.has(provider.id)
            ? {...provider, potentially_used: true,
                source_inputs: provider.field_source_inputs || provider.source_inputs}
            : provider)};
}

function syncSpatialForm() {
    const list = spatialElement("scenario-spatial-products");
    if (!list) return;
    const model = spatialElement("scenario-model")?.value;
    if (model !== spatialFormModel) {
        list.replaceChildren();
        spatialFormModel = model;
    }
    const add = spatialElement("scenario-spatial-add");
    add.disabled = !spatialFormProviders().length || list.children.length >= 8;
    spatialElement("scenario-spatial-note").textContent =
        spatialFormProviders().length
            ? "Optional products. GMPE grids use constant reference site properties; imported products retain native coordinates."
            : "No spatial product provider verified for this model.";
}

function resetSpatialForm() {
    spatialElement("scenario-spatial-products")?.replaceChildren();
    syncSpatialForm();
}

function spatialOptions(select, choices, previous) {
    select.replaceChildren();
    for (const [value, label] of choices) {
        const option = document.createElement("option");
        option.value = value;
        option.textContent = label;
        select.appendChild(option);
    }
    if (choices.some(([key]) => key === previous)) select.value = previous;
    else if (choices.length) select.value = choices[0][0];
}

function addSpatialProduct() {
    const list = spatialElement("scenario-spatial-products");
    const providers = spatialFormProviders();
    if (!list || !providers.length || list.children.length >= 8) return;
    const row = document.createElement("fieldset");
    row.className = "spatial-product-form";
    // All dynamic provider names are assigned using textContent.
    row.innerHTML = '<legend>Ground-motion product</legend>' +
        '<label>Product ID <input data-field="id" maxlength="64"></label>' +
        '<label>Provider <select data-field="provider"></select></label>' +
        '<label>IMTs (comma-separated) <input data-field="imts" value="PGA"></label>' +
        '<p data-field="hint" class="source-info"></p>' +
        '<div data-field="grid" class="spatial-grid-form">' +
        '<label>Domain <select data-field="domain">' +
        '<option value="model_extent">Model extent</option>' +
        '<option value="bounds">Explicit bounds</option></select></label>' +
        '<label>Grid spacing (degrees) <input data-field="spacing" type="number" step="any" value="0.01"></label>' +
        '<label>Margin (degrees) <input data-field="margin" type="number" step="any" value="0.1"></label>' +
        '<label hidden>Bounds (W,S,E,N) <input data-field="bounds" placeholder="12,45.5,14,47"></label>' +
        '<label>Constant Vs30 (m/s, optional) <input data-field="vs30" type="number" step="any" placeholder="Model reference"></label>' +
        '</div><button type="button" data-field="remove">Remove product</button>';
    const field = name => row.querySelector('[data-field="' + name + '"]');
    const ids = Array.from(list.children, item =>
        item.querySelector('[data-field="id"]').value);
    let next = 1;
    while (ids.includes("field_" + next)) next++;
    field("id").value = "field_" + next;
    spatialOptions(field("provider"), providers.map(p =>
        [p.id, p.id + " · " + p.backend]));
    const update = () => {
        const provider = providers.find(p => p.id === field("provider").value);
        const gmpe = provider?.backend === "gmpe";
        field("grid").hidden = !gmpe;
        field("bounds").closest("label").hidden = field("domain").value !== "bounds";
        field("margin").closest("label").hidden = field("domain").value === "bounds";
        field("hint").textContent = gmpe
            ? "Available IMTs: " + (provider.field_imts || []).join(", ")
            : "Native coordinates; IMT availability depends on the event product.";
    };
    field("provider").addEventListener("change", () => {
        update();
        updateSourceConfiguration();
    });
    field("domain").addEventListener("change", update);
    field("remove").addEventListener("click", () => {
        row.remove();
        updateSourceConfiguration();
    });
    list.appendChild(row);
    update();
    updateSourceConfiguration();
}

function readSpatialForm() {
    const list = spatialElement("scenario-spatial-products");
    if (!list) return [];
    const providers = spatialFormProviders();
    const seen = new Set();
    return Array.from(list.children, row => {
        const input = Object.fromEntries([
            "id", "provider", "imts", "domain", "spacing", "margin", "bounds", "vs30"
        ].map(name => [name, row.querySelector('[data-field="' + name + '"]').value]));
        const product = spatialProductRequest(input,
            providers.find(p => p.id === input.provider));
        if (seen.has(product.id.toLowerCase()))
            throw new Error("Duplicate spatial product ID.");
        seen.add(product.id.toLowerCase());
        return product;
    });
}

function spatialScale(values, mode, minValue = "", maxValue = "") {
    const valid = value => Number.isFinite(value) &&
        (mode !== "log" || value > 0);
    let min = Infinity, max = -Infinity, count = 0;
    for (const value of values) {
        if (!valid(value)) continue;
        min = Math.min(min, value);
        max = Math.max(max, value);
        count++;
    }
    if (String(minValue).trim() !== "") min = spatialNumber(minValue, "Minimum");
    if (String(maxValue).trim() !== "") max = spatialNumber(maxValue, "Maximum");
    if (count && (!valid(min) || !valid(max) || max < min))
        throw new Error("Invalid colour range for selected scale.");
    const transform = mode === "log" ? Math.log : value => value;
    const color = value => {
        if (!count || !valid(value)) return null;
        const fraction = max === min ? 0.5 :
            (transform(value) - transform(min)) / (transform(max) - transform(min));
        return SPATIAL_COLORS[Math.max(0, Math.min(SPATIAL_COLORS.length - 1,
            Math.floor(fraction * SPATIAL_COLORS.length)))];
    };
    return {min, max, count, color, mode};
}

function spatialAxisEdges(axis) {
    if (axis.length < 2) return null;
    const result = [axis[0] - (axis[1] - axis[0]) / 2];
    for (let i = 1; i < axis.length; i++)
        result.push((axis[i - 1] + axis[i]) / 2);
    result.push(axis.at(-1) + (axis.at(-1) - axis.at(-2)) / 2);
    return result;
}

function validSpatialData(data, product, imt, quantity) {
    if (!data || data.id !== product.id || data.imt !== imt ||
            data.quantity !== quantity || data.kind !== product.kind ||
            data.origin !== product.origin || data.order !== "C" ||
            (product.shape && JSON.stringify(data.shape) !== JSON.stringify(product.shape)) ||
            !Array.isArray(data.shape) || !data.shape.length ||
            data.shape.some(n => !Number.isSafeInteger(n) || n <= 0) ||
            !Array.isArray(data.values) ||
            data.values.length !== data.shape.reduce((a, b) => a * b, 1) ||
            data.values.some(v => v !== null && !Number.isFinite(v)))
        return false;
    const axis = (values, size, limit) => Array.isArray(values) &&
        values.length === size &&
        values.every(v => Number.isFinite(v) && Math.abs(v) <= limit);
    if (data.type === "regular_grid") {
        return product.kind === "field" && data.shape.length === 2 &&
            axis(data.longitude, data.shape[1], 180) &&
            axis(data.latitude, data.shape[0], 90) &&
            [data.longitude, data.latitude].every(a =>
                a.every((v, i) => !i || v > a[i - 1]));
    }
    return axis(data.longitude, data.values.length, 180) &&
        axis(data.latitude, data.values.length, 90) &&
        (data.type === "field_points" && product.kind === "field" ||
         data.type === "station_points" && product.kind === "observations" &&
         Array.isArray(data.station_codes) &&
         data.station_codes.length === data.values.length);
}

function makeSpatialCanvas(data, scale, opacity) {
    const CanvasLayer = L.Layer.extend({
        onAdd(target) {
            this.target = target;
            this.canvas = L.DomUtil.create("canvas", "spatial-canvas",
                target.getPane("spatial"));
            this.canvas.style.opacity = opacity;
            this.redraw = this.redraw.bind(this);
            this.hide = () => { this.canvas.style.visibility = "hidden"; };
            target.on("moveend zoomend resize", this.redraw);
            target.on("zoomstart", this.hide);
            this.redraw();
        },
        onRemove(target) {
            target.off("moveend zoomend resize", this.redraw);
            target.off("zoomstart", this.hide);
            this.canvas.remove();
        },
        redraw() {
            const target = this.target;
            const size = target.getSize();
            const ratio = Math.min(window.devicePixelRatio || 1, 2);
            const canvas = this.canvas;
            canvas.width = Math.max(1, Math.round(size.x * ratio));
            canvas.height = Math.max(1, Math.round(size.y * ratio));
            canvas.style.width = size.x + "px";
            canvas.style.height = size.y + "px";
            L.DomUtil.setPosition(canvas, target.containerPointToLayerPoint([0, 0]));
            const ctx = canvas.getContext("2d");
            ctx.scale(ratio, ratio);
            const project = (lon, lat) => target.latLngToContainerPoint([
                Math.max(-85.05112878, Math.min(85.05112878, lat)), lon]);
            const xe = data.type === "regular_grid" && spatialAxisEdges(data.longitude);
            const ye = data.type === "regular_grid" && spatialAxisEdges(data.latitude);
            if (xe && ye) {
                const xs = xe.map(lon => project(lon, 0).x);
                const ys = ye.map(lat => project(0, lat).y);
                for (let y = 0; y < data.latitude.length; y++) {
                    if (ys[y] < 0 || ys[y + 1] > size.y) continue;
                    for (let x = 0; x < data.longitude.length; x++) {
                        if (xs[x + 1] < 0 || xs[x] > size.x) continue;
                        const color = scale.color(data.values[y * data.longitude.length + x]);
                        if (!color) continue;
                        ctx.fillStyle = color;
                        const left = Math.round(xs[x]), right = Math.round(xs[x + 1]);
                        const top = Math.round(ys[y + 1]), bottom = Math.round(ys[y]);
                        ctx.fillRect(left, top, Math.max(1, right - left),
                            Math.max(1, bottom - top));
                    }
                }
            } else {
                for (let i = 0; i < data.values.length; i++) {
                    const color = scale.color(data.values[i]);
                    if (!color) continue;
                    const regular = data.type === "regular_grid";
                    const nx = data.longitude.length;
                    const p = project(data.longitude[regular ? i % nx : i],
                        data.latitude[regular ? Math.floor(i / nx) : i]);
                    if (p.x < -6 || p.x > size.x + 6 ||
                            p.y < -6 || p.y > size.y + 6) continue;
                    ctx.fillStyle = color;
                    ctx.beginPath();
                    if (data.type === "station_points") {
                        ctx.moveTo(p.x, p.y - 6);
                        ctx.lineTo(p.x - 5, p.y + 4);
                        ctx.lineTo(p.x + 5, p.y + 4);
                        ctx.closePath();
                        ctx.fill();
                        ctx.strokeStyle = "#263d53";
                        ctx.stroke();
                    } else {
                        ctx.arc(p.x, p.y, 3, 0, 2 * Math.PI);
                        ctx.fill();
                    }
                }
            }
            canvas.style.visibility = "";
        }
    });
    return new CanvasLayer();
}

function removeSpatialOverlay() {
    if (SpatialState.layer && map) map.removeLayer(SpatialState.layer);
    if (SpatialState.source && map) map.removeLayer(SpatialState.source);
    SpatialState.layer = null;
    SpatialState.source = null;
    const legend = spatialElement("spatial-legend");
    if (legend) legend.replaceChildren();
}

function spatialNote(message) {
    const note = spatialElement("map-spatial-note");
    if (note) note.textContent = message;
}

function spatialSelection() {
    const product = SpatialState.products.find(p =>
        p.id === spatialElement("map-spatial-product")?.value);
    return {product, imt: spatialElement("map-spatial-imt")?.value,
        quantity: spatialElement("map-spatial-quantity")?.value};
}

function syncSpatialSelectors() {
    const selector = spatialElement("map-spatial-product");
    if (!selector) return;
    spatialOptions(selector, SpatialState.products.map(p => [p.id,
        p.id + " · " + p.origin + (p.kind === "observations" ? " stations" : " field")]),
        selector.value);
    const {product} = spatialSelection();
    const imt = spatialElement("map-spatial-imt");
    spatialOptions(imt, Object.entries(product?.imts || {}).map(([key, info]) =>
        [key, key + " · " + info.unit]), imt.value);
    const quantity = spatialElement("map-spatial-quantity");
    spatialOptions(quantity, (product?.imts?.[imt.value]?.quantities || [])
        .map(q => [q, {median: "Median", sigma_ln: "Total sigma ln(IM)",
            tau_ln: "Between-event tau ln(IM)", phi_ln: "Within-event phi ln(IM)",
            values: "Observed values"}[q] || q]), quantity.value);
    for (const id of ["map-spatial-enabled", "map-spatial-product",
        "map-spatial-imt", "map-spatial-quantity", "map-spatial-scale",
        "map-spatial-opacity", "map-spatial-min", "map-spatial-max",
        "map-spatial-fit", "map-spatial-source"]) {
        spatialElement(id).disabled = !product;
    }
    const link = spatialElement("map-spatial-download");
    link.hidden = !product;
    if (product) link.href = spatialUrl(SpatialState.jobId, product.id) + "/download";
    else link.removeAttribute("href");
    if (!product) spatialElement("map-spatial-enabled").checked = false;
}

function clearSpatialProducts() {
    ++SpatialState.request;
    ++SpatialState.catalogRequest;
    SpatialState.jobId = null;
    SpatialState.products = [];
    SpatialState.data = null;
    removeSpatialOverlay();
    const enabled = spatialElement("map-spatial-enabled");
    if (enabled) enabled.checked = false;
    syncSpatialSelectors();
    for (const id of ["map-spatial-min", "map-spatial-max"]) {
        const input = spatialElement(id);
        if (input) input.value = "";
    }
    spatialNote("No archived spatial products.");
}

function spatialUrl(jobId, productId = null) {
    return API_BASE + "/runs/" + encodeURIComponent(jobId) + "/ground_motion" +
        (productId === null ? "" : "/" + encodeURIComponent(productId));
}

async function loadSpatialCatalog(jobId, generation, {preserve = false} = {}) {
    const request = ++SpatialState.catalogRequest;
    try {
        const catalog = await requestJson(spatialUrl(jobId), {cache: "no-store"});
        if (request !== SpatialState.catalogRequest ||
                !selectionIsCurrent(jobId, generation)) return false;
        if (!Array.isArray(catalog?.products))
            throw new Error("Invalid spatial catalog.");
        const same = SpatialState.jobId === jobId &&
            JSON.stringify(SpatialState.products) === JSON.stringify(catalog.products);
        SpatialState.jobId = jobId;
        if (same) return true;
        SpatialState.products = catalog.products;
        syncSpatialSelectors();
        spatialNote(catalog.products.length
            ? "Select a product and enable the overlay."
            : "No archived spatial products.");
        await loadSpatialSelection();
        return true;
    } catch (error) {
        if (request !== SpatialState.catalogRequest ||
                !selectionIsCurrent(jobId, generation)) return false;
        if (!preserve) clearSpatialProducts();
        spatialNote("Spatial catalog unavailable: " + error.message);
        return false;
    }
}

async function loadSpatialSelection() {
    const request = ++SpatialState.request;
    removeSpatialOverlay();
    SpatialState.data = null;
    const {product, imt, quantity} = spatialSelection();
    if (!product || !spatialElement("map-spatial-enabled").checked) return;
    const jobId = SpatialState.jobId;
    spatialNote("Loading spatial product...");
    try {
        const query = new URLSearchParams({imt, quantity});
        const data = await requestJson(spatialUrl(jobId, product.id) +
            "/data?" + query, {cache: "no-store"});
        if (request !== SpatialState.request || SpatialState.jobId !== jobId) return;
        if (!validSpatialData(data, product, imt, quantity))
            throw new Error("Invalid spatial data.");
        SpatialState.data = data;
        renderSpatialOverlay();
    } catch (error) {
        if (request === SpatialState.request && SpatialState.jobId === jobId)
            spatialNote("Spatial product unavailable: " + error.message);
    }
}

function renderSpatialOverlay() {
    removeSpatialOverlay();
    const data = SpatialState.data;
    if (!map || !data || !spatialElement("map-spatial-enabled").checked) return;
    try {
        const scale = spatialScale(data.values,
            spatialElement("map-spatial-scale").value,
            spatialElement("map-spatial-min").value,
            spatialElement("map-spatial-max").value);
        SpatialState.layer = makeSpatialCanvas(data, scale,
            Number(spatialElement("map-spatial-opacity").value)).addTo(map);
        if (spatialElement("map-spatial-source").checked &&
                Array.isArray(data.rupture_vertices) &&
                data.rupture_vertices.length === 4) {
            const points = data.rupture_vertices.map(p => [p[1],
                unwrapLongitude(p[0], data.rupture_vertices[0][0])]);
            const style = {pane: "source", color: "#b45309", weight: 3,
                dashArray: "5 4", fill: false};
            SpatialState.source = L.layerGroup([
                L.polygon(points, style)
                    .bindTooltip("Selected field rupture projection"),
                L.polyline(points.slice(0, 2), {...style, dashArray: null})
                    .bindTooltip("Selected field upper rupture edge")
            ]).addTo(map);
        }
        const legend = spatialElement("spatial-legend");
        const heading = document.createElement("div");
        heading.className = "legend-heading";
        heading.textContent = data.id + " · " + data.imt + " · " +
            data.quantity + " [" + data.unit + "]";
        legend.appendChild(heading);
        if (scale.count) {
            const strip = document.createElement("div");
            strip.className = "spatial-color-strip";
            for (const color of SPATIAL_COLORS) {
                const swatch = document.createElement("span");
                swatch.style.backgroundColor = color;
                strip.appendChild(swatch);
            }
            legend.appendChild(strip);
            const range = document.createElement("div");
            range.textContent = scale.min.toPrecision(4) + " – " +
                scale.max.toPrecision(4) + " (" + scale.mode + ")";
            legend.appendChild(range);
        }
        spatialNote(scale.count + " / " + data.values.length +
            " displayed; " + data.uncertainty_kind +
            ". Missing and nonpositive log values hidden. No interpolation.");
    } catch (error) {
        removeSpatialOverlay();
        spatialNote(error.message);
    }
}

function fitSpatialProduct() {
    const data = SpatialState.data;
    if (!map || !data) return;
    let west = Infinity, east = -Infinity, south = Infinity, north = -Infinity;
    for (const lon of data.longitude) { west = Math.min(west, lon); east = Math.max(east, lon); }
    for (const lat of data.latitude) { south = Math.min(south, lat); north = Math.max(north, lat); }
    if (Number.isFinite(west) && Number.isFinite(south))
        map.fitBounds([[south, west], [north, east]], {maxZoom: 12, padding: [20, 20]});
}

function bindSpatialControls() {
    spatialElement("scenario-spatial-add")?.addEventListener("click", addSpatialProduct);
    for (const id of ["map-spatial-product", "map-spatial-imt", "map-spatial-quantity"]) {
        spatialElement(id)?.addEventListener("change", () => {
            syncSpatialSelectors();
            spatialElement("map-spatial-min").value = "";
            spatialElement("map-spatial-max").value = "";
            loadSpatialSelection();
        });
    }
    spatialElement("map-spatial-enabled")?.addEventListener("change", loadSpatialSelection);
    for (const id of ["map-spatial-scale", "map-spatial-min", "map-spatial-max",
        "map-spatial-source"]) {
        spatialElement(id)?.addEventListener("change", renderSpatialOverlay);
    }
    spatialElement("map-spatial-opacity")?.addEventListener("input", event => {
        if (SpatialState.layer?.canvas)
            SpatialState.layer.canvas.style.opacity = event.target.value;
    });
    spatialElement("map-spatial-fit")?.addEventListener("click", fitSpatialProduct);
    syncSpatialSelectors();
}
