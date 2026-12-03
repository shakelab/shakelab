"use strict";

/**
 * Render the archive table.
 */
const ArchiveSortState = {
    key: "origin_time",
    direction: "desc"
};

const ArchivePageState = { page: 0, size: 20 };
let lastArchiveMarkup = null;

function archivePage(runs, revealJobId = null) {
    const sorted = sortRuns(runs);
    const pages = Math.max(1, Math.ceil(sorted.length / ArchivePageState.size));
    if (revealJobId) {
        const index = sorted.findIndex(run => run.job_id === revealJobId);
        if (index >= 0) ArchivePageState.page =
            Math.floor(index / ArchivePageState.size);
    }
    ArchivePageState.page = Math.max(0,
        Math.min(pages - 1, ArchivePageState.page));
    const start = ArchivePageState.page * ArchivePageState.size;
    return {
        items: sorted.slice(start, start + ArchivePageState.size),
        start, pages, total: sorted.length
    };
}

function resetArchivePage() {
    ArchivePageState.page = 0;
}

function updateArchivePagination(page) {
    const prev = document.getElementById("archive-prev");
    const next = document.getElementById("archive-next");
    const label = document.getElementById("archive-page");
    if (prev) prev.disabled = ArchivePageState.page === 0;
    if (next) next.disabled = ArchivePageState.page >= page.pages - 1;
    if (label) label.textContent =
        `Page ${ArchivePageState.page + 1} of ${page.pages}`;
}

function bindArchivePagination(callback) {
    const prev = document.getElementById("archive-prev");
    const next = document.getElementById("archive-next");
    const size = document.getElementById("archive-page-size");
    if (prev) prev.addEventListener("click", () => {
        ArchivePageState.page--;
        callback();
    });
    if (next) next.addEventListener("click", () => {
        ArchivePageState.page++;
        callback();
    });
    if (size) size.addEventListener("change", () => {
        const value = Number(size.value);
        if (![10, 20, 50].includes(value)) return;
        ArchivePageState.size = value;
        resetArchivePage();
        callback();
    });
}

function getRunSortValue(run, key) {
    const event = run.event || {};

    if (key === "origin_time") {
        const time = originTimestamp(event.origin_time);
        return Number.isFinite(time) ? time : null;
    }

    if (key === "magnitude") {
        return event.magnitude === null || event.magnitude === undefined ||
            event.magnitude === "" ? null : Number(event.magnitude);
    }

    if (key === "longitude") {
        return event.longitude === null || event.longitude === undefined ||
            event.longitude === "" ? null : Number(event.longitude);
    }

    if (key === "latitude") {
        return event.latitude === null || event.latitude === undefined ||
            event.latitude === "" ? null : Number(event.latitude);
    }

    if (key === "depth_km") {
        return event.depth_km === null || event.depth_km === undefined ||
            event.depth_km === "" ? null : Number(event.depth_km);
    }

    if (key === "model_id") {
        return run.model_id || "";
    }

    if (key === "status") {
        return run.status || "";
    }

    return run.job_id || "";
}

function compareRuns(a, b, key) {
    const valueA = getRunSortValue(a, key);
    const valueB = getRunSortValue(b, key);

    const numA = Number(valueA);
    const numB = Number(valueB);

    if (!Number.isNaN(numA) && !Number.isNaN(numB)) {
        return numA - numB;
    }

    return String(valueA).localeCompare(String(valueB));
}

function sortRuns(runs) {
    const sorted = [...runs];

    sorted.sort((a, b) => {
        const aValue = getRunSortValue(a, ArchiveSortState.key);
        const bValue = getRunSortValue(b, ArchiveSortState.key);
        const missing = value => value === null ||
            (typeof value === "number" && !Number.isFinite(value));
        if (missing(aValue) !== missing(bValue)) return missing(aValue) ? 1 : -1;
        const result = compareRuns(a, b, ArchiveSortState.key);
        if (!result) return String(b.job_id).localeCompare(String(a.job_id));

        if (ArchiveSortState.direction === "desc") {
            return -result;
        }

        return result;
    });

    return sorted;
}

function formatTableNumber(value, decimals = 3) {
    if (value === null || value === undefined || value === "") return "-";
    const number = Number(value);

    if (!Number.isFinite(number)) {
        return "-";
    }

    return number.toFixed(decimals);
}

function renderArchive(runs, revealJobId = null) {
    const body = document.getElementById("scenario-table-body");
    const counter = document.getElementById("archive-count");

    if (!body) {
        return;
    }

    const page = archivePage(Array.isArray(runs) ? runs : [], revealJobId);
    updateArchivePagination(page);
    if (!page.total) {
        const empty = '<tr><td colspan="9" class="empty-state">' +
            'No scenarios found.</td></tr>';
        if (lastArchiveMarkup !== empty) {
            body.innerHTML = empty;
            lastArchiveMarkup = empty;
        }

        if (counter) {
            counter.textContent = "0 scenarios";
        }

        return;
    }

    if (counter) {
        counter.textContent = `${page.start + 1}–${page.start + page.items.length}` +
            ` of ${page.total} matching scenario(s)`;
    }

    const rows = page.items.map((run) => {
        const event = run.event || {};
        const canDelete = AppState.archiveStatus === "registry" &&
            run.registered === true &&
            ["completed", "failed", "canceled"].includes(run.status);
        const deleteTitle = canDelete
            ? "Delete scenario"
            : "Only registered terminal jobs can be deleted";

        return `
            <tr tabindex="0" data-job="${safeValue(run.job_id)}">
                <td>${safeValue(run.job_id)}</td>
                <td>${safeValue(event.origin_time)}</td>
                <td>${safeValue(event.magnitude)}</td>
                <td>${formatTableNumber(event.longitude, 4)}</td>
                <td>${formatTableNumber(event.latitude, 4)}</td>
                <td>${formatTableNumber(event.depth_km, 1)}</td>
                <td>${safeValue(run.model_id)}</td>
                <td>${renderStatus(run.status, run.status_source)}</td>
                <td class="scenario-actions">
                    <button
                        type="button"
                        class="delete-run-button"
                        data-delete-job="${safeValue(run.job_id)}"
                        title="${deleteTitle}"
                        ${canDelete ? "" : "disabled"}>
                        🗑
                    </button>
                </td>
            </tr>
        `;
    }).join("");

    if (lastArchiveMarkup !== rows) {
        const focused = document.activeElement;
        const job = focused && body.contains(focused)
            ? focused.closest("tr[data-job]")?.dataset.job : null;
        const deletion = focused?.hasAttribute("data-delete-job");
        body.innerHTML = rows;
        lastArchiveMarkup = rows;
        if (job) {
            const row = Array.from(body.querySelectorAll("tr[data-job]"))
                .find(item => item.dataset.job === job);
            const target = deletion
                ? row?.querySelector("[data-delete-job]:not(:disabled)")
                : row;
            (target || row)?.focus({preventScroll: true});
        }
    }
    highlightSelectedRun(AppState.selectedRunId);
    updateArchiveSortHeader();
}

/**
 * Render status pill.
 */
function renderStatus(status, source) {

    const value = (status || "").toLowerCase();

    let css = ["queued", "running"].includes(value)
        ? "status-running" : "status-neutral";

    if (value === "completed") {
        css = "status-completed";
    }

    if (value === "failed") {
        css = "status-failed";
    }

    const label = ["queued", "running", "completed", "failed", "canceled"]
        .includes(value) ? value : "unknown";
    const suffix = source === "server" ? "" :
        (source === "manifest" || source === "error_log" ? " (archive)" : "");
    const stale = AppState.archiveStatus === "unavailable" ? " (last known)" : "";
    return `
        <span class="status-pill ${css}">
            ${label}${suffix}${stale}
        </span>
    `;
}

/**
 * Highlight selected row.
 */
function highlightSelectedRun(jobId) {

    document
        .querySelectorAll("#scenario-table-body tr")
        .forEach((row) => {

            row.classList.remove("selected");

            if (
                row.dataset.job === jobId
            ) {
                row.classList.add("selected");
            }

        });
}

/**
 * Install click callback.
 */
function bindRunSelection(callback) {

    const body = document.getElementById(
        "scenario-table-body"
    );

    if (!body) {
        return;
    }

    const select = (event) => {

        if (event.target.closest("[data-delete-job]")) {
            return;
        }

        const row = event.target.closest(
            "tr[data-job]"
        );

        if (!row) {
            return;
        }

        const jobId = row.dataset.job;

        if (callback) {
            callback(jobId);
        }

    };
    body.addEventListener("click", select);
    body.addEventListener("keydown", event => {
        if (event.target.closest("[data-delete-job]")) return;
        if (event.key !== "Enter" && event.key !== " ") return;
        if (!event.target.closest("tr[data-job]")) return;
        event.preventDefault();
        select(event);
    });

}

function updateArchiveSortHeader() {
    document
        .querySelectorAll("#scenario-table th[data-sort-key]")
        .forEach((header) => {
            const key = header.dataset.sortKey;
            const baseLabel = header.textContent
                .replace(" ▲", "")
                .replace(" ▼", "");

            if (key === ArchiveSortState.key) {
                const arrow = ArchiveSortState.direction === "asc"
                    ? " ▲"
                    : " ▼";

                header.textContent = baseLabel + arrow;
            } else {
                header.textContent = baseLabel;
            }
        });
}

function bindArchiveSorting(callback) {
    document
        .querySelectorAll("#scenario-table th[data-sort-key]")
        .forEach((header) => {
            header.tabIndex = 0;
            header.addEventListener("keydown", event => {
                if (event.key !== "Enter" && event.key !== " ") return;
                event.preventDefault();
                header.click();
            });
            header.addEventListener("click", () => {
                const key = header.dataset.sortKey;

                if (ArchiveSortState.key === key) {
                    ArchiveSortState.direction =
                        ArchiveSortState.direction === "asc"
                            ? "desc"
                            : "asc";
                } else {
                    ArchiveSortState.key = key;
                    ArchiveSortState.direction = "asc";
                }

                resetArchivePage();
                if (callback) callback();
            });
        });
}

function bindRunDeletion(callback) {
    const body = document.getElementById("scenario-table-body");

    if (!body) {
        return;
    }

    body.addEventListener("click", async (event) => {
        const button = event.target.closest("[data-delete-job]");

        if (!button) {
            return;
        }

        const jobId = button.dataset.deleteJob;

        if (!jobId) {
            return;
        }

        if (callback) {
            await callback(jobId);
        }
    });
}