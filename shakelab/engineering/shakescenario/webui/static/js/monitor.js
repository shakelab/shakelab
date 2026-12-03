"use strict";

// Browser-session state. Only verified registered jobs advance it.
// Keep seen identities across incomplete snapshots and reconnections.
const MonitorState = {
    initialized: false,
    known: new Map(),
    notices: new Map(),
    pending: null,
    localAccepted: new Set(),
    markupKey: null,
    pointerActive: false
};

const MONITOR_STATUSES = new Set([
    "queued", "running", "completed", "failed", "canceled"
]);

function compareMonitorJobs(a, b) {
    const ta = Date.parse(a.created_at || "");
    const tb = Date.parse(b.created_at || "");
    if (Number.isFinite(ta) && Number.isFinite(tb) && ta !== tb)
        return ta - tb;
    const ida = String(a.job_id).match(/^job_(\d+)$/);
    const idb = String(b.job_id).match(/^job_(\d+)$/);
    if (ida && idb) {
        const x = BigInt(ida[1]), y = BigInt(idb[1]);
        return x < y ? -1 : x > y ? 1 : 0;
    }
    return String(a.job_id).localeCompare(String(b.job_id));
}

function rememberAcceptedJob(jobId) {
    MonitorState.localAccepted.add(jobId);
    const notice = MonitorState.notices.get(jobId);
    if (notice?.kind === "new") MonitorState.notices.delete(jobId);
    if (MonitorState.pending?.job_id === jobId) MonitorState.pending = null;
    renderMonitor();
}

function observeRegisteredJobs(runs, verified) {
    if (!verified) {
        renderMonitor();
        return;
    }
    const baseline = !MonitorState.initialized;
    const current = new Map();
    for (const run of runs) {
        if (run.registered !== true || run.status_source !== "server" ||
                typeof run.job_id !== "string" ||
                !MONITOR_STATUSES.has(run.status)) continue;
        current.set(run.job_id, run);
        const previous = MonitorState.known.get(run.job_id);
        const local = MonitorState.localAccepted.has(run.job_id);
        if (!baseline && !previous && !local) {
            MonitorState.notices.set(run.job_id, {kind: "new", run});
            if (AppState.followLatest && (!MonitorState.pending ||
                    compareMonitorJobs(run, MonitorState.pending) > 0)) {
                MonitorState.pending = run;
            }
        } else if (!baseline && previous && previous.status !== run.status) {
            // One notice per job; a newer state replaces the unread one.
            MonitorState.notices.delete(run.job_id);
            MonitorState.notices.set(run.job_id, {kind: "transition", run});
        }
        MonitorState.known.set(run.job_id, run);
        if (local) MonitorState.localAccepted.delete(run.job_id);
    }
    MonitorState.initialized = true;
    // Do not open jobs no longer in the verified registry.
    if (MonitorState.pending && !current.has(MonitorState.pending.job_id))
        MonitorState.pending = null;
    renderMonitor();
}

function operatorBusy() {
    const scenario = document.getElementById("new-scenario-modal");
    const models = document.getElementById("model-manager");
    const active = document.activeElement;
    return !!(document.hidden || AppState.submittingScenario ||
        MonitorState.pointerActive ||
        (scenario && !scenario.classList.contains("hidden")) ||
        models?.open ||
        (active && active.id !== "follow-latest" &&
            (["INPUT", "SELECT", "TEXTAREA"].includes(active.tagName)
            || active.isContentEditable)));
}

function takeFollowCandidate(runs) {
    if (!AppState.followLatest || operatorBusy() ||
            AppState.archiveStatus !== "registry") return null;
    const pending = MonitorState.pending;
    if (!pending) return null;
    MonitorState.pending = null;
    const run = runs.find(item => item.job_id === pending.job_id &&
        item.registered === true && item.status_source === "server");
    return run || null;
}

function setFollowLatest(enabled) {
    AppState.followLatest = !!enabled;
    // Opt-in follows future arrivals, never silently jumps to an old job.
    MonitorState.pending = null;
    renderMonitor();
}

function acknowledgeJob(jobId) {
    MonitorState.notices.delete(jobId);
    renderMonitor();
}

function renderMonitor() {
    const follow = document.getElementById("follow-latest");
    const state = document.getElementById("monitor-status");
    const count = document.getElementById("monitor-count");
    const list = document.getElementById("monitor-notices");
    const clear = document.getElementById("monitor-clear");
    if (follow) follow.checked = AppState.followLatest;
    const available = AppState.archiveStatus === "registry";
    if (state) {
        const label = !available ? "Monitoring unverified" :
            AppState.followLatest ? (operatorBusy() ? "Follow paused" :
                "Following new jobs") : "Manual selection";
        if (state.textContent !== label) state.textContent = label;
    }
    const n = MonitorState.notices.size;
    const label = n ? n + " job update" + (n === 1 ? "" : "s") : "Job updates";
    if (count && count.textContent !== label) count.textContent = label;
    if (clear) clear.disabled = !n;
    if (!list) return;
    const notices = Array.from(MonitorState.notices.values()).reverse();
    const availableIds = new Set(AppState.runs.filter(run =>
        run.registered === true && run.status_source === "server")
        .map(run => run.job_id));
    const key = JSON.stringify([available, notices.map(({kind, run}) =>
        [kind, run.job_id, run.status, run.event?.event_id,
            run.model_id, availableIds.has(run.job_id)])]);
    if (key === MonitorState.markupKey) return;
    MonitorState.markupKey = key;
    const focusedJob = document.activeElement?.dataset?.monitorJob;
    list.replaceChildren();
    if (!notices.length) {
        list.textContent = "No unread job updates.";
        return;
    }
    for (const {kind, run} of notices) {
        const row = document.createElement("div");
        row.className = "monitor-notice";
        const text = document.createElement("span");
        const eventId = run.event?.event_id;
        text.textContent = [
            run.job_id, kind === "new" ? "New job" : "Status changed",
            run.status, eventId ? "Event " + eventId : "",
            run.model_id || ""
        ].filter(Boolean).join(" · ");
        const open = document.createElement("button");
        open.type = "button";
        open.textContent = "Open";
        open.dataset.monitorJob = run.job_id;
        open.disabled = !available || !availableIds.has(run.job_id);
        open.addEventListener("click", async () => {
            if (operatorBusy()) return;
            setFollowLatest(false);
            acknowledgeJob(run.job_id);
            document.getElementById("monitor-count")?.focus();
            await selectRun(run.job_id);
        });
        row.append(text, open);
        list.appendChild(row);
        if (focusedJob === run.job_id && !open.disabled)
            open.focus({preventScroll: true});
    }
}

function bindMonitorControls() {
    document.addEventListener("pointerdown", () => {
        MonitorState.pointerActive = true;
    }, true);
    for (const event of ["pointerup", "pointercancel"]) {
        document.addEventListener(event, () => {
            MonitorState.pointerActive = false;
        }, true);
    }
    window.addEventListener("blur", () => {
        MonitorState.pointerActive = false;
    });
    const follow = document.getElementById("follow-latest");
    follow?.addEventListener("change", () => setFollowLatest(follow.checked));
    document.getElementById("monitor-clear")?.addEventListener("click", () => {
        MonitorState.notices.clear();
        renderMonitor();
    });
}
