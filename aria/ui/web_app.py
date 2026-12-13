"""Self-contained zero-dependency HTML/CSS/JS frontend for ``aria web``.

Designed for wet-lab biologists and researchers with zero bioinformatics or
command-line experience: drag-and-drop uploads, interactive sample-group
assignment table, plain-language checkpoint guides (CP 1-5), one-click built-in
demos, and an in-browser AI provider configurator (Claude, OpenAI, Gemini,
local Ollama, or Offline Deterministic Mode).

Note: This interactive control-plane page is served exclusively by
``aria.web_server`` over localhost and is completely separate from ARIA's
static, script-free ``report.html`` artifacts.
"""

from __future__ import annotations

import html

_CSS = """
:root {
  --bg: #f6f8fa;
  --card: #ffffff;
  --ink: #142131;
  --muted: #526275;
  --line: #d9e2ec;
  --accent: #0f6e78;
  --accent-dark: #0a5159;
  --accent-soft: #e6f4f5;
  --ok: #1b7f4b;
  --ok-soft: #e8f6ee;
  --warn: #a15c07;
  --warn-soft: #fef5e7;
  --danger: #b42318;
  --danger-soft: #fdeceb;
  --radius: 12px;
  --shadow: 0 2px 10px rgba(20, 33, 49, 0.06);
}
* { box-sizing: border-box; }
body {
  margin: 0;
  font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, "Helvetica Neue", Arial, sans-serif;
  background: var(--bg);
  color: var(--ink);
  line-height: 1.5;
}
header {
  background: #0f2537;
  color: #fff;
  padding: 16px 24px;
  display: flex;
  flex-wrap: wrap;
  align-items: center;
  justify-content: space-between;
  gap: 12px;
}
.brand { display: flex; align-items: center; gap: 12px; }
.brand h1 { margin: 0; font-size: 1.25rem; letter-spacing: 0.02em; }
.badge {
  display: inline-flex; align-items: center; gap: 6px;
  padding: 4px 10px; border-radius: 999px; font-size: 0.78rem; font-weight: 600;
  background: rgba(255,255,255,0.14); color: #e6f4f5;
}
.badge.ok { background: #165e3a; color: #dcfce7; }
.badge.warn { background: #78450a; color: #fef3c7; }
.header-actions { display: flex; align-items: center; gap: 10px; flex-wrap: wrap; }
main { max-width: 1060px; margin: 22px auto 60px; padding: 0 18px; }
.tabs { display: flex; gap: 8px; margin-bottom: 18px; border-bottom: 1px solid var(--line); padding-bottom: 10px; flex-wrap: wrap; }
.tab-btn {
  border: 1px solid var(--line); background: var(--card); color: var(--muted);
  padding: 8px 16px; border-radius: 8px; cursor: pointer; font-weight: 600; font-size: 0.92rem;
}
.tab-btn.active { background: var(--accent); color: #fff; border-color: var(--accent); }
.panel { display: none; }
.panel.active { display: block; }
.card {
  background: var(--card); border: 1px solid var(--line); border-radius: var(--radius);
  padding: 20px 22px; margin-bottom: 18px; box-shadow: var(--shadow);
}
.card h2 { margin: 0 0 6px; font-size: 1.12rem; }
.sub { margin: 0 0 14px; color: var(--muted); font-size: 0.92rem; }
.grid-2 { display: grid; grid-template-columns: repeat(auto-fit, minmax(260px, 1fr)); gap: 14px; }
.mode-pills { display: flex; gap: 8px; flex-wrap: wrap; margin-bottom: 14px; }
.pill {
  border: 1px solid var(--line); background: #f9fbfc; color: var(--ink);
  padding: 7px 14px; border-radius: 999px; cursor: pointer; font-size: 0.88rem; font-weight: 600;
}
.pill.active { background: var(--accent-soft); border-color: var(--accent); color: var(--accent-dark); }
.dropzone {
  border: 2px dashed #9fb3c8; border-radius: 12px; padding: 28px 18px; text-align: center;
  background: #fbfdff; cursor: pointer; transition: border-color 0.15s, background 0.15s;
}
.dropzone.dragover { border-color: var(--accent); background: var(--accent-soft); }
.dropzone strong { display: block; font-size: 1rem; margin-bottom: 4px; }
.dropzone span { color: var(--muted); font-size: 0.88rem; }
input[type="text"], input[type="password"], select, textarea {
  width: 100%; padding: 9px 12px; border: 1px solid #cbd5e1; border-radius: 8px;
  font-size: 0.94rem; font-family: inherit; color: var(--ink); background: #fff;
}
textarea { min-height: 76px; resize: vertical; }
label.field-label { display: block; font-weight: 600; font-size: 0.88rem; margin: 10px 0 4px; }
.btn {
  display: inline-flex; align-items: center; justify-content: center; gap: 6px;
  border: 1px solid var(--line); background: #fff; color: var(--ink);
  padding: 9px 16px; border-radius: 8px; font-weight: 600; font-size: 0.92rem;
  cursor: pointer; text-decoration: none;
}
.btn:hover { background: #f1f5f9; }
.btn.primary { background: var(--accent); border-color: var(--accent); color: #fff; }
.btn.primary:hover { background: var(--accent-dark); }
.btn.ok { background: var(--ok); border-color: var(--ok); color: #fff; }
.btn.danger { background: var(--danger); border-color: var(--danger); color: #fff; }
.btn.small { padding: 6px 11px; font-size: 0.84rem; }
.btn:disabled { opacity: 0.55; cursor: not-allowed; }
.chips { display: flex; gap: 8px; flex-wrap: wrap; margin: 8px 0 12px; }
.chip {
  background: #eef2f6; border: 1px solid #d5e0ea; color: var(--ink);
  border-radius: 999px; padding: 5px 11px; font-size: 0.82rem; cursor: pointer;
}
.chip:hover { background: var(--accent-soft); border-color: var(--accent); }
.callout {
  padding: 12px 14px; border-radius: 9px; font-size: 0.9rem; margin: 10px 0;
  border-left: 4px solid var(--accent); background: var(--accent-soft);
}
.callout.warn { border-left-color: var(--warn); background: var(--warn-soft); color: #5c3404; }
.callout.ok { border-left-color: var(--ok); background: var(--ok-soft); color: #124b2d; }
.callout.danger { border-left-color: var(--danger); background: var(--danger-soft); color: #7a1811; }
table { width: 100%; border-collapse: collapse; font-size: 0.88rem; margin-top: 8px; }
th, td { border-bottom: 1px solid var(--line); padding: 7px 8px; text-align: left; }
th { background: #f8fafc; font-weight: 600; color: var(--muted); }
.table-wrap { overflow-x: auto; max-height: 280px; border: 1px solid var(--line); border-radius: 8px; }
.progress-bar { width: 100%; height: 12px; background: #e2e8f0; border-radius: 999px; overflow: hidden; margin: 10px 0; }
.progress-fill { height: 100%; background: var(--accent); width: 0%; transition: width 0.3s; }
pre.cp-text {
  background: #f8fafc; border: 1px solid var(--line); border-radius: 8px;
  padding: 12px; white-space: pre-wrap; font-size: 0.88rem; max-height: 260px; overflow-y: auto;
}
.cp-options { display: flex; flex-direction: column; gap: 8px; margin-top: 12px; }
.cp-options .btn { justify-content: flex-start; text-align: left; padding: 11px 14px; }
.log-box {
  background: #0f172a; color: #dbeafe; border-radius: 8px; padding: 12px;
  font-family: ui-monospace, SFMono-Regular, Menlo, monospace; font-size: 0.82rem;
  max-height: 200px; overflow-y: auto;
}
.modal-backdrop {
  display: none; position: fixed; inset: 0; background: rgba(15, 37, 55, 0.55);
  align-items: center; justify-content: center; padding: 18px; z-index: 50;
}
.modal-backdrop.open { display: flex; }
.modal {
  background: #fff; border-radius: 14px; max-width: 560px; width: 100%;
  padding: 22px 24px; box-shadow: 0 20px 50px rgba(0,0,0,0.25); max-height: 90vh; overflow-y: auto;
}
.row { display: flex; gap: 10px; align-items: center; flex-wrap: wrap; }
.muted { color: var(--muted); font-size: 0.86rem; }
.hidden { display: none !important; }
"""

_JS = r"""
const state = {
  uploadSessionId: null,
  uploadedFiles: [],
  sampleRows: [],
  intakeMode: "upload",
  activeRunId: null,
  pollTimer: null,
  status: null,
};

async function api(path, opts = {}) {
  const res = await fetch(path, opts);
  const data = await res.json().catch(() => ({}));
  if (!res.ok) throw new Error(data.error || `HTTP ${res.status}`);
  return data;
}

function el(id) { return document.getElementById(id); }

function switchTab(name) {
  document.querySelectorAll(".tab-btn").forEach(b => b.classList.toggle("active", b.dataset.tab === name));
  document.querySelectorAll(".panel").forEach(p => p.classList.toggle("active", p.id === `tab-${name}`));
  if (name === "reports") loadReports();
}

function setIntakeMode(mode) {
  state.intakeMode = mode;
  document.querySelectorAll(".pill[data-mode]").forEach(b => b.classList.toggle("active", b.dataset.mode === mode));
  ["upload", "geo", "local_path", "demo"].forEach(m => {
    el(`mode-${m}`).classList.toggle("hidden", m !== mode);
  });
  if (mode === "demo") {
    el("chk-offline").checked = true;
    if (!el("question-input").value.trim()) {
      el("question-input").value = "Compare treated versus control samples across independent donors and generate an audited report.";
    }
  }
}

async function refreshStatus() {
  try {
    const st = await api("/api/status");
    state.status = st;
    const p = st.provider || {};
    const aiBadge = el("ai-status-badge");
    if (p.ready) {
      aiBadge.className = "badge ok";
      aiBadge.textContent = `AI Ready: ${p.configured_provider || "key detected"}`;
    } else if (p.ollama && p.ollama.reachable) {
      aiBadge.className = "badge ok";
      aiBadge.textContent = `Local Ollama Detected (${p.ollama.models.length} models)`;
    } else {
      aiBadge.className = "badge warn";
      aiBadge.textContent = "Offline / No AI Key (Demo & Deterministic Ready)";
      el("chk-offline").checked = true;
    }
    const rnaReady = st.environments && st.environments.rna;
    const envBadge = el("env-status-badge");
    envBadge.className = rnaReady ? "badge ok" : "badge warn";
    envBadge.textContent = rnaReady ? "RNA Science Stack: Ready" : "RNA Stack Missing (run: aria setup rna)";
  } catch (err) {
    console.error(err);
  }
}

function renderUploadedFiles() {
  const box = el("uploaded-list");
  if (!state.uploadedFiles.length) {
    box.innerHTML = "";
    el("sample-sheet-card").classList.add("hidden");
    return;
  }
  box.innerHTML = state.uploadedFiles.map(f =>
    `<span class="chip">${f.filename} (${(f.size_bytes / 1024).toFixed(1)} KB)</span>`
  ).join("");
  if (state.sampleRows.length) {
    el("sample-sheet-card").classList.remove("hidden");
    renderSampleTable();
  }
}

function renderSampleTable() {
  const tbody = el("sample-tbody");
  tbody.innerHTML = state.sampleRows.map((r, i) => `
    <tr>
      <td><code>${r.sample_id}</code></td>
      <td><input type="text" value="${r.condition}" onchange="updateSampleRow(${i}, 'condition', this.value)" placeholder="e.g. control or treated"></td>
      <td><input type="text" value="${r.donor_id}" onchange="updateSampleRow(${i}, 'donor_id', this.value)" placeholder="Unique donor/subject ID"></td>
      <td><input type="text" value="${r.batch || ''}" onchange="updateSampleRow(${i}, 'batch', this.value)" placeholder="Optional"></td>
    </tr>
  `).join("");
  refreshContrastPickers();
}

function updateSampleRow(idx, key, val) {
  state.sampleRows[idx][key] = val.trim();
  refreshContrastPickers();
}

function refreshContrastPickers() {
  const conds = [...new Set(state.sampleRows.map(r => r.condition).filter(Boolean))];
  const testSel = el("contrast-test");
  const refSel = el("contrast-ref");
  const prevT = testSel.value, prevR = refSel.value;
  testSel.innerHTML = conds.map(c => `<option value="${c}">${c}</option>`).join("");
  refSel.innerHTML = conds.map(c => `<option value="${c}">${c}</option>`).join("");
  if (conds.includes(prevT)) testSel.value = prevT;
  else if (conds.length >= 2) testSel.value = conds[1];
  if (conds.includes(prevR)) refSel.value = prevR;
  else if (conds.length >= 1) refSel.value = conds[0];
}

async function uploadFiles(fileList) {
  el("upload-msg").textContent = "Uploading...";
  for (const file of fileList) {
    const b64 = await new Promise((resolve, reject) => {
      const reader = new FileReader();
      reader.onload = () => {
        const res = String(reader.result || "");
        const idx = res.indexOf(",");
        resolve(idx >= 0 ? res.slice(idx + 1) : res);
      };
      reader.onerror = reject;
      reader.readAsDataURL(file);
    });
    const resp = await api("/api/uploads", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({
        session_id: state.uploadSessionId,
        filename: file.name,
        content_base64: b64,
      }),
    });
    state.uploadSessionId = resp.session_id;
    state.uploadedFiles.push({ filename: resp.filename, size_bytes: resp.size_bytes });
    if (resp.detected_samples && resp.detected_samples.length && !state.sampleRows.length) {
      state.sampleRows = resp.detected_samples.map(s => ({
        sample_id: s,
        condition: guessCondition(s),
        donor_id: s,
        batch: "",
      }));
    }
  }
  el("upload-msg").textContent = `${state.uploadedFiles.length} file(s) staged safely on your computer.`;
  renderUploadedFiles();
}

function guessCondition(name) {
  const low = name.toLowerCase();
  if (low.includes("ctrl") || low.includes("control") || low.includes("healthy") || low.includes("untreat") || low.includes("wt")) return "control";
  if (low.includes("treat") || low.includes("stim") || low.includes("case") || low.includes("disease") || low.includes("ko")) return "treated";
  return "";
}

async function startRun(overrideMode = null, overrideDemoScenario = null) {
  const mode = overrideMode || state.intakeMode;
  const payload = {
    mode,
    question: el("question-input").value.trim() || "Compare experimental groups and report quality-controlled differential expression and pathways.",
    organism: el("organism-select").value,
    reproducible_mode: el("chk-repro").checked,
    offline_no_llm: el("chk-offline").checked || mode === "demo",
  };
  if (mode === "upload") {
    if (!state.uploadSessionId) {
      alert("Please drop or select at least one data file first (or try the Built-in Demo!).");
      return;
    }
    payload.session_id = state.uploadSessionId;
    if (state.sampleRows.length) {
      payload.sample_rows = state.sampleRows;
      const t = el("contrast-test").value, r = el("contrast-ref").value;
      if (t && r && t !== r) payload.comparisons = [[t, r]];
    }
  } else if (mode === "geo") {
    payload.geo_accession = el("geo-input").value.trim();
    if (!payload.geo_accession) { alert("Please enter a GEO accession such as GSE121212."); return; }
  } else if (mode === "local_path") {
    payload.local_path = el("local-path-input").value.trim();
    if (!payload.local_path) { alert("Please enter a local folder path."); return; }
  } else if (mode === "demo") {
    payload.demo_scenario = overrideDemoScenario || el("demo-scenario-select").value;
  }

  try {
    el("start-btn").disabled = true;
    const res = await api("/api/runs/start", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(payload),
    });
    state.activeRunId = res.run_id;
    switchTab("run");
    startPolling();
  } catch (err) {
    alert("Could not start analysis: " + err.message);
  } finally {
    el("start-btn").disabled = false;
  }
}

function startPolling() {
  if (state.pollTimer) clearInterval(state.pollTimer);
  pollRun();
  state.pollTimer = setInterval(pollRun, 1200);
}

async function pollRun() {
  if (!state.activeRunId) return;
  try {
    const run = await api(`/api/runs/${state.activeRunId}`);
    renderRunView(run);
    if (["completed", "cancelled", "blocked", "error"].includes(run.status)) {
      clearInterval(state.pollTimer);
      state.pollTimer = null;
      loadReports();
    }
  } catch (err) {
    console.error(err);
  }
}

function renderRunView(run) {
  el("run-empty").classList.add("hidden");
  el("run-live").classList.remove("hidden");
  el("run-title").textContent = `Run ${run.experiment_id || run.run_id} — ${run.status.toUpperCase()}`;
  const pct = Math.round((run.progress || 0) * 100);
  el("run-progress-fill").style.width = `${Math.max(4, pct)}%`;
  el("run-phase-text").textContent = `Stage: ${run.phase || run.status} (${pct}%)`;

  const cpCard = el("cp-card");
  if (run.pending_checkpoint) {
    const cp = run.pending_checkpoint;
    cpCard.classList.remove("hidden");
    el("cp-title").textContent = `Checkpoint ${cp.number} — ${cp.title}`;
    el("cp-guide").textContent = cp.guide || "ARIA pauses here to confirm your experimental design before running statistical tests.";
    el("cp-question").textContent = cp.question || "";
    const optsBox = el("cp-options");
    optsBox.innerHTML = "";
    (cp.options || []).forEach((opt, i) => {
      const btn = document.createElement("button");
      const isCancel = opt.toLowerCase().includes("cancel");
      btn.className = "btn " + (isCancel ? "danger" : (i === 0 ? "primary" : ""));
      btn.textContent = opt;
      btn.onclick = () => submitCheckpoint(cp.message_id, opt);
      optsBox.appendChild(btn);
    });
  } else {
    cpCard.classList.add("hidden");
  }

  const doneCard = el("run-done-card");
  if (run.status === "completed" && run.report_url) {
    doneCard.classList.remove("hidden");
    doneCard.className = "callout ok";
    doneCard.innerHTML = `
      <strong>Analysis complete!</strong> Your audited HTML report and reproducibility bundle are ready.
      <div class="row" style="margin-top:10px;">
        <a class="btn ok" href="${run.report_url}" target="_blank" rel="noopener">Open Audited Report (report.html)</a>
        ${run.capsule_url ? `<a class="btn" href="${run.capsule_url}">Download Reproducibility Capsule (.zip)</a>` : ""}
      </div>
    `;
  } else if (run.status === "blocked") {
    doneCard.classList.remove("hidden");
    doneCard.className = "callout warn";
    doneCard.innerHTML = `<strong>Stopped safely (fail-closed governance):</strong> ARIA prevented an invalid statistical test (e.g., insufficient independent biological replicates or confounding). Review the checkpoint summary above.`;
  } else if (run.status === "error") {
    doneCard.classList.remove("hidden");
    doneCard.className = "callout danger";
    doneCard.innerHTML = `<strong>Run stopped with an error:</strong> ${run.error || "Unknown error"}`;
  } else {
    doneCard.classList.add("hidden");
  }

  const logs = (run.events || []).map(e => `[${e.sender}] ${e.text}`).join("\n");
  el("run-log").textContent = logs || "Waiting for ARIA orchestrator...";
}

async function submitCheckpoint(messageId, choice) {
  document.querySelectorAll("#cp-options button").forEach(b => b.disabled = true);
  try {
    await api(`/api/runs/${state.activeRunId}/checkpoint`, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ message_id: messageId, decision: choice }),
    });
    pollRun();
  } catch (err) {
    alert("Failed to submit choice: " + err.message);
  }
}

async function loadReports() {
  try {
    const data = await api("/api/reports");
    const box = el("reports-list");
    if (!data.reports || !data.reports.length) {
      box.innerHTML = `<p class="muted">No completed reports found in <code>~/.aria/reports/</code> yet. Run the Built-in Demo to generate your first report!</p>`;
      return;
    }
    box.innerHTML = `<table><thead><tr><th>Report</th><th>Updated</th><th>Provenance</th><th>Open</th></tr></thead><tbody>` +
      data.reports.map(r => `
        <tr>
          <td><strong>${r.dir_name}</strong></td>
          <td class="muted">${r.updated_utc}</td>
          <td>${r.has_rocrate ? "RO-Crate 1.1" : "HTML"}</td>
          <td><a class="btn small primary" href="${r.report_url}" target="_blank" rel="noopener">Open Report</a></td>
        </tr>
      `).join("") + `</tbody></table>`;
  } catch (err) {
    console.error(err);
  }
}

function openSettings() {
  el("settings-modal").classList.add("open");
  onProviderChange();
}
function closeSettings() { el("settings-modal").classList.remove("open"); }

function onProviderChange() {
  const p = el("cfg-provider").value;
  el("cfg-key-group").classList.toggle("hidden", p === "ollama" || p === "offline");
  el("cfg-ollama-group").classList.toggle("hidden", p !== "ollama");
  if (p === "ollama") probeOllama();
}

async function probeOllama() {
  const base = el("cfg-ollama-base").value.trim() || "http://localhost:11434";
  el("cfg-ollama-status").textContent = "Checking Ollama...";
  try {
    const data = await api(`/api/settings/ollama?api_base=${encodeURIComponent(base)}`);
    if (data.reachable && data.models.length) {
      el("cfg-ollama-status").textContent = `Found ${data.models.length} local model(s): ${data.models.slice(0, 6).join(", ")}`;
      if (!el("cfg-model").value.trim()) el("cfg-model").value = data.models[0];
    } else if (data.reachable) {
      el("cfg-ollama-status").textContent = "Ollama is running, but no models are pulled yet (run: ollama pull llama3.1:8b).";
    } else {
      el("cfg-ollama-status").textContent = "Ollama not detected at that URL. Install from ollama.com and start `ollama serve`.";
    }
  } catch (err) {
    el("cfg-ollama-status").textContent = "Could not probe Ollama.";
  }
}

async function saveSettings() {
  const provider = el("cfg-provider").value;
  el("cfg-save-msg").textContent = "Saving...";
  try {
    const res = await api("/api/settings/provider", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({
        provider,
        model: el("cfg-model").value.trim() || null,
        api_key: el("cfg-api-key").value.trim() || null,
        api_base: provider === "ollama" ? (el("cfg-ollama-base").value.trim() || null) : null,
        test_connection: el("cfg-test-conn").checked,
      }),
    });
    el("cfg-api-key").value = "";
    const msg = res.test ? res.test.message : "Configuration saved.";
    el("cfg-save-msg").textContent = (res.test && !res.test.ok ? "[Warning] " : "[OK] ") + msg;
    refreshStatus();
  } catch (err) {
    el("cfg-save-msg").textContent = "Error: " + err.message;
  }
}

window.addEventListener("DOMContentLoaded", () => {
  refreshStatus();
  const dz = el("dropzone");
  const fi = el("file-input");
  dz.addEventListener("click", () => fi.click());
  fi.addEventListener("change", e => { if (e.target.files.length) uploadFiles(e.target.files); });
  dz.addEventListener("dragover", e => { e.preventDefault(); dz.classList.add("dragover"); });
  dz.addEventListener("dragleave", () => dz.classList.remove("dragover"));
  dz.addEventListener("drop", e => {
    e.preventDefault();
    dz.classList.remove("dragover");
    if (e.dataTransfer.files.length) uploadFiles(e.dataTransfer.files);
  });
});
"""


def render_web_app_html(version: str) -> str:
    """Return the complete self-contained HTML page for ``aria web``."""
    safe_ver = html.escape(str(version))
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>ARIA v{safe_ver} — Local Omics Workspace</title>
<style>{_CSS}</style>
</head>
<body>
<header>
  <div class="brand">
    <h1>ARIA <span class="badge">v{safe_ver}</span></h1>
    <span class="badge" id="ai-status-badge">Checking AI...</span>
    <span class="badge" id="env-status-badge">Checking stacks...</span>
  </div>
  <div class="header-actions">
    <button class="btn small" onclick="startRun('demo', 'independent_donors')">Quick 1-Min Demo</button>
    <button class="btn small primary" onclick="openSettings()">Configure AI / Ollama</button>
  </div>
</header>

<main>
  <div class="tabs">
    <button class="tab-btn active" data-tab="new" onclick="switchTab('new')">1. New Analysis</button>
    <button class="tab-btn" data-tab="run" onclick="switchTab('run')">2. Live Progress &amp; Checkpoints</button>
    <button class="tab-btn" data-tab="reports" onclick="switchTab('reports')">3. Past Reports</button>
  </div>

  <section id="tab-new" class="panel active">
    <div class="card">
      <h2>Step 1 — Add Your Omics Data</h2>
      <p class="sub">Everything stays on your machine. ARIA verifies experimental design before running statistics so results stay scientifically defensible.</p>

      <div class="mode-pills">
        <button class="pill active" data-mode="upload" onclick="setIntakeMode('upload')">Upload Files (Drag &amp; Drop)</button>
        <button class="pill" data-mode="demo" onclick="setIntakeMode('demo')">Try Built-in Demo (No Key Needed)</button>
        <button class="pill" data-mode="geo" onclick="setIntakeMode('geo')">Public GEO Accession</button>
        <button class="pill" data-mode="local_path" onclick="setIntakeMode('local_path')">Local Folder Path</button>
      </div>

      <div id="mode-upload">
        <div id="dropzone" class="dropzone">
          <strong>Drag &amp; drop your data files here, or click to browse</strong>
          <span>Supports gene count tables (.tsv, .csv), single-cell files (.h5ad, .h5mu), sample sheets (.csv), or BAM/mcool files</span>
          <input id="file-input" type="file" multiple class="hidden">
        </div>
        <div id="upload-msg" class="muted" style="margin-top:8px;"></div>
        <div id="uploaded-list" class="chips"></div>
        <div style="margin-top:8px;">
          <a class="btn small" href="/api/sample-sheet-template" download="sample_sheet_template.csv">Download Sample Sheet Template (.csv)</a>
        </div>
      </div>

      <div id="mode-demo" class="hidden">
        <div class="callout">
          <strong>Zero setup required:</strong> Try ARIA right now with no API key and no files of your own.
        </div>
        <label class="field-label" for="demo-scenario-select">Demo scenario</label>
        <select id="demo-scenario-select">
          <option value="independent_donors">Independent Donors Bulk RNA-seq (8 simulated donors: 4 treated vs 4 control — full DE + HTML report)</option>
          <option value="technical_replicates">Anti-Pseudoreplication Governance Demo (8 technical libraries from 2 pools — shows CP 2.5 blocking invalid DE)</option>
        </select>
      </div>

      <div id="mode-geo" class="hidden">
        <label class="field-label" for="geo-input">NCBI GEO Accession</label>
        <input id="geo-input" type="text" placeholder="e.g. GSE121212 or GSE96583">
        <p class="muted">ARIA downloads public data atomically with SHA-256 verification before auditing experimental design.</p>
      </div>

      <div id="mode-local_path" class="hidden">
        <label class="field-label" for="local-path-input">Folder path on this computer</label>
        <input id="local-path-input" type="text" placeholder="e.g. ~/aria-data/my_experiment">
        <p class="muted">Recommended for large raw FASTQ or BAM directories so files are not copied.</p>
      </div>
    </div>

    <div id="sample-sheet-card" class="card hidden">
      <h2>Assign Experimental Groups &amp; Donors (Optional but Recommended)</h2>
      <p class="sub">Assign each sample to its group (e.g., <code>control</code> vs <code>treated</code>). Give distinct people/animals distinct <strong>Donor IDs</strong>; share a Donor ID only for repeated samples from the same subject or pool.</p>
      <div class="table-wrap">
        <table>
          <thead><tr><th>Sample Column</th><th>Condition / Group</th><th>Donor / Subject ID</th><th>Batch (Optional)</th></tr></thead>
          <tbody id="sample-tbody"></tbody>
        </table>
      </div>
      <div class="grid-2" style="margin-top:12px;">
        <div>
          <label class="field-label" for="contrast-test">Compare group (numerator)</label>
          <select id="contrast-test"></select>
        </div>
        <div>
          <label class="field-label" for="contrast-ref">Against baseline group (denominator)</label>
          <select id="contrast-ref"></select>
        </div>
      </div>
    </div>

    <div class="card">
      <h2>Step 2 — Describe Your Question in Plain Language</h2>
      <div class="chips">
        <button class="chip" onclick="el('question-input').value='Compare treated versus control samples, identify differentially expressed genes and enriched biological pathways, and check sample quality.'">Bulk RNA: Treated vs Control</button>
        <button class="chip" onclick="el('question-input').value='Cluster single-cell RNA-seq data, annotate cell types, and run donor-level pseudobulk differential expression between conditions.'">Single-cell RNA: Cell Types + Donor DE</button>
        <button class="chip" onclick="el('question-input').value='Assess chromatin accessibility differences and enriched transcription factor motifs between conditions.'">ATAC / Epigenomics</button>
      </div>
      <label class="field-label" for="question-input">Biological question</label>
      <textarea id="question-input" placeholder="Example: Compare treated versus control patient samples to identify differentially expressed genes and pathways..."></textarea>

      <div class="grid-2" style="margin-top:10px;">
        <div>
          <label class="field-label" for="organism-select">Organism &amp; Genome</label>
          <select id="organism-select">
            <option value="Homo sapiens (hg38)">Human — Homo sapiens (hg38)</option>
            <option value="Mus musculus (mm39)">Mouse — Mus musculus (mm39)</option>
            <option value="Rattus norvegicus (rn7)">Rat — Rattus norvegicus (rn7)</option>
            <option value="Danio rerio (danRer11)">Zebrafish — Danio rerio (danRer11)</option>
          </select>
        </div>
        <div style="display:flex; flex-direction:column; justify-content:flex-end; gap:8px; padding-bottom:4px;">
          <label class="row"><input id="chk-repro" type="checkbox" checked style="width:auto;"> Emit Reproducibility Capsule (RO-Crate + SHA-256)</label>
          <label class="row"><input id="chk-offline" type="checkbox" style="width:auto;"> Offline Deterministic Mode (runs with zero AI API key)</label>
        </div>
      </div>

      <div style="margin-top:18px;">
        <button id="start-btn" class="btn primary" onclick="startRun()">Start Audited Analysis</button>
      </div>
    </div>
  </section>

  <section id="tab-run" class="panel">
    <div id="run-empty" class="card">
      <h2>No Active Analysis Yet</h2>
      <p class="sub">Start an analysis from Tab 1 or click <strong>Quick 1-Min Demo</strong> in the top bar.</p>
    </div>

    <div id="run-live" class="hidden">
      <div class="card">
        <h2 id="run-title">Running...</h2>
        <div class="progress-bar"><div id="run-progress-fill" class="progress-fill"></div></div>
        <div id="run-phase-text" class="muted">Starting...</div>
        <div id="run-done-card" class="hidden" style="margin-top:14px;"></div>
      </div>

      <div id="cp-card" class="card hidden">
        <h2 id="cp-title">Action Needed</h2>
        <div id="cp-guide" class="callout"></div>
        <pre id="cp-question" class="cp-text"></pre>
        <div id="cp-options" class="cp-options"></div>
      </div>

      <div class="card">
        <h2>Activity Log</h2>
        <div id="run-log" class="log-box"></div>
      </div>
    </div>
  </section>

  <section id="tab-reports" class="panel">
    <div class="card">
      <div class="row" style="justify-content:space-between;">
        <div>
          <h2>Completed Audited Reports</h2>
          <p class="sub">Stored locally in <code>~/.aria/reports/</code>. Every report is self-contained HTML with no external tracking.</p>
        </div>
        <button class="btn small" onclick="loadReports()">Refresh</button>
      </div>
      <div id="reports-list"></div>
    </div>
  </section>
</main>

<div id="settings-modal" class="modal-backdrop">
  <div class="modal">
    <div class="row" style="justify-content:space-between;">
      <h2 style="margin:0;">Configure AI Provider</h2>
      <button class="btn small" onclick="closeSettings()">Close</button>
    </div>
    <p class="sub">API keys stay strictly on your machine (<code>~/.aria/.env</code>, chmod 600). Statistical tests always run locally.</p>

    <label class="field-label" for="cfg-provider">AI Provider</label>
    <select id="cfg-provider" onchange="onProviderChange()">
      <option value="anthropic">Anthropic (Claude)</option>
      <option value="openai">OpenAI (GPT)</option>
      <option value="gemini">Google (Gemini)</option>
      <option value="ollama">Local AI via Ollama ($0 / Private / Offline)</option>
      <option value="offline">Offline Deterministic Mode (No API Key)</option>
    </select>

    <div id="cfg-key-group">
      <label class="field-label" for="cfg-api-key">API Key (leave blank to keep existing saved key)</label>
      <input id="cfg-api-key" type="password" placeholder="Paste your API key here...">
    </div>

    <div id="cfg-ollama-group" class="hidden">
      <label class="field-label" for="cfg-ollama-base">Local Ollama URL</label>
      <div class="row">
        <input id="cfg-ollama-base" type="text" value="http://localhost:11434" style="flex:1;">
        <button class="btn small" onclick="probeOllama()">Detect Models</button>
      </div>
      <div id="cfg-ollama-status" class="muted" style="margin-top:6px;"></div>
    </div>

    <label class="field-label" for="cfg-model">Model (optional — leave blank for recommended default)</label>
    <input id="cfg-model" type="text" placeholder="Leave blank for recommended default">

    <label class="row" style="margin-top:12px;">
      <input id="cfg-test-conn" type="checkbox" checked style="width:auto;"> Test connection after saving
    </label>

    <div class="row" style="margin-top:16px;">
      <button class="btn primary" onclick="saveSettings()">Save Settings</button>
      <span id="cfg-save-msg" class="muted"></span>
    </div>
  </div>
</div>

<script>{_JS}</script>
</body>
</html>
"""
