"""Self-contained zero-dependency HTML/CSS/JS frontend for ``aria web``.

Designed for wet-lab biologists and researchers with zero bioinformatics or
command-line experience: drag-and-drop uploads, interactive sample-group
assignment table, plain-language checkpoint guides (CP 1-5), one-click built-in
demos, and an in-browser AI provider configurator (Claude, OpenAI, Gemini,
local Ollama, or Offline Deterministic Mode).

Note: This interactive control-plane page is served exclusively by
``aria.web_server`` and is completely separate from ARIA's static,
script-free ``report.html`` artifacts.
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
.row-excluded { background: #f8fafc; opacity: 0.72; }
.radio-group { display: flex; flex-direction: column; gap: 8px; margin: 8px 0 12px; }
.radio-card {
  display: flex; align-items: flex-start; gap: 10px; padding: 10px 12px;
  border: 1px solid var(--line); border-radius: 8px; background: #fbfdff; cursor: pointer;
}
.radio-card input[type="radio"] { margin-top: 3px; width: auto; flex-shrink: 0; }
.design-confirm-box {
  margin-top: 14px; padding: 12px 14px; border: 1px solid #cbd5e1;
  border-radius: 9px; background: #f8fafc;
}
.login-wrap { max-width: 460px; margin: 72px auto; padding: 0 18px; }
"""

_JS = r"""
const state = {
  uploadSessionId: null,
  uploadedFiles: [],
  sampleRows: [],
  biologicalUnitDeclaration: "",
  designConfirmed: false,
  intakeMode: "upload",
  activeRunId: null,
  pollTimer: null,
  status: null,
};

function esc(val) {
  return String(val ?? "")
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;")
    .replace(/'/g, "&#39;");
}

function safeLocalUrl(url) {
  const s = String(url || "");
  if (s.startsWith("/") && !s.startsWith("//") && !s.startsWith("/\\")) return s;
  return "#";
}

function getAuthToken() {
  const meta = document.querySelector('meta[name="aria-token"]');
  return meta ? (meta.getAttribute("content") || "") : "";
}

async function api(path, opts = {}) {
  const headers = new Headers(opts.headers || {});
  const tok = getAuthToken();
  if (tok) headers.set("X-ARIA-Token", tok);
  const res = await fetch(path, { ...opts, headers, credentials: "same-origin" });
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
  updateRunReadiness();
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
    const bulkReady = Boolean(st.bulk_rna_ready);
    const envBadge = el("env-status-badge");
    if (rnaReady) {
      envBadge.className = "badge ok";
      envBadge.textContent = "RNA Science Stack: Ready";
    } else if (bulkReady) {
      envBadge.className = "badge ok";
      envBadge.textContent = "Bulk RNA Stack: Ready (matrix-only image)";
    } else {
      envBadge.className = "badge warn";
      envBadge.textContent = "RNA Stack Missing (run: aria setup rna)";
    }
  } catch (err) {
    console.error(err);
  }
}

function invalidateDesignConfirmation() {
  state.designConfirmed = false;
  const chk = el("design-confirm-chk");
  if (chk) chk.checked = false;
}

function syncBiologicalUnitRadios() {
  document.querySelectorAll('input[name="bio-unit-declaration"]').forEach(radio => {
    radio.checked = radio.value === state.biologicalUnitDeclaration;
  });
  const helper = el("fill-independent-wrap");
  if (helper) helper.classList.toggle("hidden", state.biologicalUnitDeclaration !== "all_independent");
}

function onBiologicalUnitChange(val) {
  state.biologicalUnitDeclaration = val;
  syncBiologicalUnitRadios();
  invalidateDesignConfirmation();
  updateDesignSummary();
}

function fillIndependentDonorIds() {
  if (state.biologicalUnitDeclaration !== "all_independent") return;
  state.sampleRows.forEach(r => {
    if (!r.excluded && !String(r.donor_id || "").trim()) {
      r.donor_id = r.sample_id;
    }
  });
  invalidateDesignConfirmation();
  renderSampleTable();
}

function onContrastChange() {
  invalidateDesignConfirmation();
  updateDesignSummary();
}

function onDataTypeChange() {
  invalidateDesignConfirmation();
  updateDesignSummary();
}

function onDesignConfirmChange() {
  state.designConfirmed = Boolean(el("design-confirm-chk").checked);
  updateRunReadiness();
}

function renderUploadedFiles() {
  const box = el("uploaded-list");
  if (!state.uploadedFiles.length) {
    box.innerHTML = "";
    el("sample-sheet-card").classList.add("hidden");
    updateRunReadiness();
    return;
  }
  box.innerHTML = state.uploadedFiles.map(f =>
    `<span class="chip">${esc(f.filename)} (${(Number(f.size_bytes || 0) / 1024).toFixed(1)} KB)</span>`
  ).join("");
  if (state.sampleRows.length) {
    el("sample-sheet-card").classList.remove("hidden");
    syncBiologicalUnitRadios();
    const chk = el("design-confirm-chk");
    if (chk) chk.checked = state.designConfirmed;
    renderSampleTable();
  } else {
    el("sample-sheet-card").classList.add("hidden");
    updateRunReadiness();
  }
}

function renderSampleTable() {
  const tbody = el("sample-tbody");
  tbody.innerHTML = state.sampleRows.map((r, i) => `
    <tr class="${r.excluded ? "row-excluded" : ""}">
      <td><code>${esc(r.sample_id)}</code></td>
      <td><input type="text" value="${esc(r.condition)}" ${r.excluded ? "disabled" : ""} oninput="updateSampleRow(${i}, 'condition', this.value)" placeholder="Required (e.g. control)"></td>
      <td><input type="text" value="${esc(r.donor_id)}" ${r.excluded ? "disabled" : ""} oninput="updateSampleRow(${i}, 'donor_id', this.value)" placeholder="Donor / subject ID"></td>
      <td><input type="text" value="${esc(r.batch || "")}" ${r.excluded ? "disabled" : ""} oninput="updateSampleRow(${i}, 'batch', this.value)" placeholder="Optional"></td>
      <td style="text-align:center;"><input type="checkbox" ${r.excluded ? "checked" : ""} onchange="toggleSampleExcluded(${i}, this.checked)" aria-label="Exclude ${esc(r.sample_id)}"></td>
      <td><input type="text" value="${esc(r.exclude_reason || "")}" ${r.excluded ? "" : "disabled"} oninput="updateSampleRow(${i}, 'exclude_reason', this.value)" placeholder="Required reason if excluded"></td>
    </tr>
  `).join("");
  refreshContrastPickers();
  updateDesignSummary();
}

function updateSampleRow(idx, key, val) {
  state.sampleRows[idx][key] = String(val || "").trim();
  invalidateDesignConfirmation();
  if (key === "condition") refreshContrastPickers();
  updateDesignSummary();
}

function toggleSampleExcluded(idx, checked) {
  state.sampleRows[idx].excluded = Boolean(checked);
  if (!checked) state.sampleRows[idx].exclude_reason = "";
  invalidateDesignConfirmation();
  renderSampleTable();
}

function refreshContrastPickers() {
  const conds = [...new Set(
    state.sampleRows
      .filter(r => !r.excluded)
      .map(r => String(r.condition || "").trim())
      .filter(Boolean)
  )];
  const testSel = el("contrast-test");
  const refSel = el("contrast-ref");
  const prevT = testSel.value;
  const prevR = refSel.value;
  const opts = `<option value="">-- Select --</option>` + conds.map(c =>
    `<option value="${esc(c)}">${esc(c)}</option>`
  ).join("");
  testSel.innerHTML = opts;
  refSel.innerHTML = opts;
  testSel.value = conds.includes(prevT) ? prevT : "";
  refSel.value = conds.includes(prevR) ? prevR : "";
}

function validateUploadDesign() {
  const errors = [];
  const dataType = el("data-type-select").value.trim();
  const included = state.sampleRows.filter(r => !r.excluded);
  const excluded = state.sampleRows.filter(r => r.excluded);
  const decl = state.biologicalUnitDeclaration;
  const testG = el("contrast-test").value.trim();
  const refG = el("contrast-ref").value.trim();

  if (!dataType) errors.push("Select an assay / data type.");
  if (!included.length) errors.push("At least one sample must remain included.");

  const missingCond = included.filter(r => !String(r.condition || "").trim()).map(r => r.sample_id);
  if (missingCond.length) errors.push(`Missing condition for: ${missingCond.join(", ")}.`);

  const missingReason = excluded.filter(r => !String(r.exclude_reason || "").trim()).map(r => r.sample_id);
  if (missingReason.length) errors.push(`Missing exclusion reason for: ${missingReason.join(", ")}.`);

  if (!decl) {
    errors.push("Select a biological unit declaration above.");
  } else if (decl === "shared_or_paired") {
    const missingDonor = included.filter(r => !String(r.donor_id || "").trim()).map(r => r.sample_id);
    if (missingDonor.length) errors.push(`Missing Donor / Subject ID for: ${missingDonor.join(", ")}.`);
  } else if (decl === "all_independent") {
    const seen = new Set();
    const dups = new Set();
    included.forEach(r => {
      const eff = String(r.donor_id || "").trim() || r.sample_id;
      if (seen.has(eff)) dups.add(eff);
      seen.add(eff);
    });
    if (dups.size) errors.push(`Duplicate Donor ID(s) (${[...dups].join(", ")}) conflict with "all independent".`);
  }

  if (!testG || !refG) {
    errors.push("Select both numerator (test) and denominator (reference) groups for the directed contrast.");
  } else if (testG === refG) {
    errors.push("Test and reference contrast groups must be different.");
  }

  return { errors, dataType, included, excluded, decl, testG, refG };
}

function updateDesignSummary() {
  if (!state.sampleRows.length) {
    updateRunReadiness();
    return;
  }
  const { errors, dataType, included, excluded, decl, testG, refG } = validateUploadDesign();
  const groupMap = new Map();
  included.forEach(r => {
    const c = String(r.condition || "").trim() || "(unassigned)";
    if (!groupMap.has(c)) groupMap.set(c, { samples: 0, donors: new Set() });
    const entry = groupMap.get(c);
    entry.samples += 1;
    const d = String(r.donor_id || "").trim() || (decl === "all_independent" ? r.sample_id : "");
    if (d) entry.donors.add(d);
  });
  const groupText = [...groupMap.entries()]
    .map(([g, info]) => `${g}: ${info.samples} sample(s), ${info.donors.size} unique donor ID(s)`)
    .join(" | ") || "None";
  const declLabel = decl === "all_independent"
    ? "All independent biological units (user-declared)"
    : (decl === "shared_or_paired" ? "Shared donors / paired / technical replicates" : "Not declared");
  const contrastLabel = (testG && refG) ? `${testG} vs ${refG} (reference)` : "Not selected";

  el("design-summary").innerHTML = `
    <strong>Design summary:</strong><br>
    Assay: <code>${esc(dataType || "Not selected")}</code> &middot;
    Included: <strong>${included.length}</strong> &middot;
    Excluded: <strong>${excluded.length}</strong><br>
    Groups: ${esc(groupText)}<br>
    Biological units: ${esc(declLabel)}<br>
    Directed contrast: <strong>${esc(contrastLabel)}</strong>
  `;

  const errBox = el("design-errors");
  if (errors.length) {
    errBox.classList.remove("hidden");
    errBox.innerHTML = `<strong>Resolve before running:</strong><ul style="margin:6px 0 0 18px;padding:0;">` +
      errors.map(e => `<li>${esc(e)}</li>`).join("") + `</ul>`;
    invalidateDesignConfirmation();
  } else {
    errBox.classList.add("hidden");
    errBox.innerHTML = "";
  }
  el("design-confirm-chk").disabled = errors.length > 0;
  updateRunReadiness();
}

function updateRunReadiness() {
  const btn = el("start-btn");
  const hint = el("start-hint");
  if (!btn) return;
  if (state.intakeMode !== "upload") {
    btn.disabled = false;
    if (hint) hint.textContent = "";
    return;
  }
  if (!state.uploadSessionId) {
    btn.disabled = true;
    if (hint) hint.textContent = "Upload at least one file (or switch to Demo / GEO / Local Path) to run.";
    return;
  }
  if (state.sampleRows.length) {
    const { errors } = validateUploadDesign();
    const ready = errors.length === 0 && state.designConfirmed;
    btn.disabled = !ready;
    if (hint) {
      hint.textContent = ready
        ? ""
        : "Complete all required sample-sheet fields, biological unit declaration, assay type, directed contrast, and confirm the checkbox above.";
    }
    return;
  }
  btn.disabled = false;
  if (hint) hint.textContent = "";
}

async function uploadFiles(fileList) {
  el("upload-msg").textContent = "Uploading...";
  const failures = [];
  for (const file of fileList) {
    const qs = new URLSearchParams({ filename: file.name });
    if (state.uploadSessionId) qs.set("session_id", state.uploadSessionId);
    try {
      const resp = await api(`/api/uploads?${qs.toString()}`, {
        method: "POST",
        headers: { "Content-Type": "application/octet-stream" },
        body: file,
      });
      state.uploadSessionId = resp.session_id;
      state.uploadedFiles.push({ filename: resp.filename, size_bytes: resp.size_bytes });
      if (resp.detected_samples && resp.detected_samples.length && !state.sampleRows.length) {
        state.sampleRows = resp.detected_samples.map(s => ({
          sample_id: String(s),
          condition: "",
          donor_id: "",
          batch: "",
          excluded: false,
          exclude_reason: "",
        }));
        state.biologicalUnitDeclaration = "";
        invalidateDesignConfirmation();
      }
    } catch (err) {
      failures.push(`${file.name}: ${err.message}`);
    }
  }
  el("file-input").value = "";
  if (failures.length) {
    el("upload-msg").textContent = `${state.uploadedFiles.length} file(s) staged. Upload error(s): ${failures.join("; ")}`;
  } else {
    el("upload-msg").textContent = `${state.uploadedFiles.length} file(s) staged safely on your computer.`;
  }
  renderUploadedFiles();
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
    const chosenDt = el("data-type-select").value.trim();
    if (chosenDt) payload.data_type = chosenDt;
    if (state.sampleRows.length) {
      const check = validateUploadDesign();
      if (check.errors.length) {
        alert("Please fix design errors first:\n- " + check.errors.join("\n- "));
        return;
      }
      if (!el("design-confirm-chk").checked) {
        alert("Please check the design confirmation box before starting the analysis.");
        return;
      }
      payload.sample_rows = state.sampleRows.map(r => ({
        sample_id: r.sample_id,
        condition: r.condition,
        donor_id: r.donor_id,
        batch: r.batch || "",
        excluded: Boolean(r.excluded),
        exclude_reason: r.exclude_reason || "",
      }));
      payload.biological_unit_declaration = state.biologicalUnitDeclaration;
      payload.design_confirmed = true;
      payload.comparisons = [[check.testG, check.refG]];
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
    updateRunReadiness();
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
    const run = await api(`/api/runs/${encodeURIComponent(state.activeRunId)}`);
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
  el("run-title").textContent = `Run ${run.experiment_id || run.run_id} — ${String(run.status || "").toUpperCase()}`;
  const pct = Math.round((Number(run.progress) || 0) * 100);
  el("run-progress-fill").style.width = `${Math.max(4, Math.min(100, pct))}%`;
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
      const label = String(opt);
      const isCancel = label.toLowerCase().includes("cancel");
      btn.className = "btn " + (isCancel ? "danger" : (i === 0 ? "primary" : ""));
      btn.textContent = label;
      btn.onclick = () => submitCheckpoint(cp.message_id, label);
      optsBox.appendChild(btn);
    });
  } else {
    cpCard.classList.add("hidden");
  }

  const doneCard = el("run-done-card");
  if (run.status === "completed" && run.report_url) {
    const repHref = esc(safeLocalUrl(run.report_url));
    const capHref = run.capsule_url ? esc(safeLocalUrl(run.capsule_url)) : "";
    doneCard.classList.remove("hidden");
    doneCard.className = "callout ok";
    doneCard.innerHTML = `
      <strong>Analysis complete!</strong> Your audited HTML report and reproducibility bundle are ready.
      <div class="row" style="margin-top:10px;">
        <a class="btn ok" href="${repHref}" target="_blank" rel="noopener">Open Audited Report (report.html)</a>
        ${capHref ? `<a class="btn" href="${capHref}">Download Reproducibility Capsule (.zip)</a>` : ""}
      </div>
    `;
  } else if (run.status === "blocked") {
    doneCard.classList.remove("hidden");
    doneCard.className = "callout warn";
    doneCard.innerHTML = `<strong>Stopped safely (fail-closed governance):</strong> ARIA prevented an invalid statistical test (e.g., insufficient independent biological replicates or confounding). Review the checkpoint summary above.`;
  } else if (run.status === "error") {
    doneCard.classList.remove("hidden");
    doneCard.className = "callout danger";
    doneCard.innerHTML = `<strong>Run stopped with an error:</strong> ${esc(run.error || "Unknown error")}`;
  } else {
    doneCard.classList.add("hidden");
  }

  const logs = (run.events || []).map(e => `[${e.sender}] ${e.text}`).join("\n");
  el("run-log").textContent = logs || "Waiting for ARIA orchestrator...";
}

async function submitCheckpoint(messageId, choice) {
  document.querySelectorAll("#cp-options button").forEach(b => b.disabled = true);
  try {
    await api(`/api/runs/${encodeURIComponent(state.activeRunId)}/checkpoint`, {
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
          <td><strong>${esc(r.dir_name)}</strong></td>
          <td class="muted">${esc(r.updated_utc)}</td>
          <td>${r.has_rocrate ? "RO-Crate 1.1" : "HTML"}</td>
          <td><a class="btn small primary" href="${esc(safeLocalUrl(r.report_url))}" target="_blank" rel="noopener">Open Report</a></td>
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
  updateRunReadiness();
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

_APP_BODY_TEMPLATE = """<header>
  <div class="brand">
    <h1>ARIA <span class="badge">v__SAFE_VER__</span></h1>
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
      <h2>Assign Experimental Groups, Donors &amp; Biological Units</h2>
      <p class="sub">ARIA never guesses conditions, donor identity, or contrast direction from sample names. Assign every included sample below, or explicitly exclude a sample with a recorded reason.</p>

      <label class="field-label" for="data-type-select">Assay / Data Type (required)</label>
      <select id="data-type-select" onchange="onDataTypeChange()">
        <option value="">-- Select assay / data type --</option>
        <option value="bulk_RNA">Bulk RNA-seq (count matrix)</option>
        <option value="bulk_RNA_raw">Bulk RNA-seq (raw FASTQ)</option>
        <option value="scRNA">Single-cell RNA-seq</option>
        <option value="bulk_ATAC">Bulk ATAC-seq</option>
        <option value="scATAC">Single-cell ATAC-seq</option>
        <option value="ChIP">ChIP-seq</option>
        <option value="CUT_AND_RUN">CUT&amp;RUN</option>
        <option value="CUT_AND_TAG">CUT&amp;Tag</option>
        <option value="HiC">Hi-C / Micro-C</option>
      </select>

      <label class="field-label" style="margin-top:14px;">Biological Unit Declaration (required — choose one)</label>
      <div class="radio-group" role="radiogroup" aria-label="Biological unit declaration">
        <label class="radio-card">
          <input type="radio" name="bio-unit-declaration" value="all_independent" onchange="onBiologicalUnitChange(this.value)">
          <span><strong>All included samples are independent biological units</strong> — every included sample comes from a distinct animal, patient, or independent culture (no shared donors, paired samples, or technical replicates).</span>
        </label>
        <label class="radio-card">
          <input type="radio" name="bio-unit-declaration" value="shared_or_paired" onchange="onBiologicalUnitChange(this.value)">
          <span><strong>Shared donors, paired design, or technical replicates</strong> — some samples share a donor/patient/pool or are repeated measurements (requires an explicit Donor / Subject ID for every included row).</span>
        </label>
      </div>
      <div id="fill-independent-wrap" class="hidden" style="margin-bottom:10px;">
        <button type="button" class="btn small" onclick="fillIndependentDonorIds()">Fill empty Donor IDs from Sample IDs (user-declared)</button>
        <span class="muted">Records <code>user_declared_all_independent</code> provenance; existing Donor IDs are preserved.</span>
      </div>

      <div class="table-wrap">
        <table>
          <thead><tr><th>Sample Column</th><th>Condition / Group</th><th>Donor / Subject ID</th><th>Batch (Optional)</th><th>Exclude</th><th>Exclude Reason</th></tr></thead>
          <tbody id="sample-tbody"></tbody>
        </table>
      </div>
      <div class="grid-2" style="margin-top:12px;">
        <div>
          <label class="field-label" for="contrast-test">Compare group (numerator / test)</label>
          <select id="contrast-test" onchange="onContrastChange()">
            <option value="">-- Select --</option>
          </select>
        </div>
        <div>
          <label class="field-label" for="contrast-ref">Against baseline group (denominator / reference)</label>
          <select id="contrast-ref" onchange="onContrastChange()">
            <option value="">-- Select --</option>
          </select>
        </div>
      </div>

      <div id="design-summary" class="callout" style="margin-top:14px;"></div>
      <div id="design-errors" class="callout danger hidden"></div>
      <div class="design-confirm-box">
        <label class="row">
          <input id="design-confirm-chk" type="checkbox" onchange="onDesignConfirmChange()" disabled style="width:auto;">
          <span>I confirm the group counts, explicit exclusions, biological unit declaration, assay type, and directed contrast above are accurate.</span>
        </label>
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
        <button id="start-btn" class="btn primary" onclick="startRun()" disabled>Run Analysis</button>
        <div id="start-hint" class="muted" style="margin-top:6px;"></div>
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
</div>"""


def render_web_app_html(version: str, *, auth_token: str = "") -> str:
    """Return the complete self-contained HTML page for ``aria web``."""
    safe_ver = html.escape(str(version), quote=True)
    safe_tok = html.escape(str(auth_token or ""), quote=True)
    body = _APP_BODY_TEMPLATE.replace("__SAFE_VER__", safe_ver)
    return (
        "<!DOCTYPE html>\n"
        '<html lang="en">\n'
        "<head>\n"
        '<meta charset="utf-8">\n'
        '<meta name="viewport" content="width=device-width, initial-scale=1">\n'
        f'<meta name="aria-token" content="{safe_tok}">\n'
        f"<title>ARIA v{safe_ver} — Local Omics Workspace</title>\n"
        f"<style>{_CSS}</style>\n"
        "</head>\n"
        "<body>\n"
        f"{body}\n"
        f"<script>{_JS}</script>\n"
        "</body>\n"
        "</html>\n"
    )


def render_token_login_html(version: str, *, error: str = "") -> str:
    """Return the minimal token-entry page served on unauthenticated non-loopback requests."""
    safe_ver = html.escape(str(version), quote=True)
    err_block = (
        f'<div class="callout danger">{html.escape(str(error), quote=True)}</div>'
        if error
        else ""
    )
    return (
        "<!DOCTYPE html>\n"
        '<html lang="en">\n'
        "<head>\n"
        '<meta charset="utf-8">\n'
        '<meta name="viewport" content="width=device-width, initial-scale=1">\n'
        f"<title>ARIA v{safe_ver} — Access Token Required</title>\n"
        f"<style>{_CSS}</style>\n"
        "</head>\n"
        "<body>\n"
        '<div class="login-wrap">\n'
        '  <div class="card">\n'
        f"    <h2>ARIA v{safe_ver} — Sign In</h2>\n"
        '    <p class="sub">This workspace is bound to a non-loopback address. Enter the access token printed by <code>aria web</code> (or open the <code>?token=...</code> URL once) to start an authenticated browser session.</p>\n'
        f"    {err_block}\n"
        '    <form method="POST" action="/api/auth/login">\n'
        '      <label class="field-label" for="token-input">Access Token</label>\n'
        '      <input id="token-input" name="token" type="password" autocomplete="off" required placeholder="Paste session token">\n'
        '      <div style="margin-top:14px;"><button type="submit" class="btn primary">Continue</button></div>\n'
        "    </form>\n"
        "  </div>\n"
        "</div>\n"
        "</body>\n"
        "</html>\n"
    )
