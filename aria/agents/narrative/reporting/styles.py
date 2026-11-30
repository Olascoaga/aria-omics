"""Self-contained editorial CSS stylesheet for ARIA HTML reports.

Pure static CSS with zero external dependencies (no CDNs, remote fonts, or
JavaScript), preserving byte-identical output in ``reproducible_mode`` and
passing strict HTML-safety checks.
"""

from __future__ import annotations

REPORT_CSS = """\
  :root {
    --page-bg:       #f8fafc;
    --bg:            #ffffff;
    --bg-alt:        #f8fafc;
    --bg-subtle:     #fbfdff;
    --panel:         #f1f5f9;
    --text:          #1e293b;
    --muted:         #475569;
    --dim:           #64748b;
    --border:        #e2e8f0;
    --border-strong: #cbd5e1;
    --navy:          #0f172a;
    --blue:          #1d4ed8;
    --indigo:        #4338ca;
    --violet:        #6d28d9;
    --teal:          #0f766e;
    --teal-soft:     #f0fdfa;
    --green:         #047857;
    --amber:         #b45309;
    --red:           #b91c1c;
    --radius-sm:     6px;
    --radius-md:     8px;
    --radius-lg:     12px;
  }

  * { box-sizing: border-box; margin: 0; padding: 0; }

  html {
    scroll-behavior: smooth;
    -webkit-font-smoothing: antialiased;
    -moz-osx-font-smoothing: grayscale;
  }

  body {
    font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Inter, Roboto,
                 'Helvetica Neue', system-ui, sans-serif;
    background: var(--page-bg);
    color: var(--text);
    line-height: 1.65;
    padding: 2rem 1.25rem 3.5rem;
    font-size: 15px;
    font-feature-settings: "cv02", "cv03", "cv04", "cv11";
  }

  .report-shell {
    max-width: 1080px;
    margin: 0 auto;
    background: var(--bg);
    border: 1px solid var(--border);
    border-radius: var(--radius-lg);
    box-shadow: 0 1px 3px rgba(15, 23, 42, 0.04),
                0 10px 30px rgba(15, 23, 42, 0.04);
    padding: 2.5rem 2.75rem 2.75rem;
    border-top: 4px solid var(--teal);
  }

  /* ── Masthead & quick navigation ───────────────────────────────────── */
  .report-header {
    padding-bottom: 1.35rem;
    margin-bottom: 1.25rem;
    border-bottom: 1px solid var(--border);
  }

  .report-kicker {
    display: inline-block;
    font-size: 0.72rem;
    font-weight: 700;
    letter-spacing: 0.08em;
    text-transform: uppercase;
    color: var(--teal);
    background: var(--teal-soft);
    border: 1px solid #99f6e4;
    padding: 0.18rem 0.6rem;
    border-radius: 999px;
    margin-bottom: 0.65rem;
  }

  h1 {
    color: var(--navy);
    font-size: 1.85rem;
    font-weight: 750;
    letter-spacing: -0.025em;
    line-height: 1.2;
    margin-bottom: 0.65rem;
  }

  .meta {
    color: var(--muted);
    font-size: 0.84rem;
    line-height: 1.7;
    margin: 0;
  }

  .meta-row {
    display: flex;
    flex-wrap: wrap;
    align-items: center;
    gap: 0.45rem 0.7rem;
    margin-top: 0.35rem;
  }

  .meta-chip {
    display: inline-flex;
    align-items: center;
    gap: 0.3rem;
    background: var(--bg-alt);
    border: 1px solid var(--border);
    border-radius: var(--radius-sm);
    padding: 0.16rem 0.55rem;
    font-size: 0.8rem;
    color: var(--muted);
  }

  .meta-chip strong { color: var(--navy); font-weight: 600; }

  .report-nav {
    display: flex;
    flex-wrap: wrap;
    gap: 0.4rem;
    margin: 0 0 1.6rem;
    padding: 0.55rem 0.7rem;
    background: var(--bg-alt);
    border: 1px solid var(--border);
    border-radius: var(--radius-md);
  }

  .report-nav a {
    font-size: 0.8rem;
    font-weight: 600;
    color: var(--muted);
    text-decoration: none;
    padding: 0.25rem 0.65rem;
    border-radius: var(--radius-sm);
    transition: background-color 0.15s ease, color 0.15s ease;
  }

  .report-nav a:hover {
    background: var(--bg);
    color: var(--teal);
    box-shadow: 0 1px 2px rgba(15, 23, 42, 0.06);
  }

  /* ── Section rhythm & headings (h1 > h2 > h3 > h4) ─────────────────── */
  .report-section {
    scroll-margin-top: 1.25rem;
  }

  h2 {
    position: relative;
    color: var(--navy);
    font-size: 1.15rem;
    font-weight: 700;
    letter-spacing: -0.012em;
    margin: 2.35rem 0 0.95rem;
    padding-bottom: 0.5rem;
    border-bottom: 1px solid var(--border);
  }

  h2::after {
    content: "";
    position: absolute;
    left: 0;
    bottom: -1px;
    width: 44px;
    height: 2px;
    background: var(--teal);
  }

  h3 {
    color: var(--navy);
    font-size: 0.96rem;
    font-weight: 700;
    letter-spacing: -0.005em;
    margin: 1.35rem 0 0.5rem;
  }

  .card > h3:first-child,
  .provenance-body > h3:first-child {
    margin-top: 0;
  }

  h4 {
    color: var(--navy);
    font-size: 0.96rem;
    font-weight: 650;
    margin: 0;
    line-height: 1.35;
  }

  p { margin: 0.55rem 0; }

  .section-intro {
    color: var(--muted);
    font-size: 0.875rem;
    margin: 0 0 0.85rem;
  }

  .kicker {
    display: block;
    color: var(--dim);
    font-size: 0.72rem;
    font-weight: 700;
    letter-spacing: 0.06em;
    text-transform: uppercase;
    margin: 0 0 0.35rem;
  }

  /* ── Cards & callouts ──────────────────────────────────────────────── */
  .card {
    background: var(--bg-subtle);
    border: 1px solid var(--border);
    border-radius: var(--radius-md);
    padding: 1.25rem 1.5rem;
    margin: 0.85rem 0;
  }

  .question-card {
    background: var(--bg-alt);
    border: 1px solid var(--border);
    border-left: 3px solid var(--navy);
    border-radius: var(--radius-md);
    padding: 1rem 1.35rem;
    margin: 0 0 1.4rem;
  }

  .question-card p {
    margin: 0.25rem 0 0;
    color: var(--text);
    font-size: 0.95rem;
  }

  .card-lead {
    background: var(--bg-alt);
    border-left: 3px solid var(--teal);
  }

  .card-lead > p:first-child {
    font-size: 0.98rem;
    line-height: 1.7;
    color: var(--navy);
  }

  .modality-card {
    background: var(--bg);
    border: 1px solid var(--border);
    border-top: 3px solid var(--modality-accent, var(--teal));
    border-radius: var(--radius-md);
    padding: 1.25rem 1.5rem;
    margin: 1rem 0;
    box-shadow: 0 1px 2px rgba(15, 23, 42, 0.03);
  }

  .modality-card > h3:first-child {
    font-size: 1rem;
    letter-spacing: -0.01em;
    padding-bottom: 0.55rem;
    margin-bottom: 0.35rem;
    border-bottom: 1px solid var(--border);
  }

  .warning {
    border: 1px solid #fde68a;
    border-left: 4px solid var(--amber);
    padding: 0.75rem 1rem;
    background: #fffbeb;
    color: #92400e;
    font-size: 0.88rem;
    margin: 0.85rem 0;
    border-radius: var(--radius-sm);
  }

  .warning ul { margin: 0.4rem 0 0 1.2rem; }
  .warning li { margin: 0.2rem 0; }

  /* ── Badges & KPI strip ────────────────────────────────────────────── */
  .badge {
    display: inline-flex;
    align-items: center;
    padding: 0.16rem 0.58rem;
    border-radius: 999px;
    font-size: 0.69rem;
    font-weight: 700;
    letter-spacing: 0.04em;
    text-transform: uppercase;
    white-space: nowrap;
    vertical-align: middle;
    line-height: 1.4;
  }

  .high   { background: #ecfdf5; color: var(--green);  border: 1px solid #a7f3d0; }
  .medium { background: #fffbeb; color: var(--amber);  border: 1px solid #fde68a; }
  .low    { background: #fef2f2; color: var(--red);    border: 1px solid #fecaca; }
  .insuff { background: var(--panel); color: var(--muted); border: 1px solid var(--border-strong); }
  .tier-badge { background: #eef2ff; color: var(--indigo); border: 1px solid #c7d2fe; }
  .chip-neutral { background: var(--bg); color: var(--muted); border: 1px solid var(--border); }

  .qc-kpi-grid {
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(150px, 1fr));
    gap: 0.75rem;
    margin-bottom: 0.9rem;
  }

  .qc-kpi {
    background: var(--bg);
    border: 1px solid var(--border);
    border-radius: var(--radius-md);
    padding: 0.7rem 0.95rem;
    display: flex;
    flex-direction: row;
    align-items: center;
    justify-content: space-between;
    gap: 0.5rem;
  }

  .qc-kpi-value {
    font-size: 1.35rem;
    font-weight: 750;
    color: var(--navy);
    line-height: 1.1;
    font-variant-numeric: tabular-nums;
  }

  /* ── Narrative blocks ──────────────────────────────────────────────── */
  .narrative-block {
    border-top: 1px solid var(--border);
    padding-top: 1.1rem;
    margin-top: 1.1rem;
  }

  .modality-card > .narrative-block:first-of-type {
    border-top: none;
    padding-top: 0.45rem;
    margin-top: 0.25rem;
  }

  .block-header {
    display: flex;
    flex-wrap: wrap;
    align-items: center;
    justify-content: space-between;
    gap: 0.4rem 0.75rem;
    margin-bottom: 0.45rem;
  }

  .block-badges {
    display: inline-flex;
    flex-wrap: wrap;
    align-items: center;
    gap: 0.35rem;
  }

  .block-warnings {
    margin: 0.55rem 0 0.55rem 1.2rem;
    color: var(--amber);
    font-size: 0.88rem;
  }

  .block-warnings li { margin: 0.2rem 0; }

  .table-links {
    display: flex;
    flex-wrap: wrap;
    align-items: center;
    gap: 0.4rem;
    font-size: 0.83rem;
    color: var(--muted);
    margin: 0.7rem 0 0.25rem;
  }

  .table-links a {
    display: inline-flex;
    align-items: center;
    padding: 0.18rem 0.55rem;
    border-radius: var(--radius-sm);
    background: var(--bg-alt);
    border: 1px solid var(--border);
    color: var(--blue);
    text-decoration: none;
    font-weight: 500;
  }

  .table-links a:hover {
    border-color: var(--blue);
    background: #eff6ff;
  }

  /* ── Code, tables, prose panels, figures ───────────────────────────── */
  code {
    font-family: 'JetBrains Mono', 'SFMono-Regular', ui-monospace, Menlo,
                 Consolas, 'Liberation Mono', monospace;
    font-size: 0.82em;
    background: var(--panel);
    color: var(--navy);
    padding: 0.1rem 0.35rem;
    border-radius: 4px;
    overflow-wrap: break-word;
  }

  .table-wrap {
    width: 100%;
    overflow-x: auto;
    -webkit-overflow-scrolling: touch;
    margin: 0.75rem 0;
    border: 1px solid var(--border);
    border-radius: var(--radius-md);
    background: var(--bg);
  }

  table {
    width: 100%;
    border-collapse: collapse;
    font-size: 0.855rem;
    margin: 0.75rem 0;
    background: var(--bg);
  }

  .table-wrap > table {
    margin: 0;
  }

  th {
    background: var(--panel);
    color: var(--navy);
    text-align: left;
    padding: 0.6rem 0.8rem;
    font-weight: 700;
    font-size: 0.73rem;
    text-transform: uppercase;
    letter-spacing: 0.045em;
    border-bottom: 2px solid var(--border-strong);
    white-space: nowrap;
  }

  td {
    border-bottom: 1px solid var(--border);
    padding: 0.55rem 0.8rem;
    vertical-align: top;
    line-height: 1.5;
  }

  tr:last-child td { border-bottom: none; }
  tr:nth-child(even) td { background: #fafbfd; }
  tr:hover td { background: #f1f5f9; }

  .kv-table td:first-child {
    width: 230px;
    color: var(--muted);
    font-weight: 600;
    white-space: nowrap;
  }

  pre {
    background: var(--panel);
    border: 1px solid var(--border);
    border-left: 3px solid var(--teal);
    border-radius: var(--radius-sm);
    padding: 0.95rem 1.15rem;
    font-size: 0.8rem;
    white-space: pre-wrap;
    overflow-wrap: anywhere;
    color: var(--text);
    margin: 0.75rem 0;
    font-family: 'JetBrains Mono', 'SFMono-Regular', ui-monospace, Menlo,
                 Consolas, 'Liberation Mono', monospace;
  }

  .prose-panel {
    background: var(--bg);
    border: 1px solid var(--border);
    border-left: 3px solid var(--teal);
    border-radius: var(--radius-sm);
    padding: 1.1rem 1.35rem;
    font-size: 0.92rem;
    line-height: 1.72;
    color: var(--text);
    white-space: pre-wrap;
    overflow-wrap: break-word;
    margin: 0;
  }

  a { color: var(--blue); text-decoration: underline; text-underline-offset: 2px; }
  a:hover { color: var(--navy); }

  figure {
    margin: 1.35rem 0;
    padding: 0.9rem;
    background: var(--bg);
    border: 1px solid var(--border);
    border-radius: var(--radius-md);
    text-align: center;
  }

  figure img {
    max-width: 100%;
    height: auto;
    border-radius: 4px;
    display: block;
    margin: 0 auto;
  }

  figcaption {
    color: var(--muted);
    font-size: 0.82rem;
    margin-top: 0.65rem;
    font-style: italic;
    line-height: 1.45;
  }

  /* ── Collapsible disclosures (Evidence & Provenance) ───────────────── */
  details {
    margin: 0.6rem 0;
  }

  details > summary {
    cursor: pointer;
    user-select: none;
    list-style: none;
  }

  details > summary::-webkit-details-marker {
    display: none;
  }

  .evidence-details {
    margin-top: 0.65rem;
    border: 1px solid var(--border);
    border-radius: var(--radius-sm);
    background: var(--bg-alt);
    padding: 0.45rem 0.75rem;
  }

  .evidence-details > summary {
    font-size: 0.83rem;
    font-weight: 600;
    color: var(--muted);
    display: flex;
    align-items: center;
    gap: 0.45rem;
  }

  .evidence-details > summary::before,
  .provenance-summary-title::before,
  .sub-drawer-title::before,
  .lockfile-drawer > summary::before {
    content: "\\25B8";
    display: inline-block;
    font-size: 0.78rem;
    color: var(--teal);
    transition: transform 0.15s ease;
    width: 0.85rem;
    text-align: center;
    flex-shrink: 0;
  }

  .evidence-details[open] > summary::before,
  .provenance-drawer[open] > summary .provenance-summary-title::before,
  .sub-drawer[open] > summary .sub-drawer-title::before,
  .lockfile-drawer[open] > summary::before {
    transform: rotate(90deg);
  }

  .evidence-details[open] > summary {
    margin-bottom: 0.5rem;
    color: var(--navy);
  }

  .provenance-drawer {
    background: var(--bg-alt);
    border: 1px solid var(--border);
    border-radius: var(--radius-md);
    margin: 0.75rem 0 0;
    overflow: hidden;
  }

  .provenance-summary {
    display: flex;
    flex-wrap: wrap;
    align-items: center;
    justify-content: space-between;
    gap: 0.6rem 1rem;
    padding: 0.95rem 1.25rem;
    background: var(--bg-alt);
    transition: background-color 0.15s ease;
  }

  .provenance-summary:hover {
    background: var(--panel);
  }

  .provenance-drawer[open] > .provenance-summary {
    border-bottom: 1px solid var(--border);
    background: var(--panel);
  }

  .provenance-summary-title {
    display: inline-flex;
    align-items: center;
    gap: 0.45rem;
    font-weight: 700;
    font-size: 0.92rem;
    color: var(--navy);
  }

  .provenance-summary-hint {
    font-weight: 400;
    font-size: 0.8rem;
    color: var(--dim);
    margin-left: 0.25rem;
  }

  .provenance-drawer[open] .provenance-summary-hint {
    display: none;
  }

  .provenance-chips {
    display: inline-flex;
    flex-wrap: wrap;
    align-items: center;
    gap: 0.35rem;
  }

  .provenance-body {
    padding: 1.2rem 1.35rem 1.35rem;
    background: var(--bg);
  }

  .sub-drawer {
    border: 1px solid var(--border);
    border-radius: var(--radius-sm);
    background: var(--bg-alt);
    margin: 0.75rem 0;
    overflow: hidden;
  }

  .sub-drawer > summary {
    display: flex;
    flex-wrap: wrap;
    align-items: center;
    justify-content: space-between;
    gap: 0.5rem;
    padding: 0.6rem 0.9rem;
    font-size: 0.86rem;
    font-weight: 650;
    color: var(--navy);
  }

  .sub-drawer > summary:hover {
    background: var(--panel);
  }

  .sub-drawer[open] > summary {
    border-bottom: 1px solid var(--border);
    background: var(--panel);
  }

  .sub-drawer-title {
    display: inline-flex;
    align-items: center;
    gap: 0.4rem;
  }

  .sub-drawer-body {
    padding: 0.75rem 0.9rem;
    background: var(--bg);
  }

  .lockfile-drawer {
    border: 1px solid var(--border);
    border-radius: var(--radius-sm);
    background: var(--bg-alt);
    padding: 0.35rem 0.7rem;
    margin: 0.4rem 0;
  }

  .lockfile-drawer > summary {
    font-family: 'JetBrains Mono', 'SFMono-Regular', ui-monospace, Menlo,
                 Consolas, monospace;
    font-size: 0.8rem;
    color: var(--muted);
  }

  .lockfile-drawer > pre {
    max-height: 280px;
    overflow-y: auto;
    margin-top: 0.5rem;
  }

  /* ── Speculative quarantine banner ─────────────────────────────────── */
  .speculative-card {
    background: #fffdf7;
    border: 1px solid #fde68a;
    border-left: 4px solid var(--amber);
    border-radius: var(--radius-md);
    padding: 1.25rem 1.5rem;
    margin: 0.85rem 0;
  }

  footer {
    margin-top: 3rem;
    padding-top: 1.35rem;
    border-top: 1px solid var(--border);
    color: var(--dim);
    font-size: 0.8rem;
    text-align: center;
    line-height: 1.6;
  }

  @media (max-width: 720px) {
    body { padding: 0.75rem 0.5rem 2rem; }
    .report-shell { padding: 1.35rem 1.1rem; border-radius: var(--radius-md); }
    .kv-table td:first-child { width: auto; white-space: normal; }
  }

  @media print {
    body { background: #ffffff; padding: 0; font-size: 10.5pt; }
    .report-shell {
      max-width: none;
      border: none;
      border-top: 3px solid var(--teal);
      border-radius: 0;
      box-shadow: none;
      padding: 0.5rem 0;
    }
    .report-nav { display: none; }
    h2 { page-break-after: avoid; break-after: avoid; margin-top: 1.6rem; }
    .card, .modality-card, .question-card, figure {
      break-inside: avoid;
      box-shadow: none;
    }
    .table-wrap { overflow: visible; border: 1px solid #cbd5e1; }
    footer { margin-top: 1.75rem; }
  }
"""
