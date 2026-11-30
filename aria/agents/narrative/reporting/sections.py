"""HTML sections, plots, tables, and artifact staging."""

from __future__ import annotations

import math

from aria.agents.narrative.reporting._base import *
from aria.utils.bulk_qc_contract import sample_qc_failed, sample_qc_size_ratio


def _finite_num(value) -> float | None:
    """Return finite float for non-bool numeric values, else None."""
    if value is None or isinstance(value, bool):
        return None
    try:
        num = float(value)
    except (TypeError, ValueError):
        return None
    return num if math.isfinite(num) else None


class ReportSectionsMixin:
    def _build_qc_section(self, grouped: dict,
                           agent_results: dict = None,
                           exp_ctx: dict = None) -> str:
        high  = len(grouped["high"])
        med   = len(grouped["medium"])
        low   = len(grouped["low"])
        ins   = len(grouped["insufficient"])
        total = high + med + low + ins

        # Build per-modality QC rows from agent_results
        qc_rows = ""
        if agent_results:
            rows = []

            # Bulk RNA
            bulk = agent_results.get("bulk_rna_agent") or {}
            if bulk.get("status") == "done":
                sqc = ((bulk.get("findings") or {}).get("sample_qc")) or {}
                n   = sqc.get("n_samples", "?")
                ratio_f = sample_qc_size_ratio(sqc)
                if sample_qc_failed(sqc):
                    ratio_err_str = (
                        f" · library-size range {ratio_f:.1f}×"
                        if ratio_f is not None
                        else " · library-size range not available"
                    )
                    err_txt = _html.escape(str(sqc.get("error") or "sample QC failed")[:120])
                    rows.append(
                        f"<tr><td>Bulk RNA-seq</td>"
                        f"<td>{_html.escape(str(n))} samples{ratio_err_str} · "
                        f"<span style='color:var(--red)'>sample QC failed ({err_txt}); "
                        f"outlier screening not available</span></td></tr>"
                    )
                else:
                    out = sqc.get("candidate_outliers", sqc.get("outliers", [])) or []
                    sens_out = sqc.get("sensitivity_outliers_removed", []) or []
                    ratio_str = (f" · library-size range {ratio_f:.1f}×"
                                 if ratio_f is not None else "")
                    out_str = (f" · <span style='color:var(--amber)'>"
                               f"{len(out)} outlier(s) flagged; "
                               f"{len(sens_out)} removed in sensitivity</span>"
                               if out else " · no outliers flagged")
                    rows.append(
                        f"<tr><td>Bulk RNA-seq</td>"
                        f"<td>{_html.escape(str(n))} samples{ratio_str}{out_str}</td></tr>"
                    )

            # scRNA
            sc = agent_results.get("scrna_agent") or {}
            if sc.get("status") == "done":
                from aria.agents import _narrative_scrna as _ns
                sc_f = _ns.unwrap_scrna_findings(sc)
                qc   = sc_f.get("qc", {}) or {}
                n_b  = qc.get("n_cells_before", "?")
                n_a  = qc.get("n_cells_after", "?")
                pct_f = _finite_num(qc.get("pct_removed"))
                pct_str = (f" · {pct_f:.1f}% removed"
                           if pct_f is not None else "")
                rows.append(
                    f"<tr><td>scRNA-seq</td>"
                    f"<td>{_html.escape(str(n_b))} → {_html.escape(str(n_a))} cells{pct_str}</td></tr>"
                )

            # Chromatin
            chrom = agent_results.get("chromatin_agent") or {}
            if chrom.get("status") == "done":
                chrom_f = chrom.get("findings", {}) or {}
                for assay in ("scATAC", "bulk_ATAC", "ChIP", "CUT_AND_RUN", "CUT_AND_TAG"):
                    af    = ((chrom_f.get(assay) or {}).get("findings")) or {}
                    peaks = af.get("peaks", {}) or {}
                    n_peaks_f = _finite_num(peaks.get("n_peaks"))
                    if n_peaks_f is not None:
                        frip_f = _finite_num(peaks.get("frip"))
                        frip_str = (f"{frip_f:.2f}"
                                    if frip_f is not None else "?")
                        tss_f = _finite_num(peaks.get("tss_enrichment"))
                        if tss_f is None:
                            af_qc = af.get("qc") if isinstance(af.get("qc"), dict) else {}
                            tss_f = _finite_num(af_qc.get("tss_enrichment"))
                        tss_str = (f" · TSS enrichment {tss_f:.1f}"
                                   if tss_f is not None else "")
                        rows.append(
                            f"<tr><td>{assay}</td>"
                            f"<td>{int(n_peaks_f):,} peaks · "
                            f"FRiP={frip_str}{tss_str}</td></tr>"
                        )

            # HiC
            hic = agent_results.get("genome_arch_agent") or {}
            if hic.get("status") == "done":
                hic_f = hic.get("findings", {}) or {}
                bal   = hic_f.get("balancing") or hic_f.get("qc") or {}
                if isinstance(bal, dict) and bal.get("status"):
                    rows.append(
                        f"<tr><td>Hi-C</td>"
                        f"<td>ICE balancing: {_html.escape(str(bal.get('status', 'done')))}</td></tr>"
                    )

            # Paired Multiome (RNA + ATAC)
            integ = agent_results.get("integration_agent") or {}
            if integ.get("status") == "done":
                int_f = integ.get("findings", {}) or {}
                pqc = int_f.get("paired_qc") or {}
                if isinstance(pqc, dict) and pqc.get("status") == "success":
                    nb = pqc.get("n_cells_before", "?")
                    na = pqc.get("n_cells_after", "?")
                    pr_f = _finite_num(pqc.get("pct_removed"))
                    pr_str = (
                        f" · {pr_f:.2f}% removed"
                        if pr_f is not None else ""
                    )
                    wnn_d = int_f.get("wnn") or {}
                    guard_str = (
                        f" · WNN guardrail: {_html.escape(str(wnn_d.get('guardrail_status')))}"
                        if isinstance(wnn_d, dict) and wnn_d.get("guardrail_status")
                        else ""
                    )
                    rows.append(
                        f"<tr><td>Paired Multiome (RNA + ATAC)</td>"
                        f"<td>{_html.escape(str(nb))} → {_html.escape(str(na))} "
                        f"shared cells{pr_str}{guard_str}</td></tr>"
                    )

            # Non-same-cell cross-modal concordance (RNA × ATAC, ADR-080)
            from aria.agents.narrative.run_ledger import (
                cross_modal_findings as _cm_findings,
                cross_modal_status as _cm_status,
            )
            cm_f = _cm_findings(agent_results)
            if _cm_status(cm_f)[0] == "ran":
                n_mc = cm_f.get("n_matched_contrasts")
                if not isinstance(n_mc, int) or isinstance(n_mc, bool):
                    n_mc = len(cm_f.get("matched_contrasts") or [])
                n_conc = 0
                for mc in cm_f.get("matched_contrasts") or []:
                    dd = mc.get("de_da_summary") if isinstance(mc, dict) else None
                    if not isinstance(dd, dict):
                        continue
                    n_conc_f = _finite_num(dd.get("n_concordant_total"))
                    if n_conc_f is not None:
                        n_conc += int(n_conc_f)
                parts = [
                    f"{_html.escape(str(n_mc))} matched contrast(s)",
                    f"{n_conc} concordant DE×DA pair(s)",
                ]
                sml = cm_f.get("sample_matched_links") or {}
                if isinstance(sml, dict) and sml.get("ran") is True:
                    parts.append(
                        f"{_html.escape(str(sml.get('n_shared_samples', '?')))} "
                        f"matched sample(s)"
                    )
                rows.append(
                    "<tr><td>Cross-Modal Concordance (RNA × ATAC)</td>"
                    f"<td>{' · '.join(parts)}</td></tr>"
                )

            if rows:
                qc_rows = f"""
<div class="table-wrap" style="margin-top:1rem">
<table>
  <tr><th>Modality</th><th>QC outcome</th></tr>
  {''.join(rows)}
</table>
</div>"""

        # Audit findings panel (v4.1)
        audit_html = ""
        audit_findings = (exp_ctx or {}).get("audit_findings", [])
        if audit_findings:
            rows_html = []
            for f in audit_findings:
                sev   = f.get("severity", "warning")
                color = "var(--red)" if sev == "blocking" else "var(--amber)"
                label = "BLOCKING" if sev == "blocking" else "WARNING"
                chk_raw = f.get("check")
                chk = _html.escape(
                    str("" if chk_raw is None else chk_raw).replace("_", " ").title()
                )
                msg_raw = f.get("message")
                msg = _html.escape(str("" if msg_raw is None else msg_raw))
                rec_raw = f.get("recommendation")
                rec = _html.escape(str("" if rec_raw is None else rec_raw))
                rows_html.append(
                    f"<tr>"
                    f"<td style='color:{color};font-weight:600;white-space:nowrap'>{label}</td>"
                    f"<td>{chk}</td>"
                    f"<td>{msg}<br><em style='color:var(--muted);font-size:0.84em'>"
                    f"Recommendation: {rec}</em></td>"
                    f"</tr>"
                )
            audit_html = f"""
<h3 style="margin-top:1.25rem;color:var(--red)">Pre-analysis Quality Audit</h3>
<div class="table-wrap">
<table>
  <tr><th>Severity</th><th>Check</th><th>Detail</th></tr>
  {''.join(rows_html)}
</table>
</div>"""

        if total == 0 and not qc_rows and not audit_html:
            return '<div class="card"><p>No QC data available.</p></div>'

        return f"""
<div class="card">
  <div class="qc-kpi-grid">
    <div class="qc-kpi"><span class="badge high">HIGH</span><span class="qc-kpi-value">{high}</span></div>
    <div class="qc-kpi"><span class="badge medium">MEDIUM</span><span class="qc-kpi-value">{med}</span></div>
    <div class="qc-kpi"><span class="badge low">LOW</span><span class="qc-kpi-value">{low}</span></div>
    <div class="qc-kpi"><span class="badge insuff">INSUFFICIENT</span><span class="qc-kpi-value">{ins}</span></div>
  </div>
  <p class="section-intro" style="margin-bottom:0.25rem">
    {total} findings across all modalities. LOW and INSUFFICIENT findings
    require validation before inclusion in publications.
  </p>
  {qc_rows}
  {audit_html}
</div>"""

    def _build_findings_section(self, sections: dict,
                                  agent_results: dict = None,
                                  narrative_blocks: list | None = None,
                                  report_dir: Path | None = None) -> str:
        """Build findings exclusively from precompiled narrative blocks."""
        if not narrative_blocks:
            return (
                '<div class="card"><p>No governed narrative claims were '
                'published. Raw MessageBus and legacy section text remain '
                'operational audit data.</p></div>'
            )
        parts = []
        block_groups = {}
        if narrative_blocks:
            from aria.agents.narrative.render_blocks import (
                group_blocks_by_prefix,
                render_blocks,
            )
            block_groups = group_blocks_by_prefix(narrative_blocks)
        section_labels = {
            "bulk_rna":    ("Bulk RNA-seq", "var(--green)"),
            "scrna":       ("Single-cell RNA-seq", "var(--green)"),
            "rna":         ("RNA-seq", "var(--green)"),
            "chromatin":   ("Chromatin", "var(--teal)"),
            "hic":         ("3D Genome", "var(--violet)"),
            "multiome":    ("Multi-Omics Integration (Paired RNA + ATAC)", "var(--indigo)"),
            "integration": ("Integrated Biological Discussion", "var(--indigo)"),
            "synthesis":   ("Integrated Interpretation", "var(--navy)"),
        }
        section_prefix = {
            "bulk_rna": "bulk",
            "scrna": "scrna",
            # BiologicalSynthesisAgent blocks carry the "integration." id prefix.
            "integration": "integration",
        }
        staged_tables = getattr(self, "_staged_table_map", None)
        rendered_prefixes: set[str] = set()
        for key, (label, color) in section_labels.items():
            # Most sections share their key with the block-id prefix
            # (chromatin/hic/synthesis/rna); only bulk_rna/scrna/integration
            # remap. Defaulting to the key itself lets chromatin blocks
            # ("chromatin.*") render in the Chromatin section (v4.6 step 6).
            prefix = section_prefix.get(key, key)
            rendered_prefixes.add(prefix)
            blocks = block_groups.get(prefix, [])
            if not blocks:
                continue

            plot_html = render_blocks(
                blocks,
                report_dir=report_dir,
                strict=False,
                staged_tables=staged_tables,
            )

            parts.append(f"""
<div class="modality-card" style="--modality-accent:{color}">
  <h3 style="color:{color}">{label}</h3>
  {plot_html}
</div>""")
        # Render any surviving compiled non-executive-summary blocks whose id
        # prefix is not in section_labels so HTML Findings never silently drops
        # a published claim.
        extra_blocks = [
            b
            for prefix, grp in block_groups.items()
            if prefix not in rendered_prefixes and prefix != "executive_summary"
            for b in grp
            if getattr(b, "id", None) != "executive_summary"
            and (getattr(b, "metadata", {}) or {}).get("render_surface") != "executive_summary"
        ]
        if extra_blocks:
            extra_html = render_blocks(
                extra_blocks,
                report_dir=report_dir,
                strict=False,
                staged_tables=staged_tables,
            )
            parts.append(f"""
<div class="modality-card" style="--modality-accent:var(--navy)">
  <h3 style="color:var(--navy)">Additional Governed Findings</h3>
  {extra_html}
</div>""")
        return "\n".join(parts) if parts else \
               ('<div class="card"><p>No governed narrative claims were '
                'published.</p></div>')

    @staticmethod
    def _public_conflict_notice(agent_results: dict) -> str:
        """Code-authored conflict notice; never republishes bus/result prose."""
        active = [
            name for name in (
                "bulk_rna_agent", "scrna_agent", "chromatin_agent",
                "genome_arch_agent", "integration_agent",
            )
            if ((agent_results or {}).get(name) or {}).get("status") == "done"
        ]
        from aria.agents.narrative.run_ledger import cross_modal_concordance_ran
        if cross_modal_concordance_ran(agent_results):
            active.append("cross_modal_concordance")
        if (
            "integration_agent" not in active
            and "cross_modal_concordance" not in active
            and len(active) <= 1
        ):
            return (
                "Cross-modal conflict analysis: not applicable; "
                "single-modality report."
            )
        return (
            "Cross-modal conflicts and limitations are published only inside "
            "governed narrative blocks above. Raw MessageBus text remains an "
            "operational audit record and is not promoted to a report claim."
        )


    def _build_methodology_table(self, bulk_result: dict) -> str:
        """
        Render the methodology decisions table.

        Each row documents a pipeline step: what input data was used,
        what normalization was applied, what gene filter, and why.
        This lets reviewers audit the analysis without reading the code.
        """
        findings = bulk_result.get("findings", {})
        methodology = findings.get("methodology", {})
        decisions = methodology.get("decisions", [])
        if not decisions:
            return ""

        rows = []
        for d in decisions:
            rows.append(
                f'<tr>'
                f'<td style="color:var(--navy);font-weight:600">{_html.escape(str(d.get("step", "")))}</td>'
                f'<td>{_html.escape(str(d.get("input", "")))}</td>'
                f'<td>{_html.escape(str(d.get("normalization", "")))}</td>'
                f'<td style="color:var(--muted);font-size:0.9em">{_html.escape(str(d.get("gene_filter", "")))}</td>'
                f'<td style="color:var(--muted);font-size:0.88em;font-style:italic">'
                f'{_html.escape(str(d.get("justification", "")))}</td>'
                f'</tr>'
            )

        return f"""
<details style="margin-top:1.5rem">
  <summary style="cursor:pointer;color:var(--navy);font-weight:600;
                   padding:0.6rem 0;border-bottom:1px solid var(--border)">
    Methods &amp; Decisions (click to expand)
  </summary>
  <div style="margin-top:0.8rem;overflow-x:auto">
    <table style="width:100%;border-collapse:collapse;font-size:0.9em">
      <thead>
        <tr style="border-bottom:2px solid var(--border);color:var(--navy)">
          <th style="text-align:left;padding:0.4rem;width:22%">Step</th>
          <th style="text-align:left;padding:0.4rem;width:15%">Input</th>
          <th style="text-align:left;padding:0.4rem;width:18%">Normalization</th>
          <th style="text-align:left;padding:0.4rem;width:15%">Gene filter</th>
          <th style="text-align:left;padding:0.4rem;width:30%">Justification</th>
        </tr>
      </thead>
      <tbody>
        {''.join(f'<tr style="border-bottom:1px solid var(--border)">{row.replace("<tr>", "").replace("</tr>", "")}</tr>' for row in rows)}
      </tbody>
    </table>
    <p style="font-size:0.82em;color:var(--muted);margin-top:0.6rem;font-style:italic">
      All methodology choices are explicit and auditable.
      Raw counts, VST matrix, and TPM are all exported as supplementary TSV
      tables for downstream analysis.
    </p>
  </div>
</details>
"""

    def _build_bulk_rna_plots(self, bulk_result: dict) -> str:
        """
        Embed all bulk RNA visualizations in the HTML report:
          - Sample PCA (shared across contrasts)
          - Per contrast: volcano, heatmap, ORA dotplots (per database),
            GSEA running sums, GSEA top table
          - Links to supplementary TSV tables in tables/
        """
        findings  = bulk_result.get("findings", {})
        contrasts = findings.get("contrasts", [])
        sqc       = findings.get("sample_qc", {})

        import base64
        from pathlib import Path

        def _embed(path: str) -> str:
            """Inline a file as a data URI (auto-detect SVG/PNG)."""
            try:
                p = Path(path)
                if not p.exists():
                    return ""
                data = p.read_bytes()
                b64  = base64.b64encode(data).decode("ascii")
                if p.suffix.lower() == ".svg":
                    return f"data:image/svg+xml;base64,{b64}"
                if p.suffix.lower() == ".png":
                    return f"data:image/png;base64,{b64}"
                if p.suffix.lower() in (".jpg", ".jpeg"):
                    return f"data:image/jpeg;base64,{b64}"
                return ""
            except Exception as exc:  # aria: allow-broad-except cosmetic inline image read failure
                log.warning("Could not embed bulk RNA image %s: %s", path, exc)
                return ""

        def _figure(src: str, caption: str, alt: str = "") -> str:
            if not src:
                return ""
            safe_alt = _html.escape(str(alt or caption))
            safe_cap = _html.escape(str(caption))
            return (
                f'<figure style="margin:1.2rem 0;text-align:center">'
                f'<img src="{src}" alt="{safe_alt}" '
                f'style="max-width:100%;height:auto;border-radius:6px;'
                f'background:var(--bg-alt);border:1px solid var(--border)">'
                f'<figcaption style="color:var(--muted);font-size:0.82rem;'
                f'margin-top:0.4rem;font-style:italic">{safe_cap}</figcaption>'
                f'</figure>'
            )

        html_parts = []

        # ── Shared PCA + MDS (top of bulk section) ─────────────────────
        # Both are VST-based with protein_coding-filtered variable genes (v3.8)
        n_genes_dr     = sqc.get("n_genes_dr", 0)
        n_pc           = sqc.get("n_protein_coding", 0)
        dr_basis       = (f"VST, top {n_genes_dr:,} variable protein_coding genes"
                          if n_pc > 0 else
                          f"VST, top {n_genes_dr:,} most-variable genes")

        pca_path = sqc.get("pca_plot")
        if pca_path:
            src = _embed(pca_path)
            if src:
                html_parts.append(_figure(
                    src,
                    f"Sample PCA — {dr_basis}. "
                    f"Variance-stabilized counts (homoscedastic, library-size corrected).",
                    "Sample PCA",
                ))

        mds_path = sqc.get("mds_plot")
        if mds_path:
            src = _embed(mds_path)
            if src:
                html_parts.append(_figure(
                    src,
                    f"Sample MDS — {dr_basis}, Euclidean distance. "
                    f"Non-linear sample-to-sample distances; complements linear PCA.",
                    "Sample MDS",
                ))

        # ── Methods & Decisions table (v3.8) ─────────────────────────
        # Explicit record of every methodology choice. Collapsible to keep
        # the report focused on results but auditable on demand.
        methods_html = self._build_methodology_table(bulk_result)
        if methods_html:
            html_parts.append(methods_html)

        # ── Per contrast section ─────────────────────────────────────
        for c in contrasts:
            if c.get("status") != "success":
                continue
            cname  = c.get("name", "contrast")
            plots  = c.get("plots", {})

            html_parts.append(
                f'<h4 style="color:var(--navy);margin-top:1.5rem;'
                f'border-bottom:2px solid var(--navy);padding-bottom:0.3rem">'
                f'{_html.escape(str(cname))}</h4>'
            )

            # Volcano (existing)
            src = _embed(plots.get("volcano", ""))
            if src:
                html_parts.append(_figure(src,
                    f"Volcano plot — {cname}. "
                    f"Red: significant DE genes (padj<0.05 & |log2FC| above threshold).",
                    f"Volcano {cname}"))

            # Heatmap by padj (most significant, NEW v3.8)
            src = _embed(plots.get("heatmap_padj", plots.get("heatmap", "")))
            if src:
                html_parts.append(_figure(src,
                    f"Heatmap of top 50 DE genes by padj — {cname}. "
                    f"Input: VST-transformed counts, row z-scored. "
                    f"Rows: HGNC symbols when available.",
                    f"Heatmap padj {cname}"))

            # Heatmap by |log2FC| (largest effect sizes, NEW v3.8)
            src = _embed(plots.get("heatmap_lfc", ""))
            if src:
                html_parts.append(_figure(src,
                    f"Heatmap of top 50 DE genes by |log2FC| — {cname}. "
                    f"Complementary view: largest effect sizes (may differ from padj-ranked).",
                    f"Heatmap lfc {cname}"))

            # ORA dotplots (per database)
            ora = plots.get("ora_dotplots", {}) or {}
            for db, dot_path in ora.items():
                src = _embed(dot_path)
                if src:
                    html_parts.append(_figure(src,
                        f"ORA dotplot ({db}) — top 15 enriched terms. "
                        f"X: log₂(Odds Ratio); color: −log₁₀(FDR); "
                        f"size: gene count.",
                        f"ORA {db} {cname}"))

            # GSEA running sum plots (top 3)
            gsea_runs = plots.get("gsea_running_sums", []) or []
            for i, gpath in enumerate(gsea_runs):
                src = _embed(gpath)
                if src:
                    html_parts.append(_figure(src,
                        f"GSEA running sum #{i+1} (ranked by log₂FC) — {cname}.",
                        f"GSEA running sum {i+1} {cname}"))

            # GSEA top table summary
            tt = _embed(plots.get("gsea_top_table", ""))
            if tt:
                html_parts.append(_figure(tt,
                    f"GSEA top 15 enriched gene sets — {cname}. "
                    f"Sorted by FDR; shows NES distribution.",
                    f"GSEA top table {cname}"))

            # Supplementary table links (relative paths within report dir)
            tables = plots.get("tables", {}) or {}
            de_tsv = tables.get("de_genes")
            pw_tsv = tables.get("pathways")
            slug = str(cname).replace(" ", "_").replace("/", "_")
            link_parts = []
            if de_tsv:
                de_p = Path(de_tsv)
                prefix = de_p.parent.parent.name if de_p.parent.name == "tables" else slug
                rel = f"tables/{prefix}_{de_p.name}"
                link_parts.append(
                    f'<a href="{_html.escape(rel)}" style="color:var(--blue);'
                    f'text-decoration:underline">DE genes (TSV)</a>'
                )
            if pw_tsv:
                pw_p = Path(pw_tsv)
                prefix = pw_p.parent.parent.name if pw_p.parent.name == "tables" else slug
                rel = f"tables/{prefix}_{pw_p.name}"
                link_parts.append(
                    f'<a href="{_html.escape(rel)}" style="color:var(--blue);'
                    f'text-decoration:underline">Pathways (TSV)</a>'
                )
            if link_parts:
                html_parts.append(
                    f'<p style="text-align:center;font-size:0.85rem;'
                    f'color:var(--muted);margin:0.5rem 0">'
                    f'Supplementary tables: ' + " &middot; ".join(link_parts)
                    + '</p>'
                )

        return "\n".join(html_parts)

    def _stage_artifacts(self, agent_results: dict, report_dir: Path):
        """
        Copy figures and tables from contrast working dirs into the
        report directory tree, so the report folder is self-contained.

        Source layout:
          <output_dir>/<contrast_slug>/figures/*.svg|*.png
          <output_dir>/<contrast_slug>/tables/*.tsv

        Destination layout:
          report_dir/figures/<contrast_slug>/*.svg|*.png
          report_dir/tables/<contrast_slug>_*.tsv
        """
        import shutil

        self._staged_table_map: dict[str, str] = {}
        tables_dir = report_dir / "tables"

        from aria.agents.narrative.protocols import record_figure_error

        bulk = agent_results.get("bulk_rna_agent", {})
        bulk_findings = bulk.get("findings") if isinstance(bulk, dict) else None

        def _stage_table_file(src_path: Path, dst_name: str) -> None:
            if not src_path.is_file():
                return
            tables_dir.mkdir(parents=True, exist_ok=True)
            dst_path = tables_dir / dst_name
            try:
                if not dst_path.exists() or src_path.resolve() != dst_path.resolve():
                    shutil.copy2(src_path, dst_path)
                rel = f"tables/{dst_name}"
                self._staged_table_map[str(src_path)] = rel
                try:
                    self._staged_table_map[str(src_path.resolve())] = rel
                except OSError:
                    pass
            except Exception as e:  # aria: allow-broad-except record table staging error for W-WARN
                log.warning(f"Stage table {src_path.name}: {e}")
                record_figure_error(bulk_findings, f"stage_table_{src_path.name}", e)

        contrasts = []
        if bulk and bulk.get("status") == "done":
            contrasts = bulk.get("findings", {}).get("contrasts", [])
        for c in contrasts:
            if c.get("status") != "success":
                continue

            contrast_dir = c.get("contrast_dir")
            raw_slug = (
                Path(contrast_dir).name
                if contrast_dir
                else str(c.get("name") or "contrast").replace(" ", "_").replace("/", "_")
            )
            slug = re.sub(r"[^A-Za-z0-9_.-]+", "_", raw_slug).strip("_") or "contrast"

            if contrast_dir:
                # Stage figures: report_dir/figures/<slug>/
                src_fig = Path(contrast_dir) / "figures"
                if src_fig.exists():
                    dst_fig = report_dir / "figures" / slug
                    dst_fig.mkdir(parents=True, exist_ok=True)
                    for f in src_fig.iterdir():
                        if f.is_file():
                            try:
                                shutil.copy2(f, dst_fig / f.name)
                            except Exception as e:  # aria: allow-broad-except record contrast figure staging error for W-WARN
                                log.warning(f"Stage figure {f.name}: {e}")
                                record_figure_error(bulk_findings, f"stage_figure_{f.name}", e)

                # Stage tables: report_dir/tables/<slug>_*.tsv
                src_tbl = Path(contrast_dir) / "tables"
                if src_tbl.exists():
                    for f in src_tbl.iterdir():
                        if f.is_file():
                            _stage_table_file(f, f"{slug}_{f.name}")

            # Also stage explicit table references (plots.tables, gsea_table,
            # full_results_csv) even when they sit outside contrast_dir/tables/.
            plots = c.get("plots") or {}
            if isinstance(plots, dict):
                for _tkey, tpath in (plots.get("tables") or {}).items():
                    if isinstance(tpath, str) and tpath:
                        p = Path(tpath)
                        _stage_table_file(p, f"{slug}_{p.name}")
                gsea_tbl = plots.get("gsea_table")
                if isinstance(gsea_tbl, str) and gsea_tbl:
                    p = Path(gsea_tbl)
                    _stage_table_file(p, f"{slug}_{p.name}")
            full_csv = c.get("full_results_csv")
            if isinstance(full_csv, str) and full_csv:
                p = Path(full_csv)
                _stage_table_file(p, f"{slug}_{p.name}")

        # Also stage shared figures + tables at report_dir level (v3.8)
        import shutil as _sh
        sqc = ((bulk.get("findings") or {}).get("sample_qc")) or {} if bulk else {}

        # PCA (preserve real file extension — do not label .png as .svg)
        pca = sqc.get("pca_plot")
        if pca and Path(pca).exists():
            try:
                pca_ext = Path(pca).suffix.lower() or ".svg"
                _sh.copy2(pca, report_dir / "figures" / f"pca_all_samples{pca_ext}")
            except Exception as e:  # aria: allow-broad-except record PCA staging error for W-WARN
                log.warning(f"Stage PCA: {e}")
                record_figure_error(bulk_findings, "stage_pca", e)

        # MDS (preserve real file extension — do not label .png as .svg)
        mds = sqc.get("mds_plot")
        if mds and Path(mds).exists():
            try:
                mds_ext = Path(mds).suffix.lower() or ".svg"
                _sh.copy2(mds, report_dir / "figures" / f"mds_all_samples{mds_ext}")
            except Exception as e:  # aria: allow-broad-except record MDS staging error for W-WARN
                log.warning(f"Stage MDS: {e}")
                record_figure_error(bulk_findings, "stage_mds", e)

        # Individual PCA + MDS SVGs if they were saved separately
        for fname in ("pca.svg", "mds.svg", "pca_mds.svg"):
            for c in contrasts:
                cdir = c.get("contrast_dir")
                if cdir:
                    candidate = Path(cdir).parent / fname
                    if candidate.exists():
                        try:
                            _sh.copy2(candidate,
                                       report_dir / "figures" / fname)
                        except Exception as e:  # aria: allow-broad-except record supplemental SVG staging error for W-WARN
                            log.warning(f"Stage {fname}: {e}")
                            record_figure_error(bulk_findings, f"stage_{fname}", e)
                        break

        # TPM supplementary table (new v3.8)
        # rna_bulk_de writes it into the output_dir (parent of contrast_dirs)
        for c in contrasts:
            cdir = c.get("contrast_dir")
            if cdir:
                tpm_src = Path(cdir).parent / "counts_tpm.tsv"
                if tpm_src.exists():
                    try:
                        _sh.copy2(tpm_src,
                                   report_dir / "tables" / "counts_tpm.tsv")
                    except Exception as e:  # aria: allow-broad-except record TPM table staging error for W-WARN
                        log.warning(f"Stage TPM: {e}")
                        record_figure_error(bulk_findings, "stage_tpm", e)
                    break

        # scRNA reports usually carry rich result dictionaries rather than
        # contrast_dir/tables folders. Export those dictionaries here.
        sc = (agent_results or {}).get("scrna_agent") or \
             (agent_results or {}).get("rna_agent") or {}
        if sc.get("status") == "done":
            sc_findings = None
            try:
                from aria.agents import _narrative_scrna
                sc_findings = _narrative_scrna.unwrap_scrna_findings(sc)
                _narrative_scrna.export_supplementary_tables(
                    sc_findings,
                    report_dir / "tables",
                )
            except Exception as e:  # aria: allow-broad-except record scRNA table staging error for W-WARN
                log.warning(f"Stage scRNA supplementary tables: {e}",
                            exc_info=True)
                record_figure_error(
                    sc_findings if isinstance(sc_findings, dict) else sc.get("findings"),
                    "stage_scrna_tables",
                    e,
                )

        # Paired multiome integration CSV tables (MOFA loadings, peak2gene, eRegulons).
        integ = (agent_results or {}).get("integration_agent") or {}
        if integ.get("status") == "done":
            int_findings = None
            try:
                from aria.agents import _narrative_integration
                from aria.agents.narrative.narrators.integration import (
                    unwrap_integration_findings,
                )
                int_findings = unwrap_integration_findings(integ)
                _narrative_integration.stage_integration_tables(
                    int_findings,
                    report_dir / "tables",
                )
            except Exception as e:  # aria: allow-broad-except record integration table staging error for W-WARN
                log.warning(f"Stage integration supplementary tables: {e}",
                            exc_info=True)
                record_figure_error(
                    int_findings if isinstance(int_findings, dict) else integ.get("findings"),
                    "stage_integration_tables",
                    e,
                )

        # Non-same-cell cross-modal concordance tables + starburst (ADR-080).
        self._stage_cross_modal_artifacts(agent_results, report_dir)
        # 3D genome (Hi-C / Micro-C) tables + PNG/SVG figures (ADR-082).
        self._stage_hic_artifacts(agent_results, report_dir)

    @staticmethod
    def _stage_hic_artifacts(agent_results: dict, report_dir: Path):
        """Copy Hi-C supplementary tables and PNG/SVG figures into the report."""
        import shutil
        from aria.agents.narrative.protocols import record_figure_error

        hic = (agent_results or {}).get("genome_arch_agent") or {}
        if not isinstance(hic, dict) or hic.get("status") not in ("done", "success"):
            return
        try:
            from aria.agents.narrative.narrators.hic import HiCNarrator
            narrator = HiCNarrator()
            for tbl in narrator.tables("genome_arch_agent", hic, report_dir):
                src = Path(str(tbl.get("path") or ""))
                if src.is_file():
                    (report_dir / "tables").mkdir(parents=True, exist_ok=True)
                    shutil.copy2(src, report_dir / "tables" / src.name)
            for fig in narrator.figures("genome_arch_agent", hic, report_dir):
                for key in ("path", "svg_path"):
                    raw = fig.get(key)
                    if isinstance(raw, str) and raw and Path(raw).is_file():
                        src = Path(raw)
                        (report_dir / "figures").mkdir(parents=True, exist_ok=True)
                        shutil.copy2(src, report_dir / "figures" / src.name)
        except Exception as e:  # aria: allow-broad-except record Hi-C artifact staging error for W-WARN
            log.warning(f"Stage Hi-C supplementary artifacts: {e}")
            record_figure_error(hic.get("findings"), "stage_hic_artifacts", e)

    @staticmethod
    def _stage_cross_modal_artifacts(agent_results: dict, report_dir: Path):
        """Copy ``cross_modal_*`` CSVs and the starburst figure into the report.

        Only files that exist are copied (never fabricated); filenames are kept
        so the report tree mirrors the engine outputs (``tables/cross_modal_*.csv``,
        ``figures/cross_modal_starburst.{png,svg}``).
        """
        import shutil
        from aria.agents.narrative.protocols import record_figure_error

        from aria.agents.narrative.run_ledger import cross_modal_findings
        cm = cross_modal_findings(agent_results)
        if not cm:
            return
        staged = []
        tables = cm.get("tables") or {}
        if isinstance(tables, dict):
            for key in ("de_da_concordance_csv", "tf_triangulation_csv",
                        "shared_pathways_csv", "sample_matched_links_csv"):
                src = tables.get(key)
                if isinstance(src, str) and src and Path(src).is_file():
                    staged.append((Path(src), Path(report_dir) / "tables"))
        for fig_key in ("figures", "figures_svg"):
            figs = cm.get(fig_key) or {}
            src = figs.get("cross_modal_starburst") if isinstance(figs, dict) else None
            if isinstance(src, str) and src and Path(src).is_file():
                staged.append((Path(src), Path(report_dir) / "figures"))
        for src, dst_dir in staged:
            try:
                dst_dir.mkdir(parents=True, exist_ok=True)
                shutil.copy2(src, dst_dir / src.name)
            except Exception as e:  # aria: allow-broad-except record cross-modal artifact staging error for W-WARN
                log.warning(f"Stage cross-modal artifact {src.name}: {e}")
                record_figure_error(cm, f"stage_cross_modal_{src.name}", e)


    def _build_findings_table(self, grouped: dict) -> str:
        import html as _html
        rows = []
        conf_order = [
            ("high", "HIGH", "high"),
            ("medium", "MEDIUM", "medium"),
            ("low", "LOW", "low"),
            ("insufficient", "INSUFFICIENT", "insuff"),
        ]
        for key, label, css in conf_order:
            for f in grouped[key]:
                summary = _html.escape(self._format_finding_summary(f))
                agent   = _html.escape(str(f.get("agent", "")))
                rows.append(
                    f'<tr><td><span class="badge {css}">{label}</span></td>'
                    f'<td>{summary}</td>'
                    f'<td style="color:var(--muted)">{agent}</td></tr>'
                )
        return "\n".join(rows) if rows else \
               '<tr><td colspan="3">No findings recorded.</td></tr>'

    def _build_public_claims_table(self, claims: list[dict]) -> str:
        """Render only manifests emitted by ``compile_public_claims``."""
        rows = []
        for claim in claims or []:
            verification = claim.get("verification") or {}
            if verification.get("status") != "supported":
                continue
            claim_id = _html.escape(str(claim.get("claim_id", "")))
            text = _html.escape(str(claim.get("text", "")))
            tier_raw = str(claim.get("tier") or "descriptive")
            tier = _html.escape(tier_raw)
            tier_css = {
                "descriptive": "chip-neutral",
                "associative": "tier-badge",
                "causal_experimental": "high",
            }.get(tier_raw, "medium")
            evidence_card = _html.escape(str(
                claim.get("evidence_card_id") or "evidence unavailable"
            ))
            rows.append(
                "<tr>"
                f"<td><code>{claim_id}</code></td>"
                f"<td>{text}</td>"
                f"<td><span class='badge {tier_css}'>{tier}</span><br>"
                f"<code>{evidence_card}</code></td>"
                "</tr>"
            )
        return "\n".join(rows) if rows else (
            '<tr><td colspan="3">No governed claims were published.</td></tr>'
        )



    def _build_decisions_table(self, decisions: list) -> str:
        import html as _html
        if not decisions:
            return '<tr><td colspan="4">No decisions recorded.</td></tr>'
        rows = []
        for d in decisions[:30]:
            cp        = _html.escape(str(d.get("checkpoint", "")))
            question  = _html.escape(str(d.get("question", ""))[:120])
            decision  = _html.escape(str(d.get("decision", ""))[:160])
            rationale = _html.escape(str(d.get("rationale", ""))[:300])
            made_by   = _html.escape(str(d.get("made_by", "")))
            made_tag  = (f' <span style="color:var(--dim);font-size:0.85em">'
                          f'({made_by})</span>' if made_by else '')
            rows.append(
                f'<tr>'
                f'<td style="color:var(--muted);white-space:nowrap">CP {cp}</td>'
                f'<td style="color:var(--text)">{question}{made_tag}</td>'
                f'<td style="color:var(--navy);font-weight:600">{decision}</td>'
                f'<td style="color:var(--muted);font-size:0.88em;font-style:italic">'
                f'{rationale}</td>'
                f'</tr>'
            )
        return "\n".join(rows)

