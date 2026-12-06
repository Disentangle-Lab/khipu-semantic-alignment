#!/usr/bin/env python3
"""
scripts/build_berlin_viewer.py — Reproducibly generates docs/berlin_triptych_viewer.html
directly from the frozen Phase 2C CSVs in results/ and embeds their exact SHA-256 digests.

Usage:
    uv run python scripts/build_berlin_viewer.py
"""

from __future__ import annotations

import ast
import csv
import hashlib
import json
import pathlib
import numpy as np

try:
    from scipy.stats import spearmanr as _scipy_spearmanr
except ImportError:
    _scipy_spearmanr = None


def _spearman_rho(a: np.ndarray, b: np.ndarray) -> float:
    if _scipy_spearmanr is not None:
        return float(_scipy_spearmanr(a, b).statistic)
    ra = np.argsort(np.argsort(a)).astype(float)
    rb = np.argsort(np.argsort(b)).astype(float)
    ra -= ra.mean()
    rb -= rb.mean()
    denom = np.sqrt((ra * ra).sum() * (rb * rb).sum())
    return float((ra * rb).sum() / denom) if denom > 0 else float("nan")

ROOT = pathlib.Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
OUT = ROOT / "docs" / "berlin_triptych_viewer.html"

SOURCE_FILES = [
    "phase2c_berlin_triptych_cells.csv",
    "phase2c_part2_va63038_check.csv",
    "phase2c_reversed_duplicate_kh0121_kh0473.csv",
]


def sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build_data() -> dict:
    checksums = {name: sha256_file(RESULTS / name) for name in SOURCE_FILES}

    with (RESULTS / "phase2c_berlin_triptych_cells.csv").open(encoding="utf-8") as f:
        cells = list(csv.DictReader(f))

    with (RESULTS / "phase2c_part2_va63038_check.csv").open(encoding="utf-8") as f:
        part2_raw = list(csv.DictReader(f))

    with (RESULTS / "phase2c_reversed_duplicate_kh0121_kh0473.csv").open(encoding="utf-8") as f:
        revdup_raw = list(csv.DictReader(f))

    def clean_cell(r: dict) -> dict:
        return {
            "half": r["triptych_half"],
            "g": int(r["group_idx"]),
            "s": int(r["slot_idx"]),
            "ap": int(r["master_pnum"]),
            "av": int(r["master_val"]),
            "ac": r["master_col"],
            "al": float(r["master_len_cm"]) if r["master_len_cm"] else None,
            "as": int(r["master_n_subs"]),
            "bp": int(r["copy_pnum"]),
            "bv": int(r["copy_val"]),
            "bc": r["copy_col"],
            "bl": float(r["copy_len_cm"]) if r["copy_len_cm"] else None,
            "bs": int(r["copy_n_subs"]),
            "d": int(r["diff"]),
            "ex": int(r["exact_match"]),
        }

    part1 = [clean_cell(r) for r in cells if r["triptych_half"] == "Part1_vs_UR233"]
    part3 = [clean_cell(r) for r in cells if r["triptych_half"] == "Part3_vs_UR232"]

    # Derive exact unaligned spacer cord ordinals per group directly from bp gaps
    # Part 1 (Khipu B / UR233, p1..p126): p1 unaligned (paired slot G1 S1 absent in Khipu A);
    # spacers at (p-1)%6 == 2 -> p3, p9, p15, ..., p123 (between Slot 2 and Slot 3).
    p1_spacers = {g: 6 * (g - 1) + 3 for g in range(1, 22)}

    # Part 3 (Khipu C / UR232, p1..p125): Groups 1..18 spacers at 6*(g-1)+4 (p4, p10, ..., p106);
    # Group 19 has no spacer; Group 20 spacer at p117; Group 21 spacer at p123 (all between Slot 3 and Slot 4).
    p3_spacers = {g: 6 * (g - 1) + 4 for g in range(1, 19)}
    p3_spacers[20] = 117
    p3_spacers[21] = 123

    # Enrich Part 2 rows with Spearman rho and relative errors computed from exact arrays
    part2 = []
    for r in part2_raw:
        row = dict(r)
        if "Part3_setsum" in r["check"]:
            a = np.array(ast.literal_eval(r["part2_vals"]), dtype=float)
            b = np.array(ast.literal_eval(r["comparison_vals"]), dtype=float)
            row["spearman_rho"] = round(_spearman_rho(a, b), 3)
            row["sum_rel_err_pct"] = round(float((a.sum() - b.sum()) / b.sum() * 100.0), 1)
            row["mean_abs_rel_err_pct"] = round(float(np.mean(np.abs(a - b) / b) * 100.0), 1)
            row["is_internal"] = True
        else:
            row["spearman_rho"] = None
            row["sum_rel_err_pct"] = None
            row["mean_abs_rel_err_pct"] = None
            row["is_internal"] = False
        part2.append(row)

    revdup = [
        {
            "idx": int(r["aligned_idx"]),
            "o1": int(r["kh0121_ord"]),
            "v1": int(r["kh0121_val"]),
            "l1": float(r["kh0121_len_cm"]),
            "o2": int(r["kh0473_ord_rev"]),
            "v2": int(r["kh0473_val_rev"]),
            "l2": float(r["kh0473_len_cm_rev"]),
            "ex": int(r["val_exact"]),
            "dl": float(r["len_abs_diff_cm"]),
            "unaligned": False,
        }
        for r in revdup_raw
    ]
    # Insert the explicit unaligned cord KH0473 p13 (broken 0-cm stub between p14 and p12)
    revdup_with_unaligned = []
    for item in revdup:
        revdup_with_unaligned.append(item)
        if item["idx"] == 17:
            revdup_with_unaligned.append(
                {
                    "idx": None,
                    "o1": None,
                    "v1": None,
                    "l1": None,
                    "o2": 13,
                    "v2": 0,
                    "l2": 0.0,
                    "ex": 0,
                    "dl": None,
                    "unaligned": True,
                }
            )

    def summarize(rows: list[dict]) -> dict:
        total = len(rows)
        exact_all = sum(c["ex"] for c in rows)
        zero_exact = sum(1 for c in rows if c["ex"] == 1 and c["av"] == 0)
        nz_cells = [c for c in rows if c["av"] > 0 or c["bv"] > 0]
        nz_exact = sum(1 for c in nz_cells if c["ex"] == 1)
        return {
            "total": total,
            "exact_all": exact_all,
            "pct_all": round(100.0 * exact_all / total, 1),
            "zero_exact": zero_exact,
            "nz_total": len(nz_cells),
            "nz_exact": nz_exact,
            "pct_nz": round(100.0 * nz_exact / len(nz_cells), 1),
        }

    # Exact Slot 4 statistics for Part 1 (to prevent cherry-picking reading)
    s4_p1 = [c for c in part1 if c["s"] == 4]
    s4_g1_6 = [c for c in s4_p1 if 1 <= c["g"] <= 6]
    s4_g1_6_pos10_20 = sum(1 for c in s4_g1_6 if 10 <= c["d"] <= 20)
    s4_g7_21 = [c for c in s4_p1 if c["g"] >= 7]
    s4_g7_21_exact = sum(1 for c in s4_g7_21 if c["ex"] == 1)
    s4_g7_21_diff = len(s4_g7_21) - s4_g7_21_exact

    return {
        "checksums": checksums,
        "summary": {"part1": summarize(part1), "part3": summarize(part3)},
        "slot4_stats": {
            "total": len(s4_p1),
            "g1_6_total": len(s4_g1_6),
            "g1_6_shift": s4_g1_6_pos10_20,
            "g7_21_total": len(s4_g7_21),
            "g7_21_exact": s4_g7_21_exact,
            "g7_21_diff": s4_g7_21_diff,
        },
        "part1": part1,
        "part3": part3,
        "spacers": {"part1": p1_spacers, "part3": p3_spacers},
        "part2": part2,
        "revdup": revdup_with_unaligned,
    }


def render_html(data: dict) -> str:
    s1 = data["summary"]["part1"]
    s3 = data["summary"]["part3"]
    s4 = data["slot4_stats"]
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8" />
<meta name="viewport" content="width=device-width, initial-scale=1.0" />
<title>Putative Berlin Split-Ledger Khipu Triptych — Interactive Cell Viewer</title>
<style>
  :root {{
    --bg: #f6f3ec;
    --surface: #ffffff;
    --surface-alt: #faf8f4;
    --ink: #1e2328;
    --muted: #555e67;
    --border: #dfd9cc;
    --accent: #1d5b54;
    --accent-soft: #e6f2f0;
    --exact-bg: #dff2ec;
    --exact-bd: #6ab5a4;
    --exact-ink: #11473e;
    --near-bg: #fff3da;
    --near-bd: #e0a742;
    --near-ink: #7a4c00;
    --far-bg: #fde4e1;
    --far-bd: #d6685b;
    --far-ink: #7f1d1d;
    --zero-bg: #eef2f3;
    --zero-bd: #c2ccd0;
    --zero-ink: #4d5c66;
    --warn-bg: #fff8e6;
    --warn-bd: #d9a441;
    --shift-ring: #9b2c2c;
    --mono: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
    --sans: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Inter, Helvetica, Arial, sans-serif;
    --serif: Georgia, "Times New Roman", serif;
  }}
  * {{ box-sizing: border-box; }}
  body {{
    margin: 0;
    background: var(--bg);
    color: var(--ink);
    font-family: var(--sans);
    line-height: 1.5;
  }}
  .wrap {{
    max-width: 1340px;
    margin: 0 auto;
    padding: 24px 20px 56px;
  }}
  header {{
    background: var(--surface);
    border: 1px solid var(--border);
    border-radius: 14px;
    padding: 24px 28px;
    box-shadow: 0 2px 10px rgba(25, 22, 16, 0.04);
    margin-bottom: 18px;
  }}
  .eyebrow {{
    display: flex;
    flex-wrap: wrap;
    gap: 8px;
    align-items: center;
    margin-bottom: 10px;
    font-size: 12px;
    font-weight: 600;
    letter-spacing: 0.04em;
    text-transform: uppercase;
  }}
  .pill {{
    display: inline-flex;
    align-items: center;
    padding: 3px 10px;
    border-radius: 999px;
    background: var(--accent-soft);
    color: var(--accent);
    border: 1px solid #b8dcd6;
  }}
  .pill.warn {{
    background: var(--warn-bg);
    color: #784f00;
    border-color: var(--warn-bd);
  }}
  .pill.alert {{
    background: var(--far-bg);
    color: var(--far-ink);
    border-color: var(--far-bd);
  }}
  h1 {{
    margin: 0 0 8px;
    font-family: var(--serif);
    font-size: clamp(22px, 3vw, 31px);
    line-height: 1.2;
    color: #161b20;
  }}
  .subtitle {{
    margin: 0 0 14px;
    color: var(--muted);
    font-size: 14.5px;
    max-width: 1020px;
  }}
  .meta-links {{
    display: flex;
    flex-wrap: wrap;
    gap: 14px;
    font-size: 13px;
    color: var(--muted);
  }}
  .meta-links a {{
    color: var(--accent);
    text-decoration: none;
    font-weight: 600;
  }}
  .meta-links a:hover {{ text-decoration: underline; }}

  /* Non-directional 3-piece summary cards */
  .arch {{
    display: grid;
    grid-template-columns: 1.2fr 1fr 1fr;
    gap: 12px;
    margin-bottom: 12px;
  }}
  @media (max-width: 940px) {{
    .arch {{ grid-template-columns: 1fr; }}
  }}
  .card {{
    background: var(--surface);
    border: 1px solid var(--border);
    border-radius: 12px;
    padding: 16px 18px;
    box-shadow: 0 1px 6px rgba(25, 22, 16, 0.03);
  }}
  .card h3 {{
    margin: 0 0 6px;
    font-size: 14px;
    display: flex;
    justify-content: space-between;
    align-items: center;
    gap: 8px;
    flex-wrap: wrap;
  }}
  .tag {{
    font-family: var(--mono);
    font-size: 11.5px;
    padding: 2px 7px;
    border-radius: 6px;
    background: var(--surface-alt);
    border: 1px solid var(--border);
    color: var(--muted);
  }}
  .card p {{
    margin: 4px 0;
    font-size: 12.8px;
    color: var(--muted);
  }}
  .stat-row {{
    display: flex;
    flex-wrap: wrap;
    gap: 7px;
    margin-top: 8px;
    font-family: var(--mono);
    font-size: 11.8px;
  }}
  .stat-chip {{
    background: var(--surface-alt);
    border: 1px solid var(--border);
    padding: 3px 8px;
    border-radius: 6px;
  }}
  .stat-chip.strong {{
    background: var(--exact-bg);
    border-color: var(--exact-bd);
    color: var(--exact-ink);
    font-weight: 700;
  }}
  .neutral-banner {{
    background: var(--surface);
    border-left: 4px solid var(--accent);
    border-top: 1px solid var(--border);
    border-right: 1px solid var(--border);
    border-bottom: 1px solid var(--border);
    border-radius: 8px;
    padding: 10px 14px;
    font-size: 12.8px;
    color: var(--muted);
    margin-bottom: 16px;
  }}

  /* Tabs */
  .tabs {{
    display: flex;
    flex-wrap: wrap;
    gap: 8px;
    margin-bottom: 14px;
  }}
  .tab-btn {{
    appearance: none;
    border: 1px solid var(--border);
    background: var(--surface);
    color: var(--ink);
    padding: 10px 14px;
    border-radius: 10px;
    font-size: 13px;
    font-weight: 600;
    cursor: pointer;
    transition: all 0.15s ease;
  }}
  .tab-btn:hover {{ border-color: var(--accent); }}
  .tab-btn.active {{
    background: var(--accent);
    color: #ffffff;
    border-color: var(--accent);
  }}

  /* Workspace */
  .workspace {{
    display: grid;
    grid-template-columns: minmax(0, 1fr) 340px;
    gap: 16px;
    align-items: start;
  }}
  @media (max-width: 1060px) {{
    .workspace {{ grid-template-columns: 1fr; }}
  }}
  .toolbar {{
    display: flex;
    flex-wrap: wrap;
    justify-content: space-between;
    gap: 10px;
    align-items: center;
    margin-bottom: 10px;
    padding-bottom: 10px;
    border-bottom: 1px solid var(--border);
  }}
  .btn-group {{
    display: flex;
    flex-wrap: wrap;
    gap: 5px;
    align-items: center;
  }}
  .btn-group label {{
    font-size: 11.5px;
    font-weight: 700;
    color: var(--muted);
    margin-right: 3px;
    text-transform: uppercase;
    letter-spacing: 0.04em;
  }}
  .ctrl {{
    border: 1px solid var(--border);
    background: var(--surface-alt);
    color: var(--ink);
    padding: 5px 9px;
    border-radius: 7px;
    font-size: 12px;
    font-weight: 600;
    cursor: pointer;
  }}
  .ctrl.active {{
    background: #1e293b;
    color: #fff;
    border-color: #1e293b;
  }}
  .ctrl.highlight-btn {{
    background: #fff3da;
    border-color: #d9a441;
    color: #6b4200;
  }}
  .ctrl.highlight-btn.active {{
    background: #9b2c2c;
    border-color: #9b2c2c;
    color: #fff;
  }}

  .callout {{
    border-radius: 9px;
    padding: 10px 13px;
    font-size: 12.6px;
    margin-bottom: 12px;
    border: 1px solid var(--border);
    background: var(--surface-alt);
    color: var(--ink);
  }}
  .callout.pattern {{
    background: #fff9eb;
    border-color: #e2b857;
    color: #5c3c00;
  }}
  .callout.color-note {{
    background: #f1f6f9;
    border-color: #b7d0df;
    color: #1c3d52;
  }}

  .legend {{
    display: flex;
    flex-wrap: wrap;
    gap: 12px;
    font-size: 11.8px;
    color: var(--muted);
    margin-bottom: 10px;
  }}
  .leg-item {{
    display: inline-flex;
    align-items: center;
    gap: 5px;
  }}
  .swatch {{
    width: 13px;
    height: 13px;
    border-radius: 3px;
    border: 1px solid transparent;
    display: inline-block;
  }}
  .swatch.unaligned-sw {{
    background: repeating-linear-gradient(45deg, #f0ece2, #f0ece2 4px, #e2dccd 4px, #e2dccd 8px);
    border-color: #bdb5a3;
  }}

  /* Matrix */
  .table-scroll {{ overflow-x: auto; }}
  table.matrix {{
    width: 100%;
    border-collapse: separate;
    border-spacing: 5px;
    font-family: var(--mono);
    font-size: 12px;
  }}
  table.matrix th {{
    font-family: var(--sans);
    font-size: 11.8px;
    color: var(--muted);
    font-weight: 700;
    text-align: center;
    padding: 5px 4px;
  }}
  table.matrix th.row-hdr {{
    text-align: right;
    padding-right: 7px;
    width: 72px;
    white-space: nowrap;
  }}
  table.matrix th.spacer-hdr {{
    color: #7c7464;
    font-style: italic;
    font-weight: 600;
    font-size: 11px;
  }}
  td.cell {{
    border-radius: 8px;
    padding: 6px 5px;
    text-align: center;
    cursor: pointer;
    border: 1.5px solid transparent;
    transition: transform 0.1s ease, box-shadow 0.12s ease, opacity 0.15s ease;
    min-width: 96px;
    vertical-align: middle;
  }}
  td.cell:hover, td.cell:focus-visible {{
    transform: translateY(-1px);
    box-shadow: 0 3px 8px rgba(0, 0, 0, 0.12);
    outline: 2px solid var(--accent);
    outline-offset: 1px;
  }}
  td.cell.selected {{
    outline: 2.5px solid #161b20;
    outline-offset: 1px;
  }}
  td.cell.pattern-ring {{
    box-shadow: inset 0 0 0 2px var(--shift-ring);
  }}
  td.cell.dim {{ opacity: 0.2; }}
  td.cell.exact {{
    background: var(--exact-bg);
    border-color: var(--exact-bd);
    color: var(--exact-ink);
  }}
  td.cell.exact-zero {{
    background: var(--zero-bg);
    border-color: var(--zero-bd);
    color: var(--zero-ink);
  }}
  td.cell.near {{
    background: var(--near-bg);
    border-color: var(--near-bd);
    color: var(--near-ink);
  }}
  td.cell.far {{
    background: var(--far-bg);
    border-color: var(--far-bd);
    color: var(--far-ink);
  }}
  td.cell.unaligned {{
    background: repeating-linear-gradient(45deg, #f3f0e8, #f3f0e8 6px, #e9e3d5 6px, #e9e3d5 12px);
    border-color: #cbc3b2;
    color: #6b6558;
    min-width: 78px;
    cursor: default;
  }}
  td.cell.unaligned:hover {{
    transform: none;
    box-shadow: none;
  }}
  .c-main {{
    font-weight: 700;
    font-size: 12.5px;
    display: block;
  }}
  .c-sub {{
    font-size: 10.3px;
    opacity: 0.86;
    display: block;
    margin-top: 2px;
  }}
  .fiber-dot {{
    display: inline-block;
    width: 9px;
    height: 9px;
    border-radius: 50%;
    border: 1px solid rgba(0,0,0,0.28);
    vertical-align: middle;
    margin-right: 3px;
  }}
  tfoot tr td {{
    text-align: center;
    font-family: var(--sans);
    font-size: 11.2px;
    color: var(--muted);
    padding: 3px 2px;
    font-weight: 600;
  }}
  tfoot tr.nz-row td {{
    color: var(--exact-ink);
    font-weight: 700;
    padding-top: 8px;
  }}

  /* Inspector */
  .inspector {{
    position: sticky;
    top: 16px;
  }}
  .inspector h3 {{
    margin-bottom: 8px;
    font-size: 15px;
  }}
  .kv-grid {{
    display: grid;
    grid-template-columns: 1fr 1fr;
    gap: 8px;
    margin: 10px 0;
  }}
  .kv-box {{
    background: var(--surface-alt);
    border: 1px solid var(--border);
    border-radius: 9px;
    padding: 9px 10px;
  }}
  .kv-box .k {{
    font-size: 10.8px;
    color: var(--muted);
    text-transform: uppercase;
    letter-spacing: 0.04em;
    font-weight: 700;
  }}
  .kv-box .v {{
    font-family: var(--mono);
    font-size: 16px;
    font-weight: 700;
    margin-top: 2px;
  }}
  .kv-box .s {{
    font-size: 11.3px;
    color: var(--muted);
    margin-top: 2px;
  }}
  .bar-track {{
    background: #ebe6db;
    height: 9px;
    border-radius: 999px;
    overflow: hidden;
    margin: 4px 0 8px;
  }}
  .bar-fill {{
    height: 100%;
    border-radius: 999px;
  }}
  .note-box {{
    margin-top: 12px;
    background: var(--warn-bg);
    border: 1px solid var(--warn-bd);
    border-radius: 9px;
    padding: 10px 12px;
    font-size: 12px;
    color: #5e3e00;
  }}

  /* Data tables */
  table.clean {{
    width: 100%;
    border-collapse: collapse;
    font-size: 12.8px;
  }}
  table.clean th, table.clean td {{
    padding: 8px 10px;
    border-bottom: 1px solid var(--border);
    text-align: left;
  }}
  table.clean th {{
    background: var(--surface-alt);
    font-size: 11.5px;
    text-transform: uppercase;
    letter-spacing: 0.03em;
    color: var(--muted);
  }}
  table.clean td.num {{
    font-family: var(--mono);
    text-align: right;
  }}
  tr.museum-flag {{
    background: #fff4ec;
  }}
  tr.unaligned-row {{
    background: #f3f0e8;
    color: #5d5649;
  }}
  .mini-bars {{
    display: flex;
    flex-direction: column;
    gap: 3px;
    min-width: 140px;
  }}
  .mini-bar-row {{
    display: flex;
    align-items: center;
    gap: 6px;
    font-family: var(--mono);
    font-size: 11px;
  }}
  .mini-bar {{
    height: 7px;
    border-radius: 4px;
  }}
  .checklist {{
    display: grid;
    grid-template-columns: repeat(3, 1fr);
    gap: 10px;
    margin: 12px 0 16px;
  }}
  @media (max-width: 860px) {{
    .checklist {{ grid-template-columns: 1fr; }}
  }}
  .chk-card {{
    background: #fff6f2;
    border: 1px solid #e4a38f;
    border-radius: 9px;
    padding: 10px 12px;
    font-size: 12.4px;
  }}
  .chk-card strong {{
    color: #7f1d1d;
    display: block;
    margin-bottom: 3px;
  }}

  details.hashes {{
    margin-top: 18px;
    background: var(--surface);
    border: 1px solid var(--border);
    border-radius: 10px;
    padding: 10px 14px;
    font-size: 12.3px;
    color: var(--muted);
  }}
  details.hashes summary {{
    cursor: pointer;
    font-weight: 700;
    color: var(--ink);
  }}
  details.hashes code {{
    font-family: var(--mono);
    font-size: 11.3px;
    word-break: break-all;
  }}
  .hidden {{ display: none !important; }}
  /* Glossary tooltips */
  .gloss {{
    border-bottom: 1.5px dotted var(--accent);
    cursor: help;
    position: relative;
    font-weight: 600;
    color: var(--ink);
  }}
  .gloss:hover::after, .gloss:focus::after {{
    content: attr(data-tip);
    position: absolute;
    left: 0;
    bottom: calc(100% + 6px);
    z-index: 40;
    width: max-content;
    max-width: 310px;
    background: #1b2228;
    color: #f8f6f1;
    font-family: var(--sans);
    font-size: 11.8px;
    font-weight: 400;
    line-height: 1.45;
    padding: 8px 10px;
    border-radius: 8px;
    box-shadow: 0 6px 18px rgba(0, 0, 0, 0.22);
    pointer-events: none;
    white-space: normal;
  }}
  /* Collapsible How to read */
  details.how-to {{
    background: var(--surface);
    border: 1px solid var(--border);
    border-radius: 10px;
    padding: 9px 14px;
    margin-bottom: 12px;
    font-size: 12.8px;
    color: var(--muted);
  }}
  details.how-to summary {{
    cursor: pointer;
    font-weight: 700;
    color: var(--accent);
    list-style: none;
  }}
  details.how-to summary::before {{ content: "▸ "; }}
  details.how-to[open] summary::before {{ content: "▾ "; }}
  details.how-to ol {{ margin: 8px 0 2px; padding-left: 20px; }}
  details.how-to li {{ margin: 3px 0; }}
  /* Limitations & provenance */
  .limit-line {{
    background: #fdf2f2;
    border: 1px solid #e6b4b0;
    border-left: 4px solid #9b2c2c;
    border-radius: 8px;
    padding: 8px 13px;
    font-size: 12.6px;
    color: #5c1919;
    margin-bottom: 12px;
  }}
  .prov-strip {{
    background: var(--surface-alt);
    border: 1px solid var(--border);
    border-radius: 8px;
    padding: 8px 12px;
    font-size: 12.2px;
    color: var(--muted);
    margin-top: 10px;
  }}
  .prov-strip a, .card a.id-link {{
    color: var(--accent);
    text-decoration: none;
    font-weight: 600;
  }}
  .prov-strip a:hover, .card a.id-link:hover {{ text-decoration: underline; }}
  /* Accessibility symbol badge */
  .sym-badge {{
    display: inline-block;
    font-family: var(--mono);
    font-weight: 800;
    font-size: 10.5px;
    margin-right: 3px;
    opacity: 0.9;
  }}
  /* Action buttons */
  .action-bar {{
    display: flex;
    flex-wrap: wrap;
    gap: 8px;
    align-items: center;
    margin-top: 10px;
  }}
  .act-btn {{
    padding: 5px 11px;
    border-radius: 7px;
    border: 1px solid var(--border);
    background: var(--surface-alt);
    color: var(--ink);
    font-size: 12px;
    font-weight: 600;
    cursor: pointer;
  }}
  .act-btn:hover {{
    border-color: var(--accent);
    background: var(--accent-soft);
    color: var(--accent);
  }}
  .toast {{
    position: fixed;
    bottom: 20px;
    right: 20px;
    background: #1b2228;
    color: #fff;
    padding: 9px 14px;
    border-radius: 8px;
    font-size: 12.5px;
    box-shadow: 0 6px 20px rgba(0, 0, 0, 0.25);
    z-index: 99;
    opacity: 0;
    pointer-events: none;
    transition: opacity 0.2s;
  }}
  .toast.show {{ opacity: 1; }}
  footer {{
    margin-top: 24px;
    font-size: 12.3px;
    color: var(--muted);
    text-align: center;
    line-height: 1.7;
  }}
  footer a {{ color: var(--accent); text-decoration: none; font-weight: 600; }}
</style>
</head>
<body>
<div class="wrap">
  <header>
    <div class="eyebrow">
      <span class="pill">Exploratory Pair Discovery (Phase 2C of khipu-semantic-alignment)</span>
      <span class="pill warn">Putative Links — Pending Museum Verification</span>
      <span class="pill" style="background:#f3f0e8;color:#3d382f;border-color:#d4cbb8;">538 of ~186k pairs · p &lt; 1/(N+1) (≈ 1e-4, N=10,000; no sweep-wide MC correction)</span>
    </div>
    <h1>Putative Berlin Split-Ledger Khipu Triptych &amp; Reversed Physical Duplicate</h1>
    <p class="subtitle">
      Interactive cell-by-cell explorer for the descriptive <code>611 × 611</code>
      <span class="gloss" tabindex="0" data-tip="A corpus-wide screen across all 611×610/2 ≈ 186,000 khipu pairs filtering for shared rare numeric values (≥5 distinct rare values and rare Dice ≥ 0.25 or ≥10 rare matches), yielding 538 candidate pairs.">rare-number sweep</span>
      of <a class="id-link" href="https://doi.org/10.5281/zenodo.18025748" target="_blank" rel="noopener">OKR v2.1.0</a>
      (<strong>538 of ~186k pairs</strong>; post-selection cell-shuffling <code>p &lt; 1/(N+1) ≈ 1e-4</code> with <code>N = 10,000</code>, <em>uncorrected for sweep-wide multiple comparisons</em>).
      Inspect aligned cells, unaligned structural
      <span class="gloss" tabindex="0" data-tip="An unknotted (value = 0) pendant cord inserted systematically at a fixed slot inside each 6-cord group (Slot 3 in Khipu B; Slot 4 in Khipu C). Excluded from aligned-cell denominators.">0-spacers</span>,
      non-zero match rates, fiber color-code contrasts, and physical cord-length forensics across
      <strong>Khipu A</strong> (<a class="id-link" href="https://id.smb.museum/object/39375/khipu" target="_blank" rel="noopener">VA 42518</a>),
      <strong>Khipu B</strong> (<a class="id-link" href="https://id.smb.museum/object/59146/khipu" target="_blank" rel="noopener">VA 63038(B)</a>),
      <strong>Khipu C</strong> (<a class="id-link" href="https://id.smb.museum/object/59146/khipu" target="_blank" rel="noopener">VA 63038(A)</a>),
      and <strong>KH0121 ↔ KH0473</strong>.
    </p>
    <div class="prov-strip">
      <strong>Transcription provenance (OKR v2.1.0, <a href="https://doi.org/10.5281/zenodo.18025748" target="_blank" rel="noopener">DOI 10.5281/zenodo.18025748</a>):</strong>
      <strong>Khipu A</strong> (<a href="https://www.khipufieldguide.com/catalog/KH0192.html" target="_blank" rel="noopener">KH0192</a> / <code>AS175</code> / <code>UR1175</code>) recorded by <em>Marcia &amp; Robert Ascher</em> (Ethnologisches Museum Berlin, <a href="https://id.smb.museum/object/39375/khipu" target="_blank" rel="noopener">VA 42518</a>);
      <strong>Khipu B</strong> (<a href="https://www.khipufieldguide.com/catalog/KH0470.html" target="_blank" rel="noopener">KH0470</a> / <code>UR233</code>) &amp; <strong>Khipu C</strong> (<a href="https://www.khipufieldguide.com/catalog/KH0469.html" target="_blank" rel="noopener">KH0469</a> / <code>UR232</code>) recorded by <em>Gary Urton</em> (Ethnologisches Museum Berlin, lot <a href="https://id.smb.museum/object/59146/khipu" target="_blank" rel="noopener">VA 63038</a>).
      Because A vs. B/C come from different catalogers, transcription conventions (knot-tier spacing, implicit zeros, color taxonomy) are an explicit alternative hypothesis for small discrepancies.
    </div>
    <div class="meta-links" style="margin-top:10px;">
      <span><strong>Author:</strong> Maria Contreras (Disentangle Lab)</span>
      <a href="https://orcid.org/0009-0003-0749-4971" target="_blank" rel="noopener">ORCID 0009-0003-0749-4971</a>
      <a href="https://doi.org/10.5281/zenodo.24610674" target="_blank" rel="noopener">Zenodo Concept DOI 10.5281/zenodo.24610674</a>
      <a href="https://github.com/Disentangle-Lab/khipu-semantic-alignment/releases/tag/v1.0.3" target="_blank" rel="noopener">GitHub Release v1.0.3</a>
      <a href="https://github.com/khipulab/open-khipu-repository" target="_blank" rel="noopener">OKR GitHub</a>
    </div>
    <div class="action-bar">
      <button class="act-btn" id="btnExportCsv" title="Download visible tab data as CSV">⬇ Export CSV (visible view)</button>
      <button class="act-btn" id="btnExportSvg" title="Download visible matrix/table as vector SVG">⬇ Export SVG (visible view)</button>
      <button class="act-btn" id="btnCiteView" title="Copy formatted citation with DOI, version, and permalink">📋 Cite this view</button>
    </div>
  </header>

  <div class="limit-line">
    <strong>Limitations:</strong> Numerical correspondence alone does <strong>not</strong> prove copying direction (A→B/C vs. B/C→A vs. shared third source), shared archaeological provenance (Pachacámac vs. Huacho), or administrative function; physical inspection at the <strong>Ethnologisches Museum Berlin</strong> is required to confirm all claims.
  </div>

  <details class="how-to">
    <summary>How to read this viewer (3-line guide)</summary>
    <ol>
      <li><strong>Pick a tab</strong> to inspect Part 1 (<code>KH0192 ↔ KH0470</code>), Part 3 (<code>KH0192 ↔ KH0469</code>), the internal summary bridge (Part 2), or the reversed duplicate (<code>KH0121 ↔ KH0473</code>).</li>
      <li><strong>Read each cell</strong> by symbol and color: <code>=</code> exact non-zero match, <code>0=</code> zero match, <code>Δ</code> small shift (1–10), <code>≠</code> larger shift (&gt;10); hatched columns mark unaligned <code>0-spacers</code> excluded from denominators.</li>
      <li><strong>Hover or click any cell</strong> to open full cord-level forensics (OKR ordinals, values, fiber colors, lengths, subsidiaries) in the right-hand panel, or use <em>Export CSV/SVG</em> above.</li>
    </ol>
  </details>

  <section class="arch" aria-label="Three-piece putative ledger overview">
    <div class="card">
      <h3>Khipu A · Longer 45-Group Ledger <span class="tag"><a class="id-link" href="https://www.khipufieldguide.com/catalog/KH0192.html" target="_blank" rel="noopener">KH0192</a> / <a class="id-link" href="https://id.smb.museum/object/39375/khipu" target="_blank" rel="noopener">VA 42518</a></span></h3>
      <p>Cataloged as <strong>Pachacámac</strong> (<code>AS175 / UR1175</code>, Ascher). 45 five-cord groups: <strong>Part 1</strong> (G1–21, 104 cords; G1 S1 absent), <strong>Part 2</strong> (G22–24, 15 cords), <strong>Part 3</strong> (G25–45, 105 cords).</p>
      <div class="stat-row">
        <span class="stat-chip">k = 5</span>
        <span class="stat-chip">Med len: 65.0 cm</span>
        <span class="stat-chip">114 subsidiaries (100% on S1–S2)</span>
      </div>
    </div>
    <div class="card">
      <h3>Khipu B · Shorter Part 1 Match <span class="tag"><a class="id-link" href="https://www.khipufieldguide.com/catalog/KH0470.html" target="_blank" rel="noopener">KH0470</a> / <a class="id-link" href="https://id.smb.museum/object/59146/khipu" target="_blank" rel="noopener">VA 63038(B)</a></span></h3>
      <p>Cataloged as <strong>Huacho</strong> (<code>UR233</code>, Urton). 126 pendants = 104 aligned + <code>p1</code> unaligned + 21 <span class="gloss" tabindex="0" data-tip="21 unknotted Slot-3 cords (p3, p9, ..., p123) inserted between Slots 2 and 3. Excluded from the 104-cell aligned denominator.">0-spacers</span>. <strong>Sweep Rank #1 / 538</strong> (of ~186k pairs; 36 exact rare matches vs. max background 8).</p>
      <div class="stat-row">
        <span class="stat-chip strong gloss" tabindex="0" data-tip="Denominator = {s1['nz_total']} aligned cells where at least one khipu is non-zero (excludes {s1['zero_exact']} exact 0=0 cells, 1 unaligned cord p1, and 21 structural 0-spacers).">Non-zero: {s1['nz_exact']}/{s1['nz_total']} ({s1['pct_nz']}%)</span>
        <span class="stat-chip gloss" tabindex="0" data-tip="Denominator = {s1['total']} aligned data cells (126 total pendants minus 1 unaligned cord p1 minus 21 structural 0-spacers). Includes {s1['zero_exact']} exact 0=0 cells.">All aligned: {s1['exact_all']}/{s1['total']} ({s1['pct_all']}%, incl. {s1['zero_exact']} 0=0)</span>
        <span class="stat-chip">r = 0.9823 · Med 40.0 cm</span>
      </div>
    </div>
    <div class="card">
      <h3>Khipu C · Shorter Part 3 Match <span class="tag"><a class="id-link" href="https://www.khipufieldguide.com/catalog/KH0469.html" target="_blank" rel="noopener">KH0469</a> / <a class="id-link" href="https://id.smb.museum/object/59146/khipu" target="_blank" rel="noopener">VA 63038(A)</a></span></h3>
      <p>Cataloged as <strong>Huacho</strong> (<code>UR232</code>, Urton; formerly <code>VA 63038(B)</code> in 2024 KFG). 125 pendants = 105 aligned + 20 <span class="gloss" tabindex="0" data-tip="20 unknotted KB:MB/KB:AB Slot-4 divider cords (19/21 broken, 2 intact unknotted) inserted between Slots 3 and 4. Excluded from the 105-cell aligned denominator.">0-spacers</span>. Surfaced via targeted inspection of lot <code>VA 63038</code> (outside ±10 <span class="gloss" tabindex="0" data-tip="Maximum positional offset (±10 cords) tested during the automated corpus-wide pair sweep. Part 3 starts at cord ~120 of KH0192, beyond ±10 lag.">sweep lag</span>).</p>
      <div class="stat-row">
        <span class="stat-chip strong gloss" tabindex="0" data-tip="Denominator = {s3['nz_total']} aligned cells where at least one khipu is non-zero (excludes {s3['zero_exact']} exact 0=0 cells and 20 structural 0-spacers).">Non-zero: {s3['nz_exact']}/{s3['nz_total']} ({s3['pct_nz']}%)</span>
        <span class="stat-chip gloss" tabindex="0" data-tip="Denominator = {s3['total']} aligned data cells (125 total pendants minus 20 structural 0-spacers). Includes {s3['zero_exact']} exact 0=0 cells.">All aligned: {s3['exact_all']}/{s3['total']} ({s3['pct_all']}%, incl. {s3['zero_exact']} 0=0)</span>
        <span class="stat-chip">r = 0.9446 · Med 51.5 cm</span>
      </div>
    </div>
  </section>

  <div class="neutral-banner">
    <strong>Non-directional labeling:</strong> Labels <strong>Khipu A</strong> (longer), <strong>Khipu B</strong>, and <strong>Khipu C</strong> (shorter) avoid assuming copying direction.
    Numerical correspondence alone cannot determine whether B and C were copied from A, A compiled from B and C, or all three transcribed from a shared third source, pending Ethnologisches Museum Berlin verification.
  </div>

  <nav class="tabs" role="tablist">
    <button class="tab-btn active" data-tab="part1">Part 1: Khipu A (G1–21) ↔ Khipu B ({s1['nz_exact']}/{s1['nz_total']} non-zero · {s1['exact_all']}/{s1['total']} all)</button>
    <button class="tab-btn" data-tab="part3">Part 3: Khipu A (G25–45) ↔ Khipu C ({s3['nz_exact']}/{s3['nz_total']} non-zero · {s3['exact_all']}/{s3['total']} all)</button>
    <button class="tab-btn" data-tab="part2">Part 2: Internal Bridge (G22–24) &amp; Lot Absence</button>
    <button class="tab-btn" data-tab="revdup">Reversed Duplicate: VA 24370(B) ↔ VA 66834 (27/29)</button>
  </nav>

  <!-- MATRIX VIEW (Part 1 & Part 3) -->
  <section id="matrixView" class="workspace">
    <div class="card">
      <div class="toolbar">
        <div class="btn-group" id="filterBtns">
          <label>Filter:</label>
          <button class="ctrl active" data-filter="all">All cells</button>
          <button class="ctrl" data-filter="nz-exact">Non-zero exact</button>
          <button class="ctrl" data-filter="exact">All exact (incl. 0=0)</button>
          <button class="ctrl" data-filter="diff">Adjusted (Δ ≠ 0)</button>
        </div>
        <div class="btn-group" id="modeBtns">
          <label>Show:</label>
          <button class="ctrl active" data-mode="values">Values</button>
          <button class="ctrl" data-mode="diff">Δ Diff</button>
          <button class="ctrl" data-mode="lengths">Lengths (cm)</button>
          <button class="ctrl" data-mode="colors">Colors</button>
          <button class="ctrl" data-mode="subs">Subsidiaries</button>
        </div>
      </div>

      <div class="toolbar" style="border-bottom:none;margin-bottom:6px;padding-bottom:0;">
        <div class="btn-group">
          <button class="ctrl active" id="toggleSpacers" aria-pressed="true">Show unaligned cords &amp; spacers</button>
          <button class="ctrl highlight-btn" id="toggleSlot4Pattern" aria-pressed="false">Highlight Slot 4 G1–G6 systematic shift (+10 to +20)</button>
        </div>
      </div>

      <div id="patternCallout" class="callout pattern">
        <strong>Slot 4 accounting ({s4['g1_6_shift']} of {s4['g1_6_total']} cells in G1–G6 follow +10/+20; {s4['g7_21_exact']} of {s4['g7_21_total']} in G7–G21 are exact):</strong>
        In Part 1, Slot 4 ({s4['total']} total cells), Khipu B exceeds Khipu A by <code>+10</code> to <code>+20</code> across all <strong>{s4['g1_6_shift']}/{s4['g1_6_total']}</strong> groups in G1–G6
        (<code>100→110</code> in G1, G2, G4, G5; <code>100→120</code> in G3; <code>58→70</code> in G6), while <strong>{s4['g7_21_exact']}/{s4['g7_21_total']}</strong> remaining cells in G7–G21 are exact matches (<code>Δ = 0</code>; the sole exception is G20: <code>10→100</code>).
        <em>Alternative hypothesis:</em> because Khipu A was transcribed by Ascher (<code>AS175</code>) and Khipu B by Urton (<code>UR233</code>), a systematic decade/single-knot transcription convention difference cannot be ruled out without physical inspection.
      </div>

      <div id="colorCallout" class="callout color-note hidden">
        <strong>Color-code shift caveat (cataloger vocabulary vs. physical dye):</strong> Per-slot color codes shift systematically between Khipu A and Khipus B/C (e.g., <code>LB→RB/PR</code>, <code>YG→GG/BG</code>, <code>YB→AB</code>).
        Because Khipu A was originally documented under Ascher conventions (<code>AS175</code>) whereas B and C were recorded under Urton/KFG coding (<code>UR233</code>, <code>UR232</code>), these shifts may reflect <em>inter-cataloger color taxonomy</em>, genuine physical dye differences, or both—resolvable only by side-by-side museum inspection.
      </div>

      <div class="legend">
        <span class="leg-item"><span class="swatch" style="background:var(--exact-bg);border-color:var(--exact-bd);"></span><strong>=</strong> Non-zero exact</span>
        <span class="leg-item"><span class="swatch" style="background:var(--zero-bg);border-color:var(--zero-bd);"></span><strong>0=</strong> Zero exact (0 = 0)</span>
        <span class="leg-item"><span class="swatch" style="background:var(--near-bg);border-color:var(--near-bd);"></span><strong>Δ</strong> Small shift (1 ≤ |Δ| ≤ 10)</span>
        <span class="leg-item"><span class="swatch" style="background:var(--far-bg);border-color:var(--far-bd);"></span><strong>≠</strong> Larger shift (|Δ| &gt; 10)</span>
        <span class="leg-item"><span class="swatch unaligned-sw"></span>Unaligned cord / 0-spacer (excluded from denominator)</span>
      </div>

      <div class="table-scroll">
        <table class="matrix" id="matrixTable"></table>
      </div>
    </div>

    <aside class="card inspector" id="inspectorPanel">
      <h3>Cell Forensics Inspector</h3>
      <p id="inspHint" style="color:var(--muted);font-size:12.8px;">Hover, click, or press Enter/Space on any aligned cell to inspect cord ordinals, values, fiber colors, physical cord lengths, and subsidiary counts.</p>
      <div id="inspBody" class="hidden"></div>
      <div class="note-box">
        <strong>Methodological note:</strong> Cell-shuffling <code>p &lt; 1/(N+1)</code> (<code>≈ 1e-4</code> with <code>N = 10,000</code> permutations) are <em>conditional post-selection permutations</em> from <strong>538 of ~186k pairs</strong>, <strong>uncorrected for sweep-wide multiple comparisons</strong>. Denominators reflect aligned data cords only; unaligned cords and structural 0-spacers are shown explicitly in the hatched cells.
      </div>
    </aside>
  </section>

  <!-- PART 2 VIEW -->
  <section id="part2View" class="card hidden">
    <h3 style="font-size:17px;margin-bottom:8px;">Part 2 Verification: Internal Summary Bridge (Groups 22–24) &amp; Absence from Lot VA 63038</h3>
    <p style="font-size:13.3px;color:var(--muted);margin-bottom:14px;">
      Between Part 1 (Groups 1–21) and Part 3 (Groups 25–45), Khipu A (<code>VA 42518</code>) contains three five-cord groups (Groups 22–24, 15 cords).
      Internal comparison is <strong>consistent with Ascher's Note 5</strong>: all three 5-slot rows show perfect rank-order agreement (Spearman <code>ρ = 1.000</code>, Pearson <code>r = 0.978–0.995</code>) with Part 3's column-by-column 7-group set sums,
      though <em>exact cell matches are only 2/5, 2/5, and 1/5</em> and row sums differ by <code>−2.9%</code> to <code>−16.0%</code> (high Pearson <code>r</code> with <code>n = 5</code> is strongly leveraged by large values 200–445).
      Sliding-window checks across all three khipus in Berlin lot <strong>VA 63038</strong> (<code>UR231</code>, <code>UR232</code>, <code>UR233</code>) find no Part 2 counterpart (max <code>2/15</code> exact matches).
    </p>
    <div class="table-scroll">
      <table class="clean" id="part2Table"></table>
    </div>
  </section>

  <!-- REVERSED DUPLICATE VIEW -->
  <section id="revdupView" class="card hidden">
    <h3 style="font-size:17px;margin-bottom:8px;">Putative Reversed Physical Duplicate: KH0121 (VA 24370(B), Márquez) ↔ KH0473 (VA 66834, unknown)</h3>
    <p style="font-size:13.3px;color:var(--muted);margin-bottom:10px;">
      Ranked <strong>#3 / 538</strong> in the descriptive <code>611 × 611</code> sweep (<code>ord_rare_ex = 9</code>, <code>rare_dice = 0.900</code>). Reading <strong>KH0473 / UR237</strong> in reverse
      matches <strong>KH0121 / UR1107</strong> on <strong>27 / 29 (93.1%)</strong> aligned pendant values (<code>ρ = 0.9332</code>) and near-identical cord lengths
      (<code>r = 0.9767</code>, median <code>|Δlen| = 1.5 cm</code>, <code>66.5</code> vs. <code>66.2 cm</code>).
    </p>
    <div class="callout">
      <strong>Competing hypotheses for Ethnologisches Museum Berlin:</strong>
      (1) <em>Same physical artifact</em> cataloged twice in opposite directions (which would restore Márquez provenance to <code>VA 66834</code>), <strong>or</strong>
      (2) <em>Two distinct companion copies</em> intentionally constructed to the same standard cord length (~66 cm). The three highlighted anomalies below are the highest-leverage physical checkpoints to resolve (1) vs. (2):
    </div>
    <div class="checklist">
      <div class="chk-card">
        <strong>Checkpoint 1 · Aligned #5 (28 ↔ 820)</strong>
        <code>KH0121 p5 = 28</code> (57.5 cm) vs. <code>KH0473 p26 = 820</code> (57.0 cm, <code>|Δlen| = 0.5 cm</code>). Nearly identical cord length with transposed/shifted decade reading—check knot tiers physically.
      </div>
      <div class="chk-card">
        <strong>Checkpoint 2 · Aligned #7 (610 ↔ 66)</strong>
        <code>KH0121 p7 = 610</code> (63.0 cm) vs. <code>KH0473 p24 = 66</code> (57.0 cm, <code>|Δlen| = 6.0 cm</code>). Both knot value and length diverge—check whether a lower knot cluster is missing or re-read.
      </div>
      <div class="chk-card">
        <strong>Checkpoint 3 · Unpaired Cord KH0473 p13</strong>
        <code>KH0473</code> has <strong>30</strong> pendants vs. <strong>29</strong> in <code>KH0121</code>: reversed cord <code>p13</code> (shown below between aligned #17 and #18) is an unaligned <code>0 cm</code> broken stub with no counterpart in <code>KH0121</code>.
      </div>
    </div>
    <div class="table-scroll">
      <table class="clean" id="revdupTable"></table>
    </div>
  </section>

  <details class="hashes">
    <summary>Source CSV SHA-256 Checksums &amp; Reproducible Build Provenance</summary>
    <p style="margin:8px 0 6px;">Generated deterministically by <code>scripts/build_berlin_viewer.py</code> from frozen <code>v1.0.1</code> tables in <code>results/</code> (derived from OKR v2.1.0, DOI <a href="https://doi.org/10.5281/zenodo.18025748" target="_blank" rel="noopener">10.5281/zenodo.18025748</a>):</p>
    <ul style="margin:4px 0 0;padding-left:18px;">
      <li><code>results/phase2c_berlin_triptych_cells.csv</code>: <code>{data['checksums']['phase2c_berlin_triptych_cells.csv']}</code></li>
      <li><code>results/phase2c_part2_va63038_check.csv</code>: <code>{data['checksums']['phase2c_part2_va63038_check.csv']}</code></li>
      <li><code>results/phase2c_reversed_duplicate_kh0121_kh0473.csv</code>: <code>{data['checksums']['phase2c_reversed_duplicate_kh0121_kh0473.csv']}</code></li>
    </ul>
  </details>

  <footer>
    Data derived from the Open Khipu Repository (OKR v2.1.0, <a href="https://doi.org/10.5281/zenodo.18025748" target="_blank" rel="noopener">DOI 10.5281/zenodo.18025748</a>)
    and Khipu Field Guide Excel workbooks (pinned commit <code>167b8df</code>) ·
    Literature cross-check: K. Thompson <em>Khipu Bibliography</em> (<a href="https://doi.org/10.26188/25661322" target="_blank" rel="noopener">DOI 10.26188/25661322</a>) ·
    Code Apache-2.0, Derived Visuals CC-BY-4.0 ·
    <a href="https://github.com/Disentangle-Lab/khipu-semantic-alignment/releases/tag/v1.0.3" target="_blank" rel="noopener">Disentangle-Lab/khipu-semantic-alignment (v1.0.3)</a>
  </footer>
</div>
<div id="toast" class="toast" role="status" aria-live="polite"></div>

<script>
const DATA = {json.dumps(data, separators=(",", ":"))};

const FIBER_COLOR = {{
  "W": "#f5f2ea",
  "LB": "#c89f72",
  "RB": "#9c563a",
  "PR": "#8d4739",
  "RL": "#b56952",
  "YG": "#b5a659",
  "GG": "#84915f",
  "BG": "#6e7a5e",
  "YB": "#b58b4c",
  "AB": "#9c7447",
  "PB": "#7d5b3b",
  "LG": "#b9ba9f",
  "MB": "#6a4a33",
  "KB": "#4a3324",
  "HB": "#5a3c29",
  "0G": "#777c72"
}};

function primarySwatch(code) {{
  if (!code) return "#cccccc";
  const base = code.split(/[:(/]/)[0].trim();
  return FIBER_COLOR[base] || "#a89882";
}}

let activeTab = "part1";
let activeFilter = "all";
let activeMode = "values";
let showSpacers = true;
let highlightSlot4 = false;
let selectedCellKey = null;
let lastInspectedKey = null;

function cellClass(c) {{
  if (c.ex === 1) return c.av === 0 ? "exact-zero" : "exact";
  return Math.abs(c.d) <= 10 ? "near" : "far";
}}

function passesFilter(c) {{
  if (highlightSlot4 && activeTab === "part1") {{
    return c.s === 4 && c.g >= 1 && c.g <= 6;
  }}
  if (activeFilter === "all") return true;
  if (activeFilter === "exact") return c.ex === 1;
  if (activeFilter === "nz-exact") return c.ex === 1 && c.av > 0;
  if (activeFilter === "diff") return c.ex === 0;
  return true;
}}

function cellSym(c) {{
  if (c.ex === 1) return c.av === 0 ? "0=" : "=";
  return Math.abs(c.d) <= 10 ? "Δ" : "≠";
}}

function cellHtml(c) {{
  const sym = `<span class="sym-badge" aria-hidden="true">${{cellSym(c)}}</span>`;
  if (activeMode === "values") {{
    if (c.ex === 1) return `<span class="c-main">${{sym}}${{c.av}}</span><span class="c-sub">exact (= ${{c.bv}})</span>`;
    const sign = c.d > 0 ? `+${{c.d}}` : `${{c.d}}`;
    return `<span class="c-main">${{sym}}${{c.av}} ↔ ${{c.bv}}</span><span class="c-sub">Δ ${{sign}}</span>`;
  }}
  if (activeMode === "diff") {{
    if (c.ex === 1) return `<span class="c-main">${{sym}}0</span><span class="c-sub">val=${{c.av}}</span>`;
    const sign = c.d > 0 ? `+${{c.d}}` : `${{c.d}}`;
    return `<span class="c-main">${{sym}}${{sign}}</span><span class="c-sub">${{c.av}} ↔ ${{c.bv}}</span>`;
  }}
  if (activeMode === "lengths") {{
    const al = c.al !== null ? c.al.toFixed(1) : "—";
    const bl = c.bl !== null ? c.bl.toFixed(1) : "—";
    const dl = (c.al !== null && c.bl !== null) ? (c.bl - c.al).toFixed(1) : "—";
    return `<span class="c-main">${{sym}}${{al}} / ${{bl}}</span><span class="c-sub">cm (Δ ${{dl}})</span>`;
  }}
  if (activeMode === "colors") {{
    const acShort = c.ac.length > 8 ? c.ac.slice(0, 8) + "…" : c.ac;
    const bcShort = c.bc.length > 8 ? c.bc.slice(0, 8) + "…" : c.bc;
    return `<span class="c-main">${{sym}}<span class="fiber-dot" style="background:${{primarySwatch(c.ac)}}"></span>${{acShort}}</span><span class="c-sub"><span class="fiber-dot" style="background:${{primarySwatch(c.bc)}}"></span>${{bcShort}}</span>`;
  }}
  if (activeMode === "subs") {{
    return `<span class="c-main">${{sym}}${{c.as}} / ${{c.bs}}</span><span class="c-sub">A / ${{activeTab === "part1" ? "B" : "C"}} subs</span>`;
  }}
  return "";
}}

function renderInspector(c) {{
  const otherLabel = activeTab === "part1" ? "Khipu B (VA 63038 b)" : "Khipu C (VA 63038(B))";
  const khipuAGroup = activeTab === "part1" ? c.g : c.g + 24;
  const badge = c.ex === 1
    ? (c.av === 0
        ? `<span class="pill" style="background:var(--zero-bg);color:var(--zero-ink);border-color:var(--zero-bd);">Zero Match (0 = 0)</span>`
        : `<span class="pill" style="background:var(--exact-bg);color:var(--exact-ink);border-color:var(--exact-bd);">Non-Zero Exact Match</span>`)
    : `<span class="pill warn">Value Difference (B/C − A = ${{c.d > 0 ? "+" + c.d : c.d}})</span>`;

  const maxLen = Math.max(c.al || 0, c.bl || 0, 85);
  const alPct = c.al ? Math.min(100, (c.al / maxLen) * 100).toFixed(1) : 0;
  const blPct = c.bl ? Math.min(100, (c.bl / maxLen) * 100).toFixed(1) : 0;

  document.getElementById("inspHint").classList.add("hidden");
  const body = document.getElementById("inspBody");
  body.classList.remove("hidden");
  body.innerHTML = `
    <div style="margin-bottom:8px;">${{badge}}</div>
    <div style="font-size:13px;font-weight:700;margin-bottom:6px;">
      Khipu A Group ${{khipuAGroup}} · ${{activeTab === "part1" ? "Khipu B" : "Khipu C"}} Group ${{c.g}} · Slot ${{c.s}}
    </div>
    <div class="kv-grid">
      <div class="kv-box">
        <div class="k">Khipu A (VA 42518)</div>
        <div class="v">${{c.av}}</div>
        <div class="s">Cord <code>p${{c.ap}}</code> · ${{c.as}} sub(s)</div>
        <div class="s"><span class="fiber-dot" style="background:${{primarySwatch(c.ac)}}"></span><code>${{c.ac}}</code></div>
      </div>
      <div class="kv-box">
        <div class="k">${{otherLabel}}</div>
        <div class="v">${{c.bv}}</div>
        <div class="s">Cord <code>p${{c.bp}}</code> · ${{c.bs}} sub(s)</div>
        <div class="s"><span class="fiber-dot" style="background:${{primarySwatch(c.bc)}}"></span><code>${{c.bc}}</code></div>
      </div>
    </div>
    <div style="margin-top:10px;font-size:12px;">
      <strong>Physical Cord Length Comparison</strong>
      <div style="display:flex;justify-content:space-between;margin-top:4px;">
        <span>Khipu A (<code>VA 42518</code>)</span><strong>${{c.al !== null ? c.al.toFixed(1) + " cm" : "n/a"}}</strong>
      </div>
      <div class="bar-track"><div class="bar-fill" style="width:${{alPct}}%;background:#1d5b54;"></div></div>
      <div style="display:flex;justify-content:space-between;">
        <span>${{otherLabel.split(" ")[0] + " " + otherLabel.split(" ")[1]}}</span><strong>${{c.bl !== null ? c.bl.toFixed(1) + " cm" : "n/a"}}</strong>
      </div>
      <div class="bar-track"><div class="bar-fill" style="width:${{blPct}}%;background:#d98a2b;"></div></div>
    </div>
  `;
}}

function renderMatrix() {{
  const rows = DATA[activeTab];
  const byKey = new Map();
  rows.forEach(c => byKey.set(`${{c.g}}-${{c.s}}`, c));
  const spacers = DATA.spacers[activeTab];
  const spacerAfterSlot = activeTab === "part1" ? 2 : 3;

  // Callout visibility
  document.getElementById("patternCallout").classList.toggle("hidden", activeTab !== "part1");
  document.getElementById("toggleSlot4Pattern").classList.toggle("hidden", activeTab !== "part1");
  document.getElementById("colorCallout").classList.toggle("hidden", activeMode !== "colors");

  const slotNzTotal = [0,0,0,0,0];
  const slotNzExact = [0,0,0,0,0];
  const slotZeroExact = [0,0,0,0,0];
  const slotTotal = [0,0,0,0,0];
  const slotAllExact = [0,0,0,0,0];
  rows.forEach(c => {{
    const i = c.s - 1;
    slotTotal[i]++;
    if (c.ex === 1) slotAllExact[i]++;
    if (c.av > 0 || c.bv > 0) {{
      slotNzTotal[i]++;
      if (c.ex === 1) slotNzExact[i]++;
    }} else if (c.ex === 1) {{
      slotZeroExact[i]++;
    }}
  }});

  let thead = `<thead><tr><th class="row-hdr">Group</th>`;
  for (let s = 1; s <= 5; s++) {{
    thead += `<th>Slot ${{s}}</th>`;
    if (showSpacers && s === spacerAfterSlot) {{
      thead += `<th class="spacer-hdr">Unaligned<br/>0-Spacer</th>`;
    }}
  }}
  thead += `</tr></thead>`;

  let tbody = "<tbody>";
  for (let g = 1; g <= 21; g++) {{
    const khipuAG = activeTab === "part1" ? g : g + 24;
    const label = activeTab === "part1" ? `G${{g}}` : `A:G${{khipuAG}} / #${{g}}`;
    tbody += `<tr><th class="row-hdr">${{label}}</th>`;
    for (let s = 1; s <= 5; s++) {{
      const key = `${{g}}-${{s}}`;
      const c = byKey.get(key);
      if (!c) {{
        // Explicit unaligned G1 S1 (absent in Khipu A; unaligned p1 in Khipu B)
        tbody += `<td class="cell unaligned" title="Absent in Khipu A; Khipu B cord p1 is unaligned (excluded from denominator)"><span class="c-main">Unaligned</span><span class="c-sub">A:— · B:p1</span></td>`;
      }} else {{
        const cls = cellClass(c);
        const dim = passesFilter(c) ? "" : " dim";
        const sel = selectedCellKey === key ? " selected" : "";
        const pat = (activeTab === "part1" && c.s === 4 && c.g >= 1 && c.g <= 6) ? " pattern-ring" : "";
        const aria = `Group ${{g}} Slot ${{s}}: Khipu A value ${{c.av}} vs ${{activeTab === "part1" ? "Khipu B" : "Khipu C"}} value ${{c.bv}}, diff ${{c.d}}`;
        tbody += `<td class="cell ${{cls}}${{dim}}${{sel}}${{pat}}" data-key="${{key}}" tabindex="0" role="button" aria-label="${{aria}}">${{cellHtml(c)}}</td>`;
      }}
      if (showSpacers && s === spacerAfterSlot) {{
        const sp = spacers[String(g)];
        if (sp !== undefined) {{
          tbody += `<td class="cell unaligned" title="Unaligned structural 0-spacer cord p${{sp}} in ${{activeTab === 'part1' ? 'Khipu B' : 'Khipu C'}}"><span class="c-main">p${{sp}} = 0</span><span class="c-sub">spacer</span></td>`;
        }} else {{
          tbody += `<td class="cell unaligned" style="opacity:0.45;"><span class="c-main">—</span><span class="c-sub">no spacer</span></td>`;
        }}
      }}
    }}
    tbody += "</tr>";
  }}
  tbody += "</tbody>";

  let tfoot = `<tfoot>`;
  tfoot += `<tr class="nz-row"><td style="text-align:right;padding-right:7px;">Non-zero exact</td>`;
  for (let s = 1; s <= 5; s++) {{
    const i = s - 1;
    const pct = slotNzTotal[i] ? ((100 * slotNzExact[i]) / slotNzTotal[i]).toFixed(0) : "—";
    tfoot += `<td>${{slotNzExact[i]}}/${{slotNzTotal[i]}} (${{pct}}%)</td>`;
    if (showSpacers && s === spacerAfterSlot) tfoot += `<td>unaligned</td>`;
  }}
  tfoot += `</tr><tr><td style="text-align:right;padding-right:7px;">Zero exact (0=0)</td>`;
  for (let s = 1; s <= 5; s++) {{
    const i = s - 1;
    tfoot += `<td>${{slotZeroExact[i]}} zero(s)</td>`;
    if (showSpacers && s === spacerAfterSlot) tfoot += `<td>${{Object.keys(spacers).length}} spacers</td>`;
  }}
  tfoot += `</tr><tr><td style="text-align:right;padding-right:7px;">All aligned</td>`;
  for (let s = 1; s <= 5; s++) {{
    const i = s - 1;
    const pct = ((100 * slotAllExact[i]) / slotTotal[i]).toFixed(0);
    tfoot += `<td>${{slotAllExact[i]}}/${{slotTotal[i]}} (${{pct}}%)</td>`;
    if (showSpacers && s === spacerAfterSlot) tfoot += `<td>excl.</td>`;
  }}
  tfoot += `</tr></tfoot>`;

  const tbl = document.getElementById("matrixTable");
  tbl.innerHTML = thead + tbody + tfoot;

  tbl.querySelectorAll("td.cell[data-key]").forEach(td => {{
    const key = td.dataset.key;
    const c = byKey.get(key);
    const activate = () => {{
      selectedCellKey = selectedCellKey === key ? null : key;
      lastInspectedKey = key;
      renderMatrix();
      renderInspector(c);
    }};
    td.addEventListener("mouseenter", () => {{
      if (!selectedCellKey) {{
        lastInspectedKey = key;
        renderInspector(c);
      }}
    }});
    td.addEventListener("click", activate);
    td.addEventListener("keydown", (e) => {{
      if (e.key === "Enter" || e.key === " ") {{
        e.preventDefault();
        activate();
      }}
    }});
  }});

  // Preserve previously inspected cell across filter/mode changes instead of jumping to rows[0]
  const keepKey = selectedCellKey || lastInspectedKey;
  if (keepKey && byKey.has(keepKey)) {{
    renderInspector(byKey.get(keepKey));
  }} else if (rows.length > 0) {{
    lastInspectedKey = `${{rows[0].g}}-${{rows[0].s}}`;
    renderInspector(rows[0]);
  }}
}}

function renderPart2() {{
  const tbl = document.getElementById("part2Table");
  let html = `<thead><tr>
    <th>Check</th>
    <th>Target</th>
    <th>Part 2 Values</th>
    <th>Comparison / Best Window</th>
    <th class="num">Exact</th>
    <th class="num">Pearson r</th>
    <th class="num">Spearman ρ</th>
    <th class="num">Sum / Mean |Rel Err|</th>
    <th>Note</th>
  </tr></thead><tbody>`;
  DATA.part2.forEach(r => {{
    const badge = r.is_internal
      ? `<span class="pill" style="background:var(--exact-bg);color:var(--exact-ink);border-color:var(--exact-bd);">ρ = ${{r.spearman_rho.toFixed(3)}}</span>`
      : `<span class="pill warn">Absent (${{r.exact_matches}}/${{r.n_cells}})</span>`;
    const errTxt = r.is_internal
      ? `${{r.sum_rel_err_pct > 0 ? "+" : ""}}${{r.sum_rel_err_pct.toFixed(1)}}% / ${{r.mean_abs_rel_err_pct.toFixed(1)}}%`
      : "—";
    html += `<tr>
      <td><code>${{r.check}}</code></td>
      <td>${{r.target_khipu}}</td>
      <td><code>${{r.part2_vals}}</code></td>
      <td><code>${{r.comparison_vals}}</code></td>
      <td class="num">${{r.exact_matches}} / ${{r.n_cells}}</td>
      <td class="num">${{Number(r.pearson_r).toFixed(3)}}</td>
      <td class="num">${{badge}}</td>
      <td class="num">${{errTxt}}</td>
      <td>${{r.note}}</td>
    </tr>`;
  }});
  html += "</tbody>";
  tbl.innerHTML = html;
}}

function renderRevDup() {{
  const tbl = document.getElementById("revdupTable");
  let html = `<thead><tr>
    <th class="num">#</th>
    <th class="num">KH0121 Ord</th>
    <th class="num">KH0121 Val</th>
    <th class="num">KH0473 Ord (rev)</th>
    <th class="num">KH0473 Val (rev)</th>
    <th>Status</th>
    <th>Physical Length Parity (cm)</th>
    <th class="num">|Δlen|</th>
  </tr></thead><tbody>`;
  DATA.revdup.forEach(r => {{
    if (r.unaligned) {{
      html += `<tr class="unaligned-row">
        <td class="num">—</td>
        <td class="num">—</td>
        <td class="num"><em>absent</em></td>
        <td class="num"><strong>p${{r.o2}}</strong></td>
        <td class="num"><strong>0</strong></td>
        <td><span class="pill alert">Unaligned stub (museum check)</span></td>
        <td><span style="font-size:12px;">0.0 cm broken stub in KH0473 only (30 vs. 29 cords)</span></td>
        <td class="num">—</td>
      </tr>`;
      return;
    }}
    const isMajorDiff = r.ex === 0;
    const matchPill = r.ex === 1
      ? `<span class="pill" style="background:var(--exact-bg);color:var(--exact-ink);border-color:var(--exact-bd);">Exact</span>`
      : `<span class="pill alert">Discrepancy (museum check)</span>`;
    const w1 = Math.min(100, (r.l1 / 100) * 100).toFixed(1);
    const w2 = Math.min(100, (r.l2 / 100) * 100).toFixed(1);
    const barHtml = (r.l1 > 0 && r.l2 > 0) ? `
      <div class="mini-bars">
        <div class="mini-bar-row"><span style="width:42px;">${{r.l1.toFixed(1)}}</span><div class="mini-bar" style="width:${{w1}}%;background:#1d5b54;"></div></div>
        <div class="mini-bar-row"><span style="width:42px;">${{r.l2.toFixed(1)}}</span><div class="mini-bar" style="width:${{w2}}%;background:#c75d38;"></div></div>
      </div>` : `<span style="color:var(--muted);font-size:12px;">0.0 / 0.0 (unmeasured end)</span>`;
    html += `<tr class="${{isMajorDiff ? "museum-flag" : ""}}">
      <td class="num">${{r.idx}}</td>
      <td class="num">p${{r.o1}}</td>
      <td class="num"><strong>${{r.v1}}</strong></td>
      <td class="num">p${{r.o2}}</td>
      <td class="num"><strong>${{r.v2}}</strong></td>
      <td>${{matchPill}}</td>
      <td>${{barHtml}}</td>
      <td class="num">${{r.dl.toFixed(1)}} cm</td>
    </tr>`;
  }});
  html += "</tbody>";
  tbl.innerHTML = html;
}}

function switchTab(tab) {{
  activeTab = tab;
  selectedCellKey = null;
  lastInspectedKey = null;
  highlightSlot4 = false;
  document.getElementById("toggleSlot4Pattern").classList.remove("active");
  document.getElementById("toggleSlot4Pattern").setAttribute("aria-pressed", "false");
  document.querySelectorAll(".tab-btn").forEach(b => b.classList.toggle("active", b.dataset.tab === tab));
  document.getElementById("matrixView").classList.toggle("hidden", tab !== "part1" && tab !== "part3");
  document.getElementById("part2View").classList.toggle("hidden", tab !== "part2");
  document.getElementById("revdupView").classList.toggle("hidden", tab !== "revdup");
  if (tab === "part1" || tab === "part3") renderMatrix();
}}

document.querySelectorAll(".tab-btn").forEach(btn => {{
  btn.addEventListener("click", () => switchTab(btn.dataset.tab));
}});
document.querySelectorAll("#filterBtns .ctrl").forEach(btn => {{
  btn.addEventListener("click", () => {{
    highlightSlot4 = false;
    document.getElementById("toggleSlot4Pattern").classList.remove("active");
    document.getElementById("toggleSlot4Pattern").setAttribute("aria-pressed", "false");
    activeFilter = btn.dataset.filter;
    document.querySelectorAll("#filterBtns .ctrl").forEach(b => b.classList.toggle("active", b === btn));
    renderMatrix();
  }});
}});
document.querySelectorAll("#modeBtns .ctrl").forEach(btn => {{
  btn.addEventListener("click", () => {{
    activeMode = btn.dataset.mode;
    document.querySelectorAll("#modeBtns .ctrl").forEach(b => b.classList.toggle("active", b === btn));
    renderMatrix();
  }});
}});
document.getElementById("toggleSpacers").addEventListener("click", (e) => {{
  showSpacers = !showSpacers;
  e.currentTarget.classList.toggle("active", showSpacers);
  e.currentTarget.setAttribute("aria-pressed", String(showSpacers));
  renderMatrix();
}});
document.getElementById("toggleSlot4Pattern").addEventListener("click", (e) => {{
  highlightSlot4 = !highlightSlot4;
  e.currentTarget.classList.toggle("active", highlightSlot4);
  e.currentTarget.setAttribute("aria-pressed", String(highlightSlot4));
  renderMatrix();
}});

function showToast(msg) {{
  const t = document.getElementById("toast");
  t.textContent = msg;
  t.classList.add("show");
  clearTimeout(window._toastTimer);
  window._toastTimer = setTimeout(() => t.classList.remove("show"), 2600);
}}

function downloadBlob(filename, content, mime) {{
  const blob = new Blob([content], {{ type: mime }});
  const url = URL.createObjectURL(blob);
  const a = document.createElement("a");
  a.href = url;
  a.download = filename;
  document.body.appendChild(a);
  a.click();
  a.remove();
  URL.revokeObjectURL(url);
}}

function exportVisibleCsv() {{
  let csv = "";
  let fname = `berlin_${{activeTab}}.csv`;
  if (activeTab === "part1" || activeTab === "part3") {{
    const hdr = ["triptych_half","group_idx","slot_idx","khipuA_pnum","khipuA_val","khipuA_col","khipuA_len_cm","khipuA_subs","copy_pnum","copy_val","copy_col","copy_len_cm","copy_subs","diff","exact_match"];
    csv = hdr.join(",") + "\\n" + DATA[activeTab].map(c =>
      [c.half,c.g,c.s,c.ap,c.av,`"${{c.ac}}"`,c.al??"",c.as,c.bp,c.bv,`"${{c.bc}}"`,c.bl??"",c.bs,c.d,c.ex].join(",")
    ).join("\\n");
  }} else if (activeTab === "part2") {{
    const hdr = ["check","target_khipu","part2_vals","comparison_vals","exact_matches","n_cells","pearson_r","spearman_rho"];
    csv = hdr.join(",") + "\\n" + DATA.part2.map(r =>
      [`"${{r.check}}"`,`"${{r.target_khipu}}"`,`"${{r.part2_vals}}"`,`"${{r.comparison_vals}}"`,r.exact_matches,r.n_cells,r.pearson_r,r.spearman_rho??""].join(",")
    ).join("\\n");
  }} else {{
    const hdr = ["aligned_idx","kh0121_ord","kh0121_val","kh0121_len_cm","kh0473_ord_rev","kh0473_val_rev","kh0473_len_cm_rev","val_exact","len_abs_diff_cm","unaligned"];
    csv = hdr.join(",") + "\\n" + DATA.revdup.map(r =>
      [r.idx??"",r.o1??"",r.v1??"",r.l1??"",r.o2??"",r.v2??"",r.l2??"",r.ex,r.dl??"",r.unaligned?1:0].join(",")
    ).join("\\n");
  }}
  downloadBlob(fname, csv, "text/csv;charset=utf-8");
  showToast(`Exported ${{fname}}`);
}}

function exportVisibleSvg() {{
  if (activeTab === "part1" || activeTab === "part3") {{
    const rows = DATA[activeTab];
    const byKey = new Map();
    rows.forEach(c => byKey.set(`${{c.g}}-${{c.s}}`, c));
    const cellW = 128, cellH = 34, hdrW = 88, topH = 56;
    const cols = 5, nGroups = 21;
    const W = hdrW + cols * cellW + 24;
    const H = topH + nGroups * cellH + 36;
    const title = activeTab === "part1" ? "Berlin Triptych Part 1: KH0192 (VA 42518) vs KH0470 (VA 63038(B))" : "Berlin Triptych Part 3: KH0192 (VA 42518) vs KH0469 (VA 63038(A))";
    const fillMap = {{ exact: "#dff2ec", "exact-zero": "#eef2f3", near: "#fff3da", far: "#fde4e1" }};
    const strokeMap = {{ exact: "#6ab5a4", "exact-zero": "#c2ccd0", near: "#e0a742", far: "#d6685b" }};
    let parts = [`<svg xmlns="http://www.w3.org/2000/svg" width="${{W}}" height="${{H}}" viewBox="0 0 ${{W}} ${{H}}" font-family="Inter,Arial,sans-serif">`,
      `<rect width="${{W}}" height="${{H}}" fill="#faf8f4"/>`,
      `<text x="14" y="24" font-size="13" font-weight="700" fill="#1e2328">${{title}} (mode: ${{activeMode}})</text>`,
      `<text x="14" y="40" font-size="10" fill="#555e67">Disentangle Lab · DOI 10.5281/zenodo.24610674 (v1.0.3) · OKR v2.1.0</text>`];
    for (let s = 1; s <= 5; s++) {{
      parts.push(`<text x="${{hdrW + (s-1)*cellW + cellW/2}}" y="${{topH-6}}" font-size="11" font-weight="700" text-anchor="middle" fill="#555e67">Slot ${{s}}</text>`);
    }}
    for (let g = 1; g <= nGroups; g++) {{
      const y = topH + (g - 1) * cellH;
      const glbl = activeTab === "part1" ? `G${{g}}` : `A:G${{g+24}}/#${{g}}`;
      parts.push(`<text x="${{hdrW - 8}}" y="${{y + 21}}" font-size="10.5" font-weight="700" text-anchor="end" fill="#555e67">${{glbl}}</text>`);
      for (let s = 1; s <= 5; s++) {{
        const x = hdrW + (s - 1) * cellW;
        const c = byKey.get(`${{g}}-${{s}}`);
        if (!c) {{
          parts.push(`<rect x="${{x+2}}" y="${{y+2}}" width="${{cellW-4}}" height="${{cellH-4}}" rx="5" fill="#eeeae0" stroke="#c8c0b0" stroke-dasharray="3,2"/>`);
          parts.push(`<text x="${{x+cellW/2}}" y="${{y+21}}" font-size="10" text-anchor="middle" fill="#6b6356">Unaligned</text>`);
        }} else {{
          const cls = cellClass(c);
          const sym = cellSym(c);
          const txt = c.ex === 1 ? `${{sym}} ${{c.av}}` : `${{sym}} ${{c.av}}→${{c.bv}} (${{c.d>0?"+"+c.d:c.d}})`;
          parts.push(`<rect x="${{x+2}}" y="${{y+2}}" width="${{cellW-4}}" height="${{cellH-4}}" rx="5" fill="${{fillMap[cls]}}" stroke="${{strokeMap[cls]}}"/>`);
          parts.push(`<text x="${{x+cellW/2}}" y="${{y+21}}" font-size="10.5" font-weight="600" text-anchor="middle" fill="#1e2328">${{txt}}</text>`);
        }}
      }}
    }}
    parts.push(`</svg>`);
    downloadBlob(`berlin_${{activeTab}}_${{activeMode}}.svg`, parts.join("\\n"), "image/svg+xml;charset=utf-8");
    showToast(`Exported berlin_${{activeTab}}_${{activeMode}}.svg`);
  }} else {{
    showToast("Switch to Part 1 or Part 3 to export the alignment matrix as SVG (CSV works on all tabs).");
  }}
}}

function citeCurrentView() {{
  const url = new URL(window.location.href);
  url.searchParams.set("tab", activeTab);
  url.searchParams.set("mode", activeMode);
  window.history.replaceState(null, "", url.toString());
  const cite = `Contreras, M. (2026). Putative Berlin Split-Ledger Khipu Triptych — Interactive Cell Viewer (v1.0.3, view: ${{activeTab}}/${{activeMode}}). Disentangle Lab. Zenodo Concept DOI: https://doi.org/10.5281/zenodo.24610674 (v1.0.3: https://doi.org/10.5281/zenodo.24766102). Permalink: ${{url.toString()}}`;
  if (navigator.clipboard && navigator.clipboard.writeText) {{
    navigator.clipboard.writeText(cite).then(() => showToast("Citation copied to clipboard!"));
  }} else {{
    window.prompt("Copy citation:", cite);
  }}
}}

document.getElementById("btnExportCsv").addEventListener("click", exportVisibleCsv);
document.getElementById("btnExportSvg").addEventListener("click", exportVisibleSvg);
document.getElementById("btnCiteView").addEventListener("click", citeCurrentView);

// Restore tab/mode from URL query if present
(function restoreFromUrl() {{
  const p = new URLSearchParams(window.location.search);
  const t = p.get("tab");
  const m = p.get("mode");
  if (m && ["values","diff","lengths","colors","subs"].includes(m)) {{
    activeMode = m;
    document.querySelectorAll("#modeBtns .ctrl").forEach(b => b.classList.toggle("active", b.dataset.mode === m));
  }}
  if (t && ["part1","part3","part2","revdup"].includes(t)) {{
    switchTab(t);
    return;
  }}
  renderMatrix();
}})();
renderPart2();
renderRevDup();
</script>
</body>
</html>
"""


def main() -> None:
    data = build_data()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(render_html(data), encoding="utf-8")
    print(f"Generated {OUT} ({OUT.stat().st_size:,} bytes)")
    print("Source CSV SHA-256 digests:")
    for k, v in data["checksums"].items():
        print(f"  {k}: {v}")
    print("Summaries:", data["summary"])


if __name__ == "__main__":
    main()
