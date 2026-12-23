"""Step 10 -- figures.

Palette follows the project's data-viz rules and was validated with the checker
rather than chosen by eye:

  scatter (all-pairs)   #2a78d6 #eb6834 #1baf7a   PASS
  stacked bars (adj.)   + #eda100                 PASS
  heatmap ordinal       #86b6ef -> #2a78d6        PASS

Three slot colors sit below 3:1 on the light surface, so the relief rule applies:
every figure ships direct labels and writes its underlying table next to it as TSV.

Colour encodes *role* (study / intermediate / control), never genome size -- size is
already the x-axis on F2 and F5, and re-encoding it in colour would spend the channel
on information the axis already carries.

Usage:
    python -I scripts/10_figures.py
"""
from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
from common import FIGURES, TABLES, log, read_tsv  # noqa: E402
from decoding import decode_capacity, sense_codons  # noqa: E402

SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK2 = "#52514e"
GRID = "#e3e2de"

STUDY, CONTROL, INTERMED = "#2a78d6", "#eb6834", "#1baf7a"
L_COLORS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100"]
CELL = {"cognate": "#86b6ef", "wobble": "#2a78d6", "none": "#d03b3b",
        "unused": "#f0efec"}

ROLE = {"A": ("Reduced symbiont", STUDY, "o"),
        "B": ("Reduced symbiont", STUDY, "o"),
        "C": ("Intermediate", INTERMED, "s"),
        "D": ("Free-living control", CONTROL, "^"),
        "E": ("Artifact control", INK2, "x")}


def style(ax, title: str, xlabel: str, ylabel: str) -> None:
    ax.set_facecolor(SURFACE)
    ax.set_title(title, color=INK, fontsize=12, loc="left", pad=12)
    ax.set_xlabel(xlabel, color=INK2, fontsize=9)
    ax.set_ylabel(ylabel, color=INK2, fontsize=9)
    ax.tick_params(colors=INK2, labelsize=8)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(GRID)
    ax.grid(True, color=GRID, lw=0.6, alpha=0.8)
    ax.set_axisbelow(True)


def save(fig, name: str, rows: list[dict] | None = None) -> None:
    out = FIGURES / f"{name}.png"
    fig.savefig(out, dpi=200, facecolor=SURFACE, bbox_inches="tight")
    plt.close(fig)
    log(f"  {out.name}")
    if rows:
        t = FIGURES / f"{name}_data.tsv"
        with open(t, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t",
                               extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)


def fnum(r: dict, k: str, default=0.0) -> float:
    try:
        return float(r[k])
    except (KeyError, ValueError, TypeError):
        return default


def fig2_trna_vs_size(rows):
    fig, ax = plt.subplots(figsize=(7.5, 5), facecolor=SURFACE)
    seen = set()
    for r in rows:
        label, color, marker = ROLE.get(r["tier"], ROLE["C"])
        bp = fnum(r, "genome_bp")
        if bp <= 0:
            continue
        ax.scatter(bp / 1e6, fnum(r, "n_trna_all"), c=color, marker=marker,
                   s=52, alpha=0.85, edgecolors=SURFACE, linewidths=1.2,
                   label=label if label not in seen else None, zorder=3)
        seen.add(label)
    for r in rows:
        if r["tier"] == "A":
            ax.annotate(r["organism"].replace("Candidatus ", "")[:18],
                        (fnum(r, "genome_bp") / 1e6, fnum(r, "n_trna_all")),
                        textcoords="offset points", xytext=(7, -3),
                        fontsize=7.5, color=INK2)
    ax.set_xscale("log")
    style(ax, "tRNA repertoire shrinks with the genome",
          "Genome size (Mb, log scale)", "tRNA genes detected")
    ax.legend(frameon=False, fontsize=8, labelcolor=INK2, loc="lower right")
    save(fig, "F2_trna_vs_genome_size", rows)


def fig3_codon_heatmap(rows, trna_rows, gene_rows):
    """Genomes x sense codons: cognate / wobble-only / undecodable."""
    by_acc_trna = {}
    for t in trna_rows:
        by_acc_trna.setdefault(t["accession"], []).append(
            (t["isotype"], t["anticodon"]))
    present = {}
    for g in gene_rows:
        if g["call"] == "confident":
            present.setdefault(g["accession"], set()).add(g["gene"])

    rows = sorted(rows, key=lambda r: -fnum(r, "L1_hard_whole_all"))
    codons = sense_codons(11)
    grid, labels = [], []
    for r in rows:
        acc = r["accession"]
        table = int(r["transl_table"])
        trnas = by_acc_trna.get(acc, [])
        enz = present.get(acc, set())
        strict = decode_capacity(trnas, table=table, permissive=False, enzymes=enz)
        perm = decode_capacity(trnas, table=table, permissive=True, enzymes=enz)
        row = []
        for c in codons:
            if c not in perm:
                row.append(CELL["unused"])
            elif strict.get(c):
                row.append(CELL["cognate"])
            elif perm.get(c):
                row.append(CELL["wobble"])
            else:
                row.append(CELL["none"])
        grid.append(row)
        labels.append(r["organism"].replace("Candidatus ", "")[:30])

    fig, ax = plt.subplots(
        figsize=(13, max(2.2, 0.42 * len(grid) + 1.6)), facecolor=SURFACE)
    for y, row in enumerate(grid):
        for x, color in enumerate(row):
            ax.add_patch(plt.Rectangle((x, y), 0.92, 0.88, color=color, lw=0))
    ax.set_xlim(0, len(codons))
    ax.set_ylim(len(grid), 0)
    ax.set_xticks([i + 0.46 for i in range(len(codons))])
    ax.set_xticklabels(codons, rotation=90, fontsize=6, color=INK2,
                       family="monospace")
    ax.set_yticks([i + 0.44 for i in range(len(labels))])
    ax.set_yticklabels(labels, fontsize=8, color=INK)
    ax.set_facecolor(SURFACE)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0)
    # Title sits clear above the legend strip; pad is in points, so it has to grow
    # with the legend that sits between the title and the axes.
    ax.set_title("Which codons can each genome actually read?",
                 color=INK, fontsize=12, loc="left", pad=42)
    ax.legend(handles=[
        Patch(facecolor=CELL["cognate"], label="cognate tRNA (strict pairing)"),
        Patch(facecolor=CELL["wobble"], label="wobble / superwobble only"),
        Patch(facecolor=CELL["none"], label="no decoder (hard gap)"),
        Patch(facecolor=CELL["unused"], label="not a sense codon in this code"),
    ], frameon=False, fontsize=8, labelcolor=INK2, ncol=4,
        loc="lower left", bbox_to_anchor=(0, 1.005))
    save(fig, "F3_codon_decodability", rows)


def fig4_layers(rows):
    rows = sorted(rows, key=lambda r: -fnum(r, "composite"))[:25]
    names = [r["organism"].replace("Candidatus ", "")[:30] for r in rows]
    layers = [("L1 decoding", "L1_hard_whole_all"), ("L2 charging", "L2"),
              ("L3 modification", "L3"), ("L4 maturation", "L4")]
    fig, ax = plt.subplots(
        figsize=(9, max(3, 0.34 * len(rows) + 1.8)), facecolor=SURFACE)
    left = [0.0] * len(rows)
    for (label, key), color in zip(layers, L_COLORS):
        vals = [fnum(r, key) for r in rows]
        ax.barh(names, vals, left=left, color=color, label=label, height=0.68,
                edgecolor=SURFACE, linewidth=2)   # 2px surface gap between fills
        left = [a + b for a, b in zip(left, vals)]
    for y, tot in enumerate(left):
        ax.text(tot + 0.03, y, f"{tot:.2f}", va="center", fontsize=7.5, color=INK2)
    ax.invert_yaxis()
    style(ax, "Which layer of the translation apparatus is missing",
          "Summed gap across layers (each 0-1)", "")
    ax.legend(frameon=False, fontsize=8, labelcolor=INK2, ncol=4,
              loc="lower right")
    save(fig, "F4_layer_breakdown", rows)


def fig5_residuals(rows, outliers):
    study = [r for r in rows if r["tier"] in ("A", "B", "C")
             and fnum(r, "n_cds") > 0]
    floor = max((fnum(r, "L1_hard_whole_all") for r in rows
                 if r["tier"] == "E"), default=0.0)
    fig, ax = plt.subplots(figsize=(7.5, 5), facecolor=SURFACE)

    if floor > 0:
        ax.axhspan(0, floor, color=GRID, alpha=0.9, zorder=1)
        ax.text(0.99, floor, " artifact floor (fragmented control)",
                transform=ax.get_yaxis_transform(), ha="right", va="bottom",
                fontsize=8, color=INK2)

    seen = set()
    for r in rows:
        if fnum(r, "n_cds") <= 0:
            continue
        label, color, marker = ROLE.get(r["tier"], ROLE["C"])
        ax.scatter(fnum(r, "n_cds"), fnum(r, "L1_hard_whole_all"), c=color,
                   marker=marker, s=52, alpha=0.85, edgecolors=SURFACE,
                   linewidths=1.2, label=label if label not in seen else None,
                   zorder=3)
        seen.add(label)

    if len(study) >= 5:
        xs = [math.log10(fnum(r, "n_cds")) for r in study]
        ys = [fnum(r, "L1_hard_whole_all") for r in study]
        n = len(xs)
        mx, my = sum(xs) / n, sum(ys) / n
        sxx = sum((x - mx) ** 2 for x in xs)
        slope = (sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx) if sxx else 0
        icpt = my - slope * mx
        gx = [min(xs), max(xs)]
        ax.plot([10 ** v for v in gx], [slope * v + icpt for v in gx],
                color=INK2, lw=2, ls="--", zorder=2,
                label="fit: gap ~ log10(CDS)")

    for r in outliers[:8]:
        if int(r.get("outlier", 0) or 0):
            ax.annotate(r["organism"].replace("Candidatus ", "")[:20],
                        (fnum(r, "n_cds"), fnum(r, "L1_hard_whole_all")),
                        textcoords="offset points", xytext=(7, 4),
                        fontsize=7.5, color=INK)

    ax.set_xscale("log")
    style(ax, "Decoding gap against genome reduction, with the artifact floor",
          "Protein-coding genes (log scale)", "Hard decoding gap (PERMISSIVE rules)")
    ax.legend(frameon=False, fontsize=8, labelcolor=INK2, loc="upper right")
    save(fig, "F5_gap_vs_reduction", rows)


def main() -> None:
    rows = read_tsv(TABLES / "gap_scores.tsv")
    trna_rows = read_tsv(TABLES / "trna_calls.tsv")
    gene_rows = read_tsv(TABLES / "gene_calls_resolved.tsv")
    p = TABLES / "outliers.tsv"
    outliers = read_tsv(p) if p.exists() else []

    # Plasmid-only assembly records score L1 = L2 = 1.00 because they encode no
    # translation apparatus at all (07_gap_score.ribosome_intact). Left in, they
    # take every top slot in F4, put a row of points at gap = 1.0 in F5 and steepen
    # its fit -- a figure of a sequencing-database artifact, not of biology.
    # Tier F is scored but out of scope for every figure: it is there to show how
    # far bacterial models travel, not to sit on an axis of reduced bacteria.
    dropped = [r for r in rows
               if not int(r.get("ribosome_intact", 1) or 0)
               or r["tier"] in ("F", "G")]
    rows = [r for r in rows
            if int(r.get("ribosome_intact", 1) or 0)
            and r["tier"] not in ("F", "G")]
    if dropped:
        log(f"excluded {len(dropped)} record(s) with no ribosome "
            "(plasmid-only assemblies)")
    log(f"figures from {len(rows)} genomes")

    fig2_trna_vs_size(rows)
    fig3_codon_heatmap(rows, trna_rows, gene_rows)
    fig4_layers(rows)
    fig5_residuals(rows, outliers)
    log(f"figures written to {FIGURES}")


if __name__ == "__main__":
    main()
