#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""Replot the existing KEGG enrichment result in a reference-style bubble plot.

The script does not recalculate enrichment statistics. It reads the audited
project table ``Enrichment_results.csv`` and maps:

* x position: enrichment factor (odds ratio)
* y position: KEGG pathway
* point size: overlapping gene count
* point colour: -log10(BH-FDR)

The original PDF is preserved; publication-ready PDF, SVG and PNG files are
written to the project results directory.
"""

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd


SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_DIR = SCRIPT_DIR.parent
INPUT_CSV = PROJECT_DIR / "Enrichment_results.csv"
OUTPUT_STEM = PROJECT_DIR / "20260720-Fig3_Enrichment_Bubble_reference_style"


TITLE = "KEGG Pathway Enrichment"
TOP_N = 6
SIZE_SCALE = 8.5


def prepare_plot_data(input_csv: Path) -> pd.DataFrame:
    data = pd.read_csv(input_csv)

    required = {"Term", "Q-value", "Gene_count"}
    missing = sorted(required.difference(data.columns))
    if missing:
        raise ValueError(f"Missing required columns: {', '.join(missing)}")

    if "Enrichment_factor" not in data.columns:
        if "Odds_Ratio" not in data.columns:
            raise ValueError("Neither Enrichment_factor nor Odds_Ratio is present")
        data["Enrichment_factor"] = data["Odds_Ratio"]

    numeric_cols = ["Q-value", "Gene_count", "Enrichment_factor"]
    for column in numeric_cols:
        data[column] = pd.to_numeric(data[column], errors="coerce")

    data = data.replace([np.inf, -np.inf], np.nan).dropna(
        subset=["Term", "Q-value", "Gene_count", "Enrichment_factor"]
    )
    data = data[(data["Q-value"] > 0) & (data["Enrichment_factor"] > 0)]
    if data.empty:
        raise ValueError("No valid enrichment rows remain after validation")

    data["minus_log10_fdr"] = -np.log10(data["Q-value"])
    # Most significant pathway appears at the top, matching the reference layout.
    data = data.sort_values(
        ["Q-value", "Enrichment_factor"], ascending=[True, False]
    ).head(TOP_N)
    return data.reset_index(drop=True)


def plot_enrichment(data: pd.DataFrame, output_stem: Path) -> None:
    plt.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 8,
            "axes.unicode_minus": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
        }
    )

    cmap = LinearSegmentedColormap.from_list(
        "reference_blue_orange",
        ["#6BAED6", "#A9C9DD", "#D3B09A", "#D95F02"],
    )

    fig, ax = plt.subplots(figsize=(5.2, 3.35), dpi=300)
    # Reserve a wide left margin for pathway names and a right panel for legends.
    fig.subplots_adjust(left=0.39, right=0.76, bottom=0.18, top=0.84)

    y_pos = np.arange(len(data))
    sizes = data["Gene_count"].to_numpy() * SIZE_SCALE
    scatter = ax.scatter(
        data["Enrichment_factor"],
        y_pos,
        s=sizes,
        c=data["minus_log10_fdr"],
        cmap=cmap,
        alpha=0.95,
        edgecolors="white",
        linewidths=0.6,
        zorder=3,
    )

    ax.set_yticks(y_pos)
    ax.set_yticklabels(data["Term"], fontsize=7.2)
    ax.invert_yaxis()
    ax.set_xlabel("Enrichment factor", fontsize=9, fontweight="bold", labelpad=5)
    ax.tick_params(axis="x", labelsize=7.5, width=0.8, length=3)
    ax.tick_params(axis="y", width=0.8, length=3, pad=3)
    ax.set_xlim(0, data["Enrichment_factor"].max() * 1.08)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(0.9)
    ax.spines["bottom"].set_linewidth(0.9)
    ax.grid(False)

    fig.suptitle(TITLE, x=0.53, y=0.95, fontsize=12, fontweight="bold")

    # Reference-style point-size legend.
    legend_values = [10, 15, 20]
    size_handles = [
        ax.scatter(
            [],
            [],
            s=value * SIZE_SCALE,
            facecolor="#111111",
            edgecolor="#111111",
            linewidth=0.5,
        )
        for value in legend_values
    ]
    size_legend = ax.legend(
        size_handles,
        [str(value) for value in legend_values],
        title="Gene count",
        loc="upper left",
        bbox_to_anchor=(1.04, 1.02),
        frameon=False,
        fontsize=7,
        title_fontsize=8,
        handletextpad=0.6,
        labelspacing=1.3,
        borderaxespad=0,
    )
    size_legend.get_title().set_fontweight("bold")
    ax.add_artist(size_legend)

    # Colour legend below the size legend. Higher values mean stronger evidence.
    cax = fig.add_axes([0.815, 0.20, 0.025, 0.30])
    colorbar = fig.colorbar(scatter, cax=cax)
    colorbar.ax.set_title("-log10(FDR)", fontsize=8, fontweight="bold", pad=5)
    colorbar.ax.tick_params(labelsize=7, width=0.6, length=2)
    colorbar.outline.set_linewidth(0.6)

    for suffix, kwargs in (
        ("pdf", {}),
        ("svg", {}),
        ("png", {"dpi": 600}),
    ):
        fig.savefig(
            output_stem.with_suffix(f".{suffix}"),
            bbox_inches="tight",
            facecolor="white",
            **kwargs,
        )
    plt.close(fig)


def main() -> None:
    plot_data = prepare_plot_data(INPUT_CSV)
    plot_enrichment(plot_data, OUTPUT_STEM)
    print(f"Input: {INPUT_CSV}")
    print(f"Rows plotted: {len(plot_data)}")
    print(f"Output: {OUTPUT_STEM}.pdf/.svg/.png")


if __name__ == "__main__":
    main()
