#!/usr/bin/env python3
"""
make_paper_figures.py

Builds individual, standalone, high-DPI PNG figures from the CSV exports
produced by export_figure_data.py, for the paper.

Color/form choices follow the dataviz skill's method: magnitude
comparisons (a single series of counts across categories, or a
distribution) use ONE sequential hue rather than a different color per
bar ("rainbow bar charts" are a documented anti-pattern -- color should
carry no information here since every bar is the same measure). A second
hue is introduced only for the SwissLipids reference-line overlays,
where it's a genuine second series (curated data vs. reference library),
following the "emphasis" pattern (1 hue + 1 accent).

Palette (validated categorical/sequential palette, light surface):
    surface   #fcfcfb   primary ink #0b0b0b   secondary ink #52514e
    muted     #898781   gridline    #e1e0d9   bar (blue)    #2a78d6
    accent (orange, reference lines only)     #eb6834

Usage:
    python make_paper_figures.py --data-dir /home/em3g20/lnp/figure_data --outdir /home/em3g20/lnp/figures
"""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import pandas as pd

SURFACE = "#fcfcfb"
INK_PRIMARY = "#0b0b0b"
INK_SECONDARY = "#52514e"
INK_MUTED = "#898781"
GRIDLINE = "#e1e0d9"
BASELINE = "#c3c2b7"
BLUE = "#2a78d6"
ORANGE = "#eb6834"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 11,
    "figure.dpi": 100,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "axes.edgecolor": BASELINE,
    "axes.labelcolor": INK_SECONDARY,
    "text.color": INK_PRIMARY,
    "xtick.color": INK_MUTED,
    "ytick.color": INK_MUTED,
})


def new_fig(figsize):
    fig, ax = plt.subplots(figsize=figsize)
    fig.patch.set_facecolor(SURFACE)
    ax.set_facecolor(SURFACE)
    return fig, ax


def style_value_axis(ax, horizontal, log=False):
    axis = ax.xaxis if horizontal else ax.yaxis
    axis.grid(True, color=GRIDLINE, linewidth=0.8, zorder=0)
    ax.set_axisbelow(True)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    for spine in ["left", "bottom"]:
        ax.spines[spine].set_color(BASELINE)
    if log:
        axis.set_major_formatter(mticker.ScalarFormatter())
        axis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{int(v):,}" if v >= 1 else str(v)))


def save(fig, outdir: Path, name: str):
    path = outdir / f"{name}.png"
    fig.savefig(path, facecolor=SURFACE)
    plt.close(fig)
    print(f"  wrote {name}.png")


def hbar_chart(df, cat_col, val_col, outdir, name, title, xlabel, log=False, figsize=None, label_fmt="{:,}"):
    df = df.sort_values(val_col, ascending=True)
    n = len(df)
    figsize = figsize or (8, max(2.5, 0.32 * n))
    fig, ax = new_fig(figsize)
    bars = ax.barh(df[cat_col].astype(str), df[val_col], color=BLUE, height=0.65, zorder=3)
    if log:
        ax.set_xscale("log")
    style_value_axis(ax, horizontal=True, log=log)
    ax.set_xlabel(xlabel)
    ax.set_title(title, color=INK_PRIMARY, fontsize=12, loc="left", pad=10)
    xmax = df[val_col].max()
    for bar, v in zip(bars, df[val_col]):
        offset = xmax * (0.03 if not log else 0.4)
        x = bar.get_width() * (1.05 if log else 1) if log else bar.get_width() + offset
        ax.text(bar.get_width() * (1.08 if log else 1) + (0 if log else 0), bar.get_y() + bar.get_height() / 2,
                f"  {label_fmt.format(v)}", va="center", ha="left", fontsize=8, color=INK_SECONDARY)
    ax.tick_params(axis="y", labelsize=8.5, length=0)
    fig.tight_layout()
    save(fig, outdir, name)


def vbar_chart(df, cat_col, val_col, outdir, name, title, ylabel, log=False, figsize=(7, 4.5), rotate=30):
    fig, ax = new_fig(figsize)
    bars = ax.bar(df[cat_col].astype(str), df[val_col], color=BLUE, width=0.6, zorder=3)
    if log:
        ax.set_yscale("log")
    style_value_axis(ax, horizontal=False, log=log)
    ax.set_ylabel(ylabel)
    ax.set_title(title, color=INK_PRIMARY, fontsize=12, loc="left", pad=10)
    ymax = df[val_col].max()
    for bar, v in zip(bars, df[val_col]):
        y = bar.get_height() * 1.12 if log else bar.get_height() + ymax * 0.015
        ax.text(bar.get_x() + bar.get_width() / 2, y, f"{v:,}", ha="center", va="bottom",
                fontsize=8.5, color=INK_SECONDARY)
    plt.setp(ax.get_xticklabels(), rotation=rotate, ha="right", fontsize=9)
    fig.tight_layout()
    save(fig, outdir, name)


def histogram(series, outdir, name, title, xlabel, bins=40, ref_value=None, ref_label=None, unit="", xlim=None,
              outlier_note=None):
    s = series.dropna()
    n_total = len(s)
    fig, ax = new_fig((6.5, 4.2))
    hist_range = xlim if xlim is not None else None
    ax.hist(s, bins=bins, range=hist_range, color=BLUE, edgecolor=SURFACE, linewidth=0.4, zorder=3)
    style_value_axis(ax, horizontal=False)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("Count")
    subtitle = f"  (n={n_total:,}{('; ' + outlier_note) if outlier_note else ''})"
    ax.set_title(f"{title}{subtitle}", color=INK_PRIMARY, fontsize=12, loc="left", pad=10)
    if xlim is not None:
        ax.set_xlim(xlim)
    if ref_value is not None:
        ax.axvline(ref_value, color=ORANGE, linewidth=1.8, linestyle="--", zorder=4)
        ax.text(ref_value, ax.get_ylim()[1] * 0.96, f"  {ref_label}: {ref_value:,.0f}{unit}",
                color=ORANGE, fontsize=8.5, va="top", ha="left")
    fig.tight_layout()
    save(fig, outdir, name)


def coverage_chart(df, cat_col, outdir, name, title, min_total=1, figsize=None):
    df = df[df["total_lipids"] >= min_total].copy()
    df["pct"] = 100 * df["with_3d_structure"] / df["total_lipids"]
    df = df.sort_values("total_lipids", ascending=True)
    n = len(df)
    figsize = figsize or (8, max(2.5, 0.32 * n))
    fig, ax = new_fig(figsize)
    bars = ax.barh(df[cat_col].astype(str), df["pct"], color=BLUE, height=0.65, zorder=3)
    ax.set_xlim(0, 108)
    style_value_axis(ax, horizontal=True)
    ax.set_xlabel("3D structures generated (% of lipids)")
    ax.set_title(title, color=INK_PRIMARY, fontsize=12, loc="left", pad=10)
    for bar, (_, row) in zip(bars, df.iterrows()):
        ax.text(bar.get_width() + 2, bar.get_y() + bar.get_height() / 2,
                f"{row['pct']:.0f}%  (n={row['total_lipids']:,})", va="center", ha="left",
                fontsize=8, color=INK_SECONDARY)
    ax.tick_params(axis="y", labelsize=8.5, length=0)
    fig.tight_layout()
    save(fig, outdir, name)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--data-dir", default="/mnt/user-data/uploads/figure_data")
    p.add_argument("--outdir", default="/home/claude/work/figures")
    args = p.parse_args()
    data_dir = Path(args.data_dir)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    print("Lipid overview...")
    lipid_class = pd.read_csv(data_dir / "lipid_class_curated.csv")
    vbar_chart(lipid_class, "lipid_class", "count", outdir, "01_lipid_class_distribution",
               "Curated lipids by functional class", "Number of lipids", log=True, rotate=20)

    lipid_source = pd.read_csv(data_dir / "lipid_source_dataset.csv")
    hbar_chart(lipid_source, "source_dataset", "count", outdir, "02_lipid_source_dataset",
               "Lipids by source dataset", "Number of lipids (log scale)", log=True, figsize=(8, 8))

    print("Lipid properties (curated vs. SwissLipids reference)...")
    props = pd.read_csv(data_dir / "lipid_properties_curated.csv")
    swiss = pd.read_csv(data_dir / "swisslipids_property_summary.csv").iloc[0]
    histogram(props["molecular_weight"], outdir, "03_lipid_molecular_weight",
              "Curated lipid molecular weight", "Molecular weight (Da)",
              ref_value=swiss["mw_mean"], ref_label="SwissLipids mean")
    histogram(props["logp"], outdir, "04_lipid_logp",
              "Curated lipid calculated LogP", "LogP",
              ref_value=swiss["logp_mean"], ref_label="SwissLipids mean")
    histogram(props["tpsa"], outdir, "05_lipid_tpsa",
              "Curated lipid topological polar surface area", "TPSA (Å²)",
              ref_value=swiss["tpsa_mean"], ref_label="SwissLipids mean")

    print("3D structure coverage...")
    cov_class = pd.read_csv(data_dir / "structure_coverage_by_class.csv")
    coverage_chart(cov_class, "lipid_class", outdir, "06_structure_coverage_by_class",
                   "3D structure coverage by lipid class")
    cov_source = pd.read_csv(data_dir / "structure_coverage_by_source.csv")
    coverage_chart(cov_source, "source_dataset", outdir, "07_structure_coverage_by_source",
                   "3D structure coverage by source dataset", figsize=(8, 8))

    print("Formulations...")
    forms = pd.read_csv(data_dir / "formulations_by_source.csv")
    hbar_chart(forms, "source_dataset", "count", outdir, "08_formulations_by_source",
               "Formulations by source dataset", "Number of formulations (log scale)", log=True, figsize=(8, 8.5))

    print("Physicochemical measurements...")
    phys = pd.read_csv(data_dir / "physicochem_measurements.csv")
    n_size_out = int((phys["size_nm"].dropna() > 1000).sum())
    histogram(phys["size_nm"], outdir, "09_physicochem_size", "Particle size", "Size (nm)",
              xlim=(0, 1000), outlier_note=f"{n_size_out} points >1,000 nm not shown")
    histogram(phys["pdi"], outdir, "10_physicochem_pdi", "Polydispersity index", "PDI")
    z = phys["zeta_potential_mv"].dropna()
    n_zeta_out = int(((z < -150) | (z > 50)).sum())
    histogram(phys["zeta_potential_mv"], outdir, "11_physicochem_zeta", "Zeta potential", "Zeta potential (mV)",
              xlim=(-150, 50), outlier_note=f"1 extreme outlier not shown: {z.min():,.0f} mV" if n_zeta_out == 1
              else f"{n_zeta_out} extreme outliers not shown")
    histogram(phys["encapsulation_efficiency_pct"], outdir, "12_physicochem_encapsulation",
              "Encapsulation efficiency", "Encapsulation efficiency (%)")

    print("Experiments: cargo, model, target...")
    cargo = pd.read_csv(data_dir / "experiments_cargo_class.csv")
    vbar_chart(cargo, "cargo_class", "count", outdir, "13_experiments_cargo_class",
               "Experiments by cargo class", "Number of experiments", log=True, rotate=25)

    rnp = pd.read_csv(data_dir / "rnp_detail.csv")
    hbar_chart(rnp, "raw_cargo_type", "count", outdir, "14_rnp_subtype_breakdown",
               "RNP experiments by exact cargo description", "Number of experiments", figsize=(9, 7))

    model = pd.read_csv(data_dir / "experiments_model_category.csv")
    hbar_chart(model, "model_category", "count", outdir, "15_experiments_model_category",
               "Experiments by model system", "Number of experiments", log=True, figsize=(8, 4.5))

    target = pd.read_csv(data_dir / "experiments_delivery_target_category.csv")
    hbar_chart(target, "target_category", "count", outdir, "16_experiments_delivery_target",
               "Experiments by delivery target", "Number of experiments", log=True, figsize=(8, 6))

    print("Reagents...")
    sgrna = pd.read_csv(data_dir / "sgrna_target_genes.csv")
    sgrna_top = sgrna[sgrna["count"] >= 2].dropna(subset=["target_gene"])
    n_singleton = (sgrna["count"] == 1).sum()
    hbar_chart(sgrna_top, "target_gene", "count", outdir, "17_sgrna_target_genes",
               f"sgRNA target genes (targeted ≥2×; +{n_singleton} additional genes targeted once each)",
               "Number of sgRNAs", figsize=(7, 4))

    primers = pd.read_csv(data_dir / "pcr_primers_purpose.csv")
    hbar_chart(primers, "purpose_category", "count", outdir, "18_pcr_primer_purpose",
               "PCR primers by purpose", "Number of primer pairs", figsize=(7, 3.5))

    print(f"\nAll figures written to {outdir.resolve()}")


if __name__ == "__main__":
    main()