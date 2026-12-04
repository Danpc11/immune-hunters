#!/usr/bin/env python3
"""Resume un barrido de neuroevolución inmune entre semillas y dibuja las figuras.

Toma el CSV que produce sim/run.mjs y, para cada condición del barrido, promedia
las últimas generaciones de cada réplica (el estado al que converge la población),
y luego resume entre semillas con mediana e intervalo bootstrap.

    python3 analysis/analyze.py data/sweep.csv --last 10 --outdir analysis/figs

Salidas:
    <outdir>/resumen_por_condicion.csv    una fila por condición, con n de semillas
    <outdir>/genes_vs_<param>.png         cada gen contra cada parámetro barrido
    <outdir>/trayectorias.png             genes y carga tumoral contra generación
    <outdir>/escape.png                   modo de escape del tumor por condición
"""
from __future__ import annotations

import argparse
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

GENES = ["gene_tcr", "gene_pd1", "gene_mmp", "gene_ifng"]
GENE_LABEL = {"gene_tcr": "sesgo TCR↔NKR", "gene_pd1": "PD-1",
              "gene_mmp": "MMP", "gene_ifng": "IFN-γ"}
GENE_COLOR = {"gene_tcr": "#2a9d9f", "gene_pd1": "#c9405a",
              "gene_mmp": "#b8860b", "gene_ifng": "#2f8f4e"}
OUTCOMES = ["tumor", "kills", "healthy_kills", "frac_mhc_loss", "frac_antigen_loss",
            "pdl1_setpoint", "cleared"]
FIXED = {"preset", "replicate", "seed", "gen", "ticks", "hours", "cleared", "relapse",
         "tumor", "kills", "healthy_kills", "exhausted_dead", "fitness_best", "fitness_mean",
         "frac_mhc_loss", "frac_antigen_loss", "pdl1_surface", "pdl1_setpoint", "mhc_mean",
         "mem_pool", "mem_agents", "mem_match", "mem_kills", "naive_kills",
         "n_agents", "kills_per_ctl_day", "til_mm2", "til_tumor_mm2", "til_margin_mm2",
         "til_stroma_mm2", "infil_ratio", "til_frac_tumor", "clones_eval", "clonality",
         "top_clone", "gene_squeeze", "gene_cxcr4", "gene_kchemo", "gene_persist",
         "disseminated", "recruits_in", "recruits_out", "cross_n", "cross_frac", "cross_h", *GENES}


def swept_params(df: pd.DataFrame) -> list[str]:
    """Columnas que vienen del barrido y que de hecho varían."""
    return [c for c in df.columns if c not in FIXED and df[c].nunique() > 1]


def boot_ci(x: np.ndarray, n: int = 2000, q: tuple = (2.5, 97.5), rng=None) -> tuple:
    """Intervalo bootstrap de la mediana. Con pocas semillas es lo honesto."""
    x = np.asarray(x, dtype=float)
    x = x[~np.isnan(x)]
    if x.size < 2:
        return (np.nan, np.nan)
    rng = rng or np.random.default_rng(0)
    meds = np.median(rng.choice(x, size=(n, x.size), replace=True), axis=1)
    return tuple(np.percentile(meds, q))


def summarize(df: pd.DataFrame, params: list[str], last: int) -> pd.DataFrame:
    """Promedia las últimas `last` generaciones por réplica, luego resume entre semillas."""
    tail = (df.sort_values("gen")
              .groupby(["preset", "replicate"], as_index=False)
              .tail(last))
    per_rep = (tail.groupby(["preset", "replicate", "seed"] + params, as_index=False)
                   [GENES + OUTCOMES].mean())

    rows = []
    for key, g in per_rep.groupby(["preset"] + params):
        key = key if isinstance(key, tuple) else (key,)
        row = dict(zip(["preset"] + params, key), n_seeds=len(g))
        for col in GENES + OUTCOMES:
            lo, hi = boot_ci(g[col].to_numpy())
            row[f"{col}_median"] = g[col].median()
            row[f"{col}_lo"] = lo
            row[f"{col}_hi"] = hi
        rows.append(row)
    return pd.DataFrame(rows).sort_values(["preset"] + params)


def fig_genes_vs_param(summary: pd.DataFrame, params: list[str], outdir: pathlib.Path):
    for p in params:
        others = [q for q in params if q != p]
        grouped = summary.groupby(p, as_index=False)
        fig, ax = plt.subplots(figsize=(5.4, 3.6), dpi=160)
        for gene in GENES:
            med = grouped[f"{gene}_median"].median()
            ax.plot(med[p], med[f"{gene}_median"], "o-", color=GENE_COLOR[gene],
                    label=GENE_LABEL[gene], lw=1.8, ms=4)
        ax.set_xlabel(p)
        ax.set_ylabel("valor del gen (mediana entre condiciones)")
        ax.set_ylim(0, 1)
        ax.grid(alpha=.25, lw=.6)
        ax.legend(fontsize=8, frameon=False, ncol=2)
        ax.set_title(f"Estrategia que evoluciona contra {p}"
                     + (f"\n(marginal sobre {', '.join(others)})" if others else ""),
                     fontsize=9.5)
        fig.tight_layout()
        fig.savefig(outdir / f"genes_vs_{p}.png")
        plt.close(fig)


def fig_trajectories(df: pd.DataFrame, params: list[str], outdir: pathlib.Path):
    """Genes y carga tumoral contra generación, con banda entre semillas."""
    extremes = {}
    if params:
        p = params[0]
        for v in (df[p].min(), df[p].max()):
            extremes[f"{p} = {v:g}"] = df[df[p] == v]
    else:
        extremes["todas las réplicas"] = df

    fig, axes = plt.subplots(2, len(extremes), figsize=(5.0 * len(extremes), 6.0),
                             dpi=160, squeeze=False)
    for col, (title, sub) in enumerate(extremes.items()):
        ax = axes[0][col]
        for gene in GENES:
            g = sub.groupby("gen")[gene]
            lo, med, hi = g.quantile(.25), g.median(), g.quantile(.75)
            ax.fill_between(med.index, lo, hi, color=GENE_COLOR[gene], alpha=.15, lw=0)
            ax.plot(med.index, med, color=GENE_COLOR[gene], lw=1.8, label=GENE_LABEL[gene])
        ax.set_ylim(0, 1)
        ax.set_ylabel("valor del gen")
        ax.set_title(title, fontsize=10)
        ax.grid(alpha=.25, lw=.6)
        if col == 0:
            ax.legend(fontsize=8, frameon=False, ncol=2)

        ax = axes[1][col]
        g = sub.groupby("gen")["tumor"]
        ax.fill_between(g.median().index, g.quantile(.25), g.quantile(.75),
                        color="#c9405a", alpha=.18, lw=0)
        ax.plot(g.median().index, g.median(), color="#c9405a", lw=1.8)
        ax.set_xlabel("generación")
        ax.set_ylabel("tumor al cierre de la ronda")
        ax.set_ylim(bottom=0)
        ax.grid(alpha=.25, lw=.6)
    fig.suptitle("Trayectoria evolutiva, mediana e intercuartil entre semillas", fontsize=11)
    fig.tight_layout()
    fig.savefig(outdir / "trayectorias.png")
    plt.close(fig)


def fig_escape(summary: pd.DataFrame, params: list[str], outdir: pathlib.Path):
    """Qué ruta de escape queda fijada en el tumor superviviente."""
    fig, ax = plt.subplots(figsize=(6.2, 3.8), dpi=160)
    x = np.arange(len(summary))
    ax.bar(x - .22, summary["frac_antigen_loss_median"], .42,
           label="antígeno⁻", color="#e08a3c")
    ax.bar(x + .22, summary["frac_mhc_loss_median"], .42,
           label="MHC-I⁻", color="#9a6fd0")
    ax.plot(x, summary["pdl1_setpoint_median"], "k.-", lw=1.2, ms=6,
            label="PD-L1 (punto de ajuste)")
    labels = [", ".join(f"{p}={row[p]:g}" for p in params) if params else row["preset"]
              for _, row in summary.iterrows()]
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=7)
    ax.set_ylabel("fracción del tumor superviviente")
    ax.set_ylim(0, 1.02)
    ax.grid(alpha=.25, lw=.6, axis="y")
    ax.legend(fontsize=8, frameon=False)
    ax.set_title("Ruta de escape seleccionada por condición", fontsize=10)
    fig.tight_layout()
    fig.savefig(outdir / "escape.png")
    plt.close(fig)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("csv", type=pathlib.Path)
    ap.add_argument("--last", type=int, default=10,
                    help="generaciones finales que definen el estado convergido (default 10)")
    ap.add_argument("--outdir", type=pathlib.Path, default=pathlib.Path("analysis/figs"))
    a = ap.parse_args()

    df = pd.read_csv(a.csv)
    params = swept_params(df)
    a.outdir.mkdir(parents=True, exist_ok=True)

    print(f"{len(df)} filas · {df['replicate'].nunique()} réplicas · "
          f"{df['seed'].nunique()} semillas · {df['gen'].max() + 1} generaciones")
    print(f"parámetros barridos: {params or 'ninguno'}")

    summary = summarize(df, params, a.last)
    out_csv = a.outdir / "resumen_por_condicion.csv"
    summary.to_csv(out_csv, index=False)

    cols = params + [f"{g}_median" for g in GENES] + ["tumor_median", "cleared_median", "n_seeds"]
    with pd.option_context("display.width", 200, "display.max_columns", 50):
        print("\n" + summary[cols].to_string(index=False, float_format=lambda v: f"{v:.3f}"))

    if params:
        fig_genes_vs_param(summary, params, a.outdir)
    fig_trajectories(df, params, a.outdir)
    fig_escape(summary, params, a.outdir)
    print(f"\n✓ {out_csv} y figuras en {a.outdir}/")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
