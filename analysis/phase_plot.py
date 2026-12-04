#!/usr/bin/env python3
"""Dibuja la frontera del diagrama de fases a partir de la salida del job array.

La pregunta que resuelve no es "¿depletar el estroma ayuda?" sino "¿de qué lado de la
frontera cae un sistema dado?". Por eso la figura marca explícitamente las celdas cuyo
signo no es distinguible de cero con las semillas disponibles: ahí el modelo no afirma nada.

    bash cluster/merge_fases.sh analysis analysis/fases.csv
    python3 analysis/phase_plot.py analysis/fases.csv --outdir analysis/figs
"""
from __future__ import annotations

import argparse
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def boot_ci(x: np.ndarray, n: int = 4000, q=(2.5, 97.5), rng=None):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if x.size < 2:
        return np.nan, np.nan
    rng = rng or np.random.default_rng(0)
    m = np.mean(rng.choice(x, size=(n, x.size), replace=True), axis=1)
    return tuple(np.percentile(m, q))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("csv", type=pathlib.Path)
    ap.add_argument("--outdir", type=pathlib.Path, default=pathlib.Path("analysis/figs"))
    a = ap.parse_args()
    a.outdir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(a.csv)
    if "modelo" in df.columns and df["modelo"].nunique() > 1:
        print(f"AVISO: el archivo mezcla {df['modelo'].nunique()} versiones del modelo "
              f"({', '.join(map(str, df['modelo'].unique()))}). No deberían combinarse.")

    g = df.groupby(["immunity", "invRate"])
    stats = g["d_tumor"].agg(["mean", "count"]).reset_index()
    cis = g["d_tumor"].apply(lambda s: pd.Series(boot_ci(s.to_numpy()), index=["lo", "hi"]))
    stats = stats.merge(cis.unstack().reset_index(), on=["immunity", "invRate"])
    stats["seguro"] = (stats["lo"] > 0) | (stats["hi"] < 0)     # el signo excluye al cero
    stats.to_csv(a.outdir / "fases_resumen.csv", index=False)

    ims = np.sort(stats["immunity"].unique())
    ivs = np.sort(stats["invRate"].unique())
    Z = np.full((len(ims), len(ivs)), np.nan)
    SURE = np.zeros_like(Z, dtype=bool)
    for _, r in stats.iterrows():
        i, j = np.where(ims == r["immunity"])[0][0], np.where(ivs == r["invRate"])[0][0]
        Z[i, j] = r["mean"]
        SURE[i, j] = r["seguro"]

    lim = np.nanmax(np.abs(Z)) or 1
    fig, ax = plt.subplots(figsize=(7.2, 5.0), dpi=170)
    im = ax.imshow(Z, origin="lower", aspect="auto", cmap="RdBu_r", vmin=-lim, vmax=lim,
                   extent=[-0.5, len(ivs) - 0.5, -0.5, len(ims) - 0.5])
    # Frontera de signo, que es el objeto de interés
    if np.isfinite(Z).all() and Z.min() < 0 < Z.max():
        ax.contour(np.arange(len(ivs)), np.arange(len(ims)), Z, levels=[0],
                   colors="k", linewidths=2)
    # Las celdas sin signo definido se rayan: ahí el modelo no afirma nada
    for i in range(len(ims)):
        for j in range(len(ivs)):
            if not SURE[i, j]:
                ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, fill=False,
                                           hatch="///", edgecolor="0.35", linewidth=0))
            ax.text(j, i, f"{Z[i, j]:+.0f}", ha="center", va="center", fontsize=7.5,
                    color="0.1" if abs(Z[i, j]) < lim * .55 else "w")
    ax.set_xticks(range(len(ivs)))
    ax.set_xticklabels([f"{v:.0e}" for v in ivs], rotation=45, ha="right", fontsize=8)
    ax.set_yticks(range(len(ims)))
    ax.set_yticklabels([f"{v:.2f}" for v in ims], fontsize=8)
    ax.set_xlabel("propensión a diseminar (invRate)")
    ax.set_ylabel("eficacia lítica del efector (immunity)")
    ax.set_title("Respuesta a depletar el estroma\n"
                 "Δ carga tumoral = depletado − intacto; rojo: depletar empeora\n"
                 "rayado: el signo no excluye al cero con estas semillas", fontsize=9.5)
    fig.colorbar(im, ax=ax, label="Δ carga tumoral")
    fig.tight_layout()
    fig.savefig(a.outdir / "fases.png")
    plt.close(fig)

    n_sure = int(stats["seguro"].sum())
    worse = int(((stats["mean"] > 0) & stats["seguro"]).sum())
    print(f"{len(stats)} celdas · {stats['count'].iloc[0]} semillas por celda")
    print(f"signo definido en {n_sure}; de ésas, depletar empeora en {worse}")
    if n_sure < len(stats) * 0.5:
        print("Menos de la mitad de las celdas tiene signo definido: hacen falta más semillas "
              "antes de leer la frontera.")
    print(f"\n✓ {a.outdir}/fases.png y fases_resumen.csv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
