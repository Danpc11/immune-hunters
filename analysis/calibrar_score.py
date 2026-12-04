#!/usr/bin/env python3
"""Puntúa la salida de calibrar.mjs contra los objetivos de imagen de PDAC humano.

    python3 analysis/calibrar_score.py analysis/calibracion.csv \
        --objetivos analysis/objetivos_pdac.json --top 15 --outdir analysis/figs

Se separa a propósito del arnés que corre el modelo: puntuar cuesta segundos y correr cuesta
horas, así que corregir un objetivo o ensanchar una tolerancia no debe obligar a recalcular los
observables. El CSV guarda lo que el modelo midió; este archivo guarda contra qué se compara.

Antes de rankear nada responde la pregunta que de verdad importa, que es si la banda de cada
observable es alcanzable dentro del rango muestreado. Un ranking sobre un observable que ningún
punto alcanza no dice cuál parámetro calibrar: dice que falta mecanismo en el modelo, y esa es
una conclusión distinta y más útil que un óptimo.
"""
import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

PARAMS = ["separaUm", "nidoUm", "vesselClearUm", "macroCapt", "recruit", "exChronic",
          "egress", "guideChemo", "lifeH", "cooptUm", "dwellMin"]


def cargar_objetivos(ruta):
    d = json.loads(Path(ruta).read_text(encoding="utf-8"))
    obs = d["observables"]
    listos, pendientes = {}, []
    for k, v in obs.items():
        if v.get("lo") is None or v.get("hi") is None:
            pendientes.append(k)
            continue
        if not v.get("fuente"):
            # Un objetivo sin fuente es un número inventado con pasos extra.
            raise SystemExit(
                f"El objetivo '{k}' tiene banda pero no tiene fuente. Añade la cita "
                f"(autores, año, revista, DOI/PMID) en el campo 'fuente' antes de puntuar."
            )
        if v["lo"] > v["hi"]:
            raise SystemExit(f"El objetivo '{k}' tiene lo > hi.")
        listos[k] = v
    return listos, pendientes, d.get("contexto_de_la_corrida", {})


def z_banda(x, lo, hi, escala):
    """Distancia a la banda en unidades de su propia anchura. Cero dentro de la banda."""
    if x is None or not np.isfinite(x):
        return np.nan
    if escala == "log":
        if x <= 0 or lo <= 0:
            return np.nan
        x, lo, hi = math.log10(x), math.log10(lo), math.log10(hi)
    ancho = (hi - lo) / 2 or 1e-9
    if lo <= x <= hi:
        return 0.0
    return (lo - x) / ancho if x < lo else (x - hi) / ancho


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("csv")
    ap.add_argument("--objetivos", default="analysis/objetivos_pdac.json")
    ap.add_argument("--top", type=int, default=15)
    ap.add_argument("--deriva-max", type=float, default=0.02,
                    help="pendiente máxima de til_frac_tumor por ronda para aceptar que la "
                         "ventana es estacionaria (por omisión 0.02)")
    ap.add_argument("--outdir", default=None)
    args = ap.parse_args()

    df = pd.read_csv(args.csv)
    if "error" in df.columns:
        fallidas = df["error"].notna().sum()
        if fallidas:
            print(f"· {fallidas} réplicas fallidas, se excluyen")
            df = df[df["error"].isna()]
    if df.empty:
        raise SystemExit("No queda ninguna réplica utilizable.")

    modelos = df["modelo"].unique()
    if len(modelos) > 1:
        raise SystemExit(
            "El archivo mezcla salidas de dos versiones del núcleo: "
            + ", ".join(modelos)
            + ". No se pueden comparar; vuelve a correr las que falten con el núcleo actual."
        )
    print(f"· núcleo {modelos[0]} · {len(df)} réplicas · "
          f"{df['punto'].nunique()} puntos × {df['seed'].nunique()} semillas")

    # Estacionariedad: una fila cuya ventana todavía deriva no describe un estado estacionario,
    # y compararla con una imagen de biopsia no significa nada.
    if "deriva" in df.columns:
        mala = df["deriva"].abs() > args.deriva_max
        if mala.any():
            print(f"· {mala.sum()} réplicas con |deriva| > {args.deriva_max}: no alcanzaron "
                  f"estado estacionario, se excluyen (sube --quema si son muchas)")
            df = df[~mala]
    if df.empty:
        raise SystemExit("Ninguna réplica alcanzó estado estacionario. Sube --quema y recorre.")

    objetivos, pendientes, contexto = cargar_objetivos(args.objetivos)
    if pendientes:
        print("\n· objetivos sin valor todavía, no se puntúan: " + ", ".join(pendientes))
    if not objetivos:
        print("\nNo hay ningún objetivo con banda y fuente, así que no hay nada que puntuar.")
        print("Lo que sí se puede leer del archivo es el rango que alcanza cada observable:\n")
        resumen_alcance(df, None)
        return

    # Mediana entre semillas por punto: robusta a una réplica rara, y el IQR entre semillas dice
    # si la diferencia entre dos puntos del ranking se distingue del ruido entre semillas.
    obs_cols = [c for c in objetivos if c in df.columns]
    falta = [c for c in objetivos if c not in df.columns]
    if falta:
        raise SystemExit("El CSV no trae estos observables objetivo: " + ", ".join(falta))

    g = df.groupby(["punto"] + PARAMS, as_index=False)
    med = g[obs_cols].median()
    iqr = g[obs_cols].quantile(0.75)[obs_cols] - g[obs_cols].quantile(0.25)[obs_cols]
    iqr.columns = [c + "_iqr" for c in iqr.columns]
    tab = pd.concat([med.reset_index(drop=True), iqr.reset_index(drop=True)], axis=1)

    print()
    resumen_alcance(df, objetivos)

    pesos, zs = [], []
    for k, o in objetivos.items():
        z = tab[k].apply(lambda x: z_banda(x, o["lo"], o["hi"], o.get("escala", "lineal")))
        tab["z_" + k] = z
        zs.append(z)
        pesos.append(float(o.get("peso", 1)))
    Z = np.vstack([z.to_numpy(dtype=float) for z in zs])
    W = np.array(pesos)[:, None]
    # Media ponderada de z², ignorando los observables que salieron no finitos en ese punto.
    val = np.isfinite(Z)
    with np.errstate(invalid="ignore"):
        num = np.nansum(np.where(val, Z, 0) ** 2 * W, axis=0)
        den = np.sum(np.where(val, 1, 0) * W, axis=0)
    tab["perdida"] = np.where(den > 0, num / np.maximum(den, 1e-9), np.nan)
    tab["obs_definidos"] = val.sum(axis=0)
    tab["obs_en_banda"] = np.sum(np.where(val, Z == 0, False), axis=0)

    tab = tab.sort_values("perdida")
    cols = PARAMS + ["perdida", "obs_en_banda", "obs_definidos"] + list(objetivos)
    print(f"\nMejores {args.top} puntos (pérdida = media ponderada de z² a la banda):\n")
    with pd.option_context("display.width", 200, "display.max_columns", 50):
        print(tab[cols].head(args.top).to_string(index=False, float_format=lambda v: f"{v:.3g}"))

    n_total = len(objetivos)
    perfectos = (tab["obs_en_banda"] == n_total).sum()
    print(f"\n{perfectos} de {len(tab)} puntos caen dentro de las {n_total} bandas a la vez.")
    if perfectos == 0:
        print("Ningún punto satisface todas las bandas: con el rango muestreado estos "
              "parámetros no bastan para reproducir el fenotipo. Mira qué observable queda "
              "siempre fuera en el resumen de alcance de arriba; ése es el que pide mecanismo "
              "nuevo, no un valor distinto.")

    # Identificabilidad: si la pérdida apenas depende de un parámetro, ese parámetro no se
    # calibra con estos observables, y conviene saberlo antes de reportar un valor "ajustado".
    print("\nDependencia de la pérdida con cada parámetro (Spearman sobre los puntos):")
    for p in PARAMS:
        r = tab[[p, "perdida"]].dropna().corr(method="spearman").iloc[0, 1]
        marca = "" if abs(r) >= 0.2 else "   ← plano: no identificable con estos observables"
        print(f"  {p:<12} rho = {r:+.2f}{marca}")

    if args.outdir:
        figuras(tab, objetivos, Path(args.outdir))

    salida = Path(args.csv).with_name(Path(args.csv).stem + "_puntuado.csv")
    tab.to_csv(salida, index=False)
    print(f"\n✓ {salida}")


def resumen_alcance(df, objetivos):
    """Rango alcanzado por cada observable, y si la banda objetivo cae dentro de ese rango."""
    print("Alcance de cada observable en los puntos muestreados:")
    cols = [c for c in df.columns if c.startswith(("til_", "cross_", "infil_"))]
    for c in cols:
        v = pd.to_numeric(df[c], errors="coerce").dropna()
        if v.empty:
            continue
        lo, hi = v.min(), v.max()
        linea = f"  {c:<18} {lo:>9.3g} … {hi:<9.3g}"
        if objetivos and c in objetivos:
            o = objetivos[c]
            dentro = not (o["hi"] < lo or o["lo"] > hi)
            linea += f"   objetivo {o['lo']:g}–{o['hi']:g}  " + (
                "alcanzable" if dentro else "FUERA DEL RANGO ALCANZADO")
        print(linea)


def figuras(tab, objetivos, outdir):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    outdir.mkdir(parents=True, exist_ok=True)
    n = len(PARAMS)
    fig, axes = plt.subplots(1, n, figsize=(2.3 * n, 3.0), sharey=True)
    for ax, p in zip(np.atleast_1d(axes), PARAMS):
        ax.scatter(tab[p], tab["perdida"], s=16, alpha=0.75, edgecolor="none")
        ax.set_xlabel(p)
        ax.set_yscale("log")
        ax.spines[["top", "right"]].set_visible(False)
    np.atleast_1d(axes)[0].set_ylabel("pérdida (media pond. de z²)")
    fig.suptitle("Pérdida contra cada parámetro: un eje plano no se calibra con estos observables",
                 fontsize=9)
    fig.tight_layout()
    fig.savefig(outdir / "calibracion_perdida.png", dpi=200)
    print(f"✓ {outdir / 'calibracion_perdida.png'}")


if __name__ == "__main__":
    sys.exit(main())
