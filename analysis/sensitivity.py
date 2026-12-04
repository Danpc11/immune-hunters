#!/usr/bin/env python3
"""Análisis de sensibilidad global del modelo.

Antes de calibrar nada contra datos hay que saber qué parámetros mueven las salidas.
Con ~18 parámetros libres y un dataset, ajustar sin esta etapa es ajustar ruido.

Dos modos, en el orden en que se usan:

  screen  Elementary Effects de Morris. Barato: r·(k+1) corridas. Sirve para descartar
          parámetros inertes antes de gastar cómputo. Es el paso previo estándar.
  sobol   Índices de Sobol de primer orden y totales, vía muestreo de Saltelli.
          Caro: N·(2k+2) corridas. Para el cluster.

    python3 analysis/sensitivity.py screen --replicates 8 --generations 12 --jobs 4
    python3 analysis/sensitivity.py sobol  --samples 256 --generations 20 --jobs 32

Requiere SALib:  pip install SALib
"""
from __future__ import annotations

import argparse
import json
import pathlib
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parent.parent

# Parámetros barridos y sus rangos plausibles. Los mecánicos van primero porque son
# los que este modelo añade y los que hay que justificar.
PROBLEM = {
    "names": [
        "stroma", "xlink", "tacs", "confine", "pressCrit",   # mecánica de la matriz y del tejido
        "soft0", "glyco0",                                    # mecánica del tumor
        "immunity", "invRate",                                # los dos ejes del régimen
        "caf", "icaf", "tgf", "treg",                         # estroma e inmunosupresión
        "vessel",                                              # perfusión
        "antigen", "mhcLoss", "pdl1", "agLoss",               # inmunogenicidad y escape
        "doublingH",                                           # cinética tumoral
    ],
    "bounds": [
        [0.05, 1.00], [0.00, 1.00], [0.00, 1.00], [0.00, 1.00], [0.30, 2.50],
        [0.00, 1.00], [0.00, 1.00],
        [0.25, 2.00], [0.00005, 0.00120],
        [0.05, 1.00], [0.00, 1.00], [0.00, 1.00], [0.00, 1.00],
        [0.10, 1.00],
        [0.05, 1.00], [0.00, 0.80], [0.00, 1.00], [0.000, 0.015],
        [24.0, 200.0],
    ],
}
PROBLEM["num_vars"] = len(PROBLEM["names"])

# Salidas que nos importan. La primera es la que se compara con datos medidos.
OUTPUTS = ["kills_per_ctl_day", "tumor", "disseminated", "frac_antigen_loss",
           "tumor_glyco", "tumor_soft", "gene_mmp"]


def run_points(points: np.ndarray, generations: int, seeds: int, jobs: int,
               last: int, fixed: dict | None = None) -> pd.DataFrame:
    """Corre el modelo en cada punto del diseño y devuelve las salidas promediadas."""
    fixed = fixed or {}
    payload = [
        {"params": {**fixed, **{n: float(v) for n, v in zip(PROBLEM["names"], row)}},
         "seeds": seeds, "generations": generations, "last": last}
        for row in points
    ]
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as fh:
        json.dump(payload, fh)
        pts = fh.name
    out = pathlib.Path(tempfile.mkdtemp()) / "eval.csv"
    cmd = ["node", str(ROOT / "sim" / "eval.mjs"), pts, "--out", str(out),
           "--jobs", str(jobs), "--resume"]
    print(" ".join(cmd), file=sys.stderr)
    subprocess.run(cmd, check=True, cwd=ROOT)
    df = pd.read_csv(out).sort_values("punto")
    malos = df["error"].notna().sum() if "error" in df.columns else 0
    if malos:
        print(f"AVISO: {malos} punto(s) fallaron y se imputan con la mediana", file=sys.stderr)
        for c in OUTPUTS:
            df[c] = pd.to_numeric(df[c], errors="coerce")
            df[c] = df[c].fillna(df[c].median())
    return df


def report(name: str, names: list[str], first, total=None, conf=None) -> pd.DataFrame:
    df = pd.DataFrame({"parametro": names, name: first})
    if total is not None:
        df["total"] = total
    if conf is not None:
        df["conf"] = conf
    return df.sort_values(name, ascending=False)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=["screen", "sobol"])
    ap.add_argument("--replicates", type=int, default=8, help="trayectorias de Morris")
    ap.add_argument("--samples", type=int, default=256, help="N de Saltelli para Sobol")
    ap.add_argument("--generations", type=int, default=12)
    ap.add_argument("--seeds", type=int, default=2, help="semillas por punto, promediadas")
    ap.add_argument("--last", type=int, default=5, help="generaciones finales promediadas")
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--outdir", type=pathlib.Path, default=ROOT / "analysis" / "sensibilidad")
    ap.add_argument("--only", type=str, default=None,
                    help="lista separada por comas: sólo estos parámetros se muestrean; "
                         "los demás quedan fijos en el punto medio de su rango")
    ap.add_argument("--from-screen", type=pathlib.Path, default=None,
                    help="archivo screen_inercia.csv; descarta los parámetros por debajo "
                         "de --inert-threshold y muestrea sólo el resto")
    ap.add_argument("--inert-threshold", type=float, default=0.10,
                    help="influencia normalizada mínima para conservar un parámetro")
    a = ap.parse_args()
    a.outdir.mkdir(parents=True, exist_ok=True)

    # Reducir la dimensión antes de Sobol es lo que vuelve asequible el barrido: el costo
    # es N·(2k+2), así que pasar de 19 a 8 parámetros lo divide por más de dos.
    keep = None
    if a.only:
        keep = [x.strip() for x in a.only.split(",") if x.strip()]
    elif a.from_screen and a.from_screen.exists():
        inercia = pd.read_csv(a.from_screen, index_col=0).iloc[:, 0]
        keep = [p for p in PROBLEM["names"] if inercia.get(p, 1.0) >= a.inert_threshold]
        print(f"tamizaje: se conservan {len(keep)} de {len(PROBLEM['names'])} parámetros",
              file=sys.stderr)
    fixed = {}
    if keep:
        faltan = [k for k in keep if k not in PROBLEM["names"]]
        if faltan:
            print(f"parámetros desconocidos: {faltan}", file=sys.stderr)
            return 1
        idx = [PROBLEM["names"].index(k) for k in keep]
        for i, n in enumerate(PROBLEM["names"]):
            if n not in keep:
                lo, hi = PROBLEM["bounds"][i]
                fixed[n] = 0.5 * (lo + hi)
        PROBLEM["names"] = keep
        PROBLEM["bounds"] = [PROBLEM["bounds"][i] for i in idx]
        PROBLEM["num_vars"] = len(keep)
        print(f"fijos en el punto medio: {sorted(fixed)}", file=sys.stderr)

    try:
        from SALib.sample import morris as morris_sample, sobol as sobol_sample
        from SALib.analyze import morris as morris_analyze, sobol as sobol_analyze
    except ImportError:
        print("Falta SALib:  pip install SALib", file=sys.stderr)
        return 1

    if a.mode == "screen":
        X = morris_sample.sample(PROBLEM, a.replicates, num_levels=4)
    else:
        X = sobol_sample.sample(PROBLEM, a.samples)
    print(f"{len(X)} corridas × {a.seeds} semillas × {a.generations} generaciones",
          file=sys.stderr)

    df = run_points(X, a.generations, a.seeds, a.jobs, a.last, fixed)
    df.to_csv(a.outdir / f"{a.mode}_corridas.csv", index=False)

    tables = {}
    for out in OUTPUTS:
        y = df[out].to_numpy(dtype=float)
        if not np.isfinite(y).all():
            y = np.nan_to_num(y, nan=float(np.nanmean(y)))
        if a.mode == "screen":
            r = morris_analyze.analyze(PROBLEM, X, y, num_levels=4)
            t = report("mu_star", PROBLEM["names"], r["mu_star"], conf=r["mu_star_conf"])
            t["sigma"] = [r["sigma"][PROBLEM["names"].index(n)] for n in t["parametro"]]
        else:
            r = sobol_analyze.analyze(PROBLEM, y)
            t = report("S1", PROBLEM["names"], r["S1"], total=r["ST"], conf=r["S1_conf"])
        tables[out] = t
        t.to_csv(a.outdir / f"{a.mode}_{out}.csv", index=False)
        print(f"\n=== {out} ===")
        print(t.head(8).to_string(index=False, float_format=lambda v: f"{v:.4f}"))

    # Qué parámetros son inertes para TODAS las salidas: candidatos a fijar antes de calibrar.
    key = "mu_star" if a.mode == "screen" else "ST"
    norm = pd.DataFrame({o: t.set_index("parametro")[key] / t[key].max()
                         for o, t in tables.items()})
    inert = norm.max(axis=1).sort_values()
    print("\nParámetros con menor influencia (máximo normalizado sobre todas las salidas):")
    print(inert.head(6).to_string(float_format=lambda v: f"{v:.3f}"))
    inert.to_csv(a.outdir / f"{a.mode}_inercia.csv")
    print(f"\n✓ {a.outdir}/")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
