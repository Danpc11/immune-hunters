#!/usr/bin/env python3
"""Cuánto cambia cada mecanismo del modelo, con su brazo de control.

Cada brazo apaga un solo mecanismo respecto al modelo completo y deja todo lo demás igual,
en los tres microambientes. Así se lee qué parte de cada resultado depende de qué mecanismo.

    python3 analysis/mecanismos.py correr  --seeds 10 --generations 30 --jobs 25
    python3 analysis/mecanismos.py resumir --last 10

Brazos:
    completo          el modelo por omisión
    ga                algoritmo genético en lugar de expansión clonal          (clonal=0)
    quimio_constante  CXCL9/10 emitida por igual por toda célula tumoral       (chemoBasal=1, chemoIfn=0)
    sin_go_or_grow    las invasivas siguen dividiéndose y no revierten         (goOrGrow=0)
    sin_anergia       el vaso intratumoral recluta como el peritumoral         (anergy=0)
    continuo          el tejido no se reinicia entre rondas                    (continuo=1)

`correr` llama a sim/run.mjs una vez por brazo y microambiente, con --resume implícito: un
archivo que ya existe con todas sus filas no se vuelve a correr. `resumir` promedia las
últimas generaciones de cada réplica y resume entre semillas con mediana e intervalo
bootstrap de la mediana.

Salidas:
    data/mecanismos/<brazo>_<preset>.csv     filas por generación, de sim/run.mjs
    analysis/mecanismos_resumen.csv          una fila por brazo × microambiente × observable
"""
from __future__ import annotations

import argparse
import pathlib
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA = ROOT / "data" / "mecanismos"

ARMS = {
    "completo": {},
    "ga": {"clonal": 0},
    "quimio_constante": {"chemoBasal": 1, "chemoIfn": 0},
    "sin_go_or_grow": {"goOrGrow": 0},
    "sin_anergia": {"anergy": 0},
    "continuo": {"continuo": 1},
}
PRESETS = ["pdac", "tnbc", "mel"]
OUTCOMES = ["tumor", "cleared", "kills_per_ctl_day", "til_mm2", "til_tumor_mm2",
            "til_margin_mm2", "til_stroma_mm2", "til_frac_tumor", "infil_ratio",
            "frac_mhc_loss", "frac_antigen_loss", "gene_tcr", "gene_mmp", "gene_cxcr4",
            "clonality", "disseminated"]


def model_hash() -> str:
    """La misma huella que sim/provenance.mjs: sha256 de sim/core.mjs, 12 caracteres."""
    import hashlib
    return hashlib.sha256((ROOT / "sim" / "core.mjs").read_bytes()).hexdigest()[:12]


def file_hashes(path: pathlib.Path) -> set[str]:
    """Huellas presentes en un CSV de sim/run.mjs; vacío si es anterior a la columna `modelo`."""
    with path.open() as f:
        head = f.readline().rstrip("\n").split(",")
        if not head or head[0] != "modelo":
            return set()
        return {line.split(",", 1)[0] for line in f if line.strip()}


def complete(path: pathlib.Path, seeds: int, generations: int) -> bool:
    """Completo sólo si tiene todas las filas Y lo produjo el núcleo actual. Antes bastaba con
    el número de filas, así que un archivo de otra versión del modelo se daba por bueno y el
    resumen mezclaba núcleos sin aviso."""
    if not path.exists():
        return False
    if file_hashes(path) != {model_hash()}:
        print(f"~ {path.name} es de otro núcleo (o no lleva huella): se rehace", flush=True)
        return False
    with path.open() as f:
        n = sum(1 for _ in f) - 1
    return n >= seeds * generations


def correr(a: argparse.Namespace) -> int:
    DATA.mkdir(parents=True, exist_ok=True)
    for arm, params in ARMS.items():
        for preset in PRESETS:
            out = DATA / f"{arm}_{preset}.csv"
            if complete(out, a.seeds, a.generations):
                print(f"= {out.name} ya está completo")
                continue
            cmd = ["node", str(ROOT / "sim" / "run.mjs"), "--preset", preset,
                   "--seeds", str(a.seeds), "--generations", str(a.generations),
                   "--jobs", str(a.jobs), "--out", str(out), "--quiet"]
            for k, v in params.items():
                cmd += ["--sweep", f"{k}={v}"]
            print("$", " ".join(cmd), flush=True)
            r = subprocess.run(cmd)
            if r.returncode != 0:
                print(f"falló {arm} {preset}", file=sys.stderr)
                return r.returncode
    return 0


def resumir(a: argparse.Namespace) -> int:
    import numpy as np
    import pandas as pd

    rng = np.random.default_rng(1)
    rows = []
    actual = model_hash()
    ajenos = [p.name for p in sorted(DATA.glob("*.csv")) if file_hashes(p) != {actual}]
    if ajenos:
        print(f"Se niega a resumir: {len(ajenos)} archivo(s) no son del núcleo {actual} "
              f"({', '.join(ajenos[:4])}{'…' if len(ajenos) > 4 else ''}). "
              "Rehazlos con `correr`.", file=sys.stderr)
        return 1
    for arm in ARMS:
        for preset in PRESETS:
            path = DATA / f"{arm}_{preset}.csv"
            if not path.exists():
                continue
            df = pd.read_csv(path)
            last = df[df["gen"] >= df["gen"].max() - a.last + 1]
            per_rep = last.groupby("seed")[[c for c in OUTCOMES if c in df.columns]].mean()
            for col in per_rep.columns:
                x = per_rep[col].dropna().to_numpy()
                if not len(x):
                    continue
                boot = np.median(rng.choice(x, size=(2000, len(x)), replace=True), axis=1)
                rows.append({"modelo": actual, "brazo": arm, "preset": preset, "observable": col,
                             "n_semillas": len(x), "mediana": np.median(x),
                             "ic95_bajo": np.percentile(boot, 2.5),
                             "ic95_alto": np.percentile(boot, 97.5)})
    out = ROOT / "analysis" / "mecanismos_resumen.csv"
    pd.DataFrame(rows).to_csv(out, index=False)
    print(f"✓ {out.relative_to(ROOT)} · {len(rows)} filas")
    return 0


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("correr")
    c.add_argument("--seeds", type=int, default=10)
    c.add_argument("--generations", type=int, default=30)
    c.add_argument("--jobs", type=int, default=25)
    r = sub.add_parser("resumir")
    r.add_argument("--last", type=int, default=10)
    a = p.parse_args()
    return correr(a) if a.cmd == "correr" else resumir(a)


if __name__ == "__main__":
    raise SystemExit(main())
