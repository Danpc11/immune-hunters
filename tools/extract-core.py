#!/usr/bin/env python3
"""Extrae el núcleo del modelo de web/index.html a sim/core.mjs.

La página es la fuente única del modelo: aquí sólo se le quita la interfaz y se
cambia Math.random() por un PRNG sembrado, para que la figura interactiva y el
barrido del cluster corran exactamente el mismo código.

Uso:  python3 tools/extract-core.py  (desde la raíz del repo)
"""
import re
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
PAGE = ROOT / "web" / "index.html"
OUT = ROOT / "sim" / "core.mjs"

HEADER = '''// Núcleo del modelo de Cazadores virtuales, sin DOM y con PRNG sembrado.
// Extraído automáticamente de web/index.html por tools/extract-core.py: no editar a mano,
// editar la página y volver a extraer, para que la figura y el cluster corran el mismo modelo.

let _s=1;
export function setSeed(s){_s=(s>>>0)||1;}
function rng(){                      // mulberry32: rápido, reproducible y suficiente aquí
  _s=(_s+0x6D2B79F5)>>>0;
  let t=_s;
  t=Math.imul(t^(t>>>15),t|1);
  t^=t+Math.imul(t^(t>>>7),t|61);
  return ((t^(t>>>14))>>>0)/4294967296;
}

'''

FOOTER = '''
/* ===================== API del arnés ===================== */
export {W,H,NIN,NH,NOUT,NW,POP,TICK_S,PRESETS,S,initWorld,step,composition,fitness};
export function getParams(){return P}

/* Parámetros por omisión, tal como los define la página. configure() parte de aquí en cada
 * llamada con reset: antes partía de lo que hubiera dejado la llamada anterior, de modo que un
 * parámetro fijado en una réplica (evolve:0, clonal:0, ...) se filtraba a la siguiente que
 * corriera en el mismo proceso. */
const P_DEFAULT=Object.assign({},P);

/** Fija microambiente y semilla sin tocar los genomas: para experimentos sobre una población dada.
 *  reset:false conserva los parámetros vigentes y sólo aplica los nuevos (intervenciones). */
export function configure({preset="pdac",params={},genTicks=2300,cap=620,seed=1,reset=true}={}){
  if(seed!==null)setSeed(seed);
  if(reset){S.hist=[];S.gen=0;S.champ=null;S.seed=null;S.relapse=false;S.memory=[];S.deck=null;S.T=0;S.sd=null;
    for(const k of Object.keys(Pnext))delete Pnext[k];Object.assign(Pnext,P_DEFAULT);}
  Object.assign(Pnext,{cap,genTicks},PRESETS[preset]||{},params);
}

/**
 * Corre una réplica completa: una población evoluciona `generations` rondas
 * en un microambiente dado. Devuelve el historial por generación y el campeón final.
 * @param {{preset?:string, params?:object, generations?:number, seed?:number, genTicks?:number}} opt
 */
export function runReplicate(opt={}){
  const {generations=40}=opt;
  S.genomes=null;
  configure(opt);
  initWorld();
  for(let g=0;g<generations;g++){while(!step());}
  return {hist:S.hist.slice(),champion:S.champ&&{
    genes:{tcr:S.champ.tcr,pd1:S.champ.pd1,mmp:S.champ.mmp,ifng:S.champ.ifng,
      squeeze:S.champ.squeeze,cxcr4:S.champ.cxcr4,kchemo:S.champ.kchemo,persist:S.champ.persist},
    w:Array.from(S.champ.w,v=>+v.toFixed(5))}};
}
'''


def main() -> int:
    js = re.search(r"<script>([\s\S]*)</script>", PAGE.read_text()).group(1)
    i = js.index("const W=900,H=675")
    j = js.index("/* ===================== Interfaz ===================== */")
    core = js[i:j].replace('  if(typeof document!=="undefined")onGeneration();\n', "")

    for forbidden in ("onGeneration", "document", "window", "requestAnimationFrame"):
        if forbidden in core:
            print(f"ERROR: el núcleo extraído todavía menciona {forbidden}", file=sys.stderr)
            return 1

    n = core.count("Math.random()")
    core = core.replace("Math.random()", "rng()")
    OUT.write_text(HEADER + core + FOOTER)
    print(f"{OUT.relative_to(ROOT)} escrito · {n} llamadas a Math.random() sembradas")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
