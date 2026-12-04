#!/usr/bin/env node
/**
 * Calibración de la barrera estromal del preset de PDAC contra imagen humana.
 *
 * Muestrea el espacio de los cinco parámetros que gobiernan la permeabilidad del estroma y
 * la residencia del efector, y mide los observables comparables con imagen multiplex:
 * densidad de CD8 por compartimento, fracción intraepitelial y cruce del estroma.
 *
 *   node analysis/calibrar.mjs --diseno lhs --n 256 --seeds 3 --quema 8 --conservar 6 --jobs 25
 *   node analysis/calibrar.mjs --diseno rejilla --seeds 2 --quema 4 --conservar 4 --jobs 8
 *
 * Esto NO puntúa: escribe los observables crudos, una fila por punto y semilla. La puntuación
 * contra los objetivos vive en analysis/calibrar_score.py y se recalcula en segundos. La
 * separación es deliberada: corregir un objetivo o cambiar una tolerancia no debe costar otra
 * corrida de horas, y así los observables quedan en el archivo aunque los objetivos cambien.
 *
 * Dos decisiones que condicionan la validez de lo que sale:
 *
 *  evolve:0, siempre. Con el repertorio libre, la evolución compensa cualquier barrera que se
 *  imponga (sube mmp, sube squeeze) y los parámetros dejan de ser identificables: distintas
 *  combinaciones dan el mismo observable. La calibración se hace con el repertorio congelado;
 *  sólo después se vuelve a soltar la evolución para ver qué selecciona la barrera calibrada.
 *
 *  continuo:1 y rondas de quema. Lo que mide la imagen es un estado estacionario entre influjo
 *  y pérdida, no el transitorio de una ronda que arranca con el tejido recién sembrado. Las
 *  primeras `--quema` rondas se descartan y el observable es la media de las `--conservar`
 *  últimas. La columna `deriva` reporta la pendiente de til_frac_tumor sobre esa ventana: si no
 *  es pequeña, el punto no llegó a estacionario y su fila no debe puntuarse.
 */
import {fork} from "node:child_process";
import {availableParallelism} from "node:os";
import fs from "node:fs";
import path from "node:path";
import {fileURLToPath} from "node:url";
import {modelHash} from "../sim/provenance.mjs";

const HERE = path.dirname(fileURLToPath(import.meta.url));
const argv = process.argv.slice(2);
const num = (f, d) => {const i = argv.indexOf(f); return i >= 0 ? +argv[i + 1] : d;};
const str = (f, d) => {const i = argv.indexOf(f); return i >= 0 ? argv[i + 1] : d;};

/* Rangos de muestreo. Cada uno con el porqué de sus extremos, para que el que lea la tabla
 * sepa qué se exploró y qué no.
 *
 * Los tres primeros son de arquitectura, y van aquí porque el piloto mostró que dominan sobre
 * los de movilidad: con una masa tumoral confluente ningún parámetro de migración producía
 * exclusión, y con glándulas separadas 40 µm el compartimento estromal de 50–150 µm casi no
 * existe, de modo que su densidad sale cero por geometría y no por barrera. La literatura da el
 * tamaño de las glándulas (<500 µm, decenas a ~200 µm en la mayoría) y la fracción estromal
 * (40–80% del área), pero NO da la separación típica entre glándulas ni los nidos por mm²:
 * `separaUm` y `nidos` son parámetros libres que hay que ajustar aquí o medir en imagen propia.
 */
const RANGOS = {
  // Separación mínima entre bordes de glándulas, µm. Fija si existe o no un compartimento
  // estromal de 50–150 µm que cruzar, así que es el eje más influyente del diseño.
  separaUm: [20, 180],
  // Diámetro medio de la glándula, µm. El extremo alto se acerca a la variante de conducto
  // grande, que es menos del 10% de los PDAC.
  nidoUm: [50, 200],
  // Probabilidad por paso de que un macrófago perivascular retenga a un linfocito en contacto
  // (Peranzoni 2018). 0 equivale a depletar con anti-CSF1R.
  macroCapt: [0, 0.20],
  /* Tasa de extravasación por vaso y por paso. Entra al diseño porque un barrido de un eje
   * mostró que era el parámetro que de verdad fijaba la densidad intratumoral: con el valor
   * por omisión (0.022) el modelo da ~490 CD8/mm² dentro del nido, unas doce veces la cifra
   * humana, y bajarlo a 0.006 la deja en 88 [72, 95], dentro de la banda medida de 10–91, sin
   * necesidad de acortar la vida del efector a valores implausibles. Calibrar la barrera sin
   * calibrar el influjo ajusta la salida del sistema compensando un caudal de entrada mal
   * puesto, que es la forma más fácil de acertar el número por la razón equivocada. */
  recruit: [0.001, 0.025],
  /* Agotamiento crónico por paso. Es la hipótesis del escalón: si el agotamiento se acumula
   * con la exposición a TGF-β e hipoxia durante el tránsito, el que tarda en cruzar llega sin
   * servir, y la exclusión FUNCIONAL aparece sin necesidad de que nada impida el paso. Por
   * debajo de 0.0005 la recuperación (0.00035 por paso) se lo come y no hay acumulación. */
  exChronic: [0, 0.004],
  // Egreso por paso del efector no comprometido. 0.00012 ≈ 16 h de residencia mediana; el
  // extremo alto ≈ 4 h. Separa residencia de muerte, que `lifeH` tenía que hacer a la vez.
  egress: [0, 0.0005],
  /* Holgura entre vaso y borde del nido al sembrar, µm. Entra al diseño porque resultó ser el
   * eje que de verdad mueve la exclusión funcional: con 18 µm, 9 de 13 vasos acaban dentro de
   * la máscara tumoral o en su margen cuando el tumor crece, el linfocito nace pegado al nido y
   * ningún mecanismo posterior deshace dónde nació. */
  vesselClearUm: [15, 220],
  // Guía por contacto contra quimiotaxis (Hartmann 2014): el sesgo quimiotáctico se multiplica
  // por 1 − guideChemo·ecm. 0 = la matriz no estorba la quimiotaxis; 1 = en colágeno saturado
  // el linfocito migra pero deja de seguir el gradiente.
  guideChemo: [0, 1],
  // Residencia del efector en el tejido, horas. 0 desactiva la pérdida propia y deja sólo el
  // gasto energético. El rango cubre desde un efector de horas hasta uno de varios días.
  lifeH: [0, 96],
  // Cooptación vascular: distancia al borde tumoral (µm) a la que un vaso se vuelve anérgico.
  // Negativo la desactiva. El extremo alto apaga casi todo el reclutamiento peritumoral.
  cooptUm: [-1, 60],
  // Desprendimiento de la sinapsis improductiva, minutos. 0 = el linfocito no se suelta nunca.
  // El rango alto equivale a sinapsis de media hora, que ya es un arresto sostenido.
  dwellMin: [0, 30],
};
const NOMBRES = Object.keys(RANGOS);

/* Observables que se escriben. Los seis que pediste, más los diagnósticos sin los cuales no se
 * pueden interpretar: la distancia de entrada de la cohorte, su desplazamiento propio y la
 * velocidad implícita del cruce. */
const OBS = ["til_mm2", "til_tumor_mm2", "til_margin_mm2", "til_stroma_mm2",
             "til_frac_tumor", "infil_ratio", "til_prox20", "prox20_mm2",
             "fun_tumor_mm2", "fun_margin_mm2", "fun_stroma_mm2", "fun_frac", "fun_frac_tumor",
             "egresos",
             "cross_frac", "cross_h", "cross_n", "cross_d0", "cross_desp", "cross_v",
             "cross_muerte",
             "n_agents", "tumor", "kills_per_ctl_day", "area_tumor_mm2",
             "recruits_in", "recruits_out", "dist_median"];

const media = a => {const v = a.filter(x => x !== null && x !== undefined && Number.isFinite(x));
                    return v.length ? v.reduce((s, x) => s + x, 0) / v.length : null;};
/** Pendiente por ronda de una serie, para detectar que la ventana aún no es estacionaria. */
function pendiente(y) {
  const v = y.map((x, i) => [i, x]).filter(([, x]) => Number.isFinite(x));
  if (v.length < 3) return null;
  const n = v.length, mx = media(v.map(p => p[0])), my = media(v.map(p => p[1]));
  let sxy = 0, sxx = 0;
  for (const [x, yy] of v) {sxy += (x - mx) * (yy - my); sxx += (x - mx) ** 2;}
  return sxx > 0 ? sxy / sxx : null;
}

/* ---------- proceso hijo: una réplica ---------- */
if (process.env.IH_CAL_WORKER === "1") {
  const {runReplicate} = await import(path.join(HERE, "..", "sim", "core.mjs"));
  process.on("message", job => {
    if (job === "stop") return process.exit(0);
    try {
      const {punto, seed, quema, conservar, continuo} = job;
      const {hist} = runReplicate({
        preset: "pdac",
        // evolve:0 es obligatorio aquí, ver cabecera. El resto del preset queda intacto: se
        // calibra la barrera, no se reajusta el microambiente entero.
        params: {...punto, continuo, evolve: 0},
        seed, generations: quema + conservar,
      });
      const v = hist.slice(-conservar);
      const acc = Object.fromEntries(OBS.map(k => [k, media(v.map(h => h[k]))]));
      process.send({...job, acc, deriva: pendiente(v.map(h => h.til_frac_tumor)),
                    rondas: hist.length});
    } catch (e) {
      process.send({...job, error: String(e && e.message || e)});
    }
  });
}

/* ---------- proceso padre ---------- */
else {
  const DISENO = str("--diseno", "lhs");
  const N = num("--n", 64);
  const SEEDS = num("--seeds", 3);
  const QUEMA = num("--quema", 8), CONSERVAR = num("--conservar", 6);
  const CONTINUO = num("--continuo", 1);
  const OUT = str("--out", path.join(HERE, "calibracion.csv"));
  const JOBS = Math.max(1, Math.min(num("--jobs", availableParallelism() - 1), 128));
  const resume = argv.includes("--resume");
  const semilla0 = num("--semilla-base", 5100);

  /* Muestreo. LHS estratifica cada eje, así que con N puntos cada parámetro queda cubierto en
   * todo su rango; una rejilla de 4 ejes gasta N^4 para la misma cobertura marginal. La rejilla
   * queda disponible porque para leer un efecto marginal a ojo sigue siendo más clara. */
  /* Barrido de un solo eje. Fijar los demás parámetros y recorrer uno es lo que hace falta para
   * responder "¿puede este eje por sí solo llevar al observable hasta el blanco?", que es una
   * pregunta distinta de "¿cuál es el óptimo conjunto?" y mucho más barata. Los parámetros
   * fijados salen del diseño y se pasan tal cual a cada réplica.
   *   --fijar nidoUm=90,guideChemo=0      fija esos valores y los saca del muestreo
   *   --eje separaUm=20,60,100,140,180    recorre ese eje con los valores dados
   */
  const FIJOS = Object.fromEntries((str("--fijar", "") || "").split(",").filter(Boolean)
    .map(t => {const [k, v] = t.split("="); return [k.trim(), +v];}));
  const EJE = str("--eje", null);
  for (const k of Object.keys(FIJOS)) if (!(k in RANGOS) && !Number.isFinite(FIJOS[k])) {
    console.error(`--fijar: valor no numérico para ${k}`); process.exit(2);
  }

  let puntos = [];
  if (EJE) {
    const [nom, lista] = EJE.split("=");
    if (!lista) {console.error("--eje pide nombre=v1,v2,v3"); process.exit(2);}
    puntos = lista.split(",").map(v => ({[nom.trim()]: +v}));
    // los ejes del diseño que no se recorren y no se fijaron quedan en su valor del preset
    const libres = NOMBRES.filter(n => n !== nom.trim() && !(n in FIJOS));
    if (libres.length) {
      process.stderr.write(`--eje: ${libres.join(", ")} se quedan en el valor del preset;`
        + " fíjalos con --fijar si quieres que consten en la tabla.\n");
    }
  } else if (DISENO === "rejilla") {
    const EJES = {separaUm: [30, 90, 160], nidoUm: [70, 120, 180], macroCapt: [0, 0.08, 0.18],
                  recruit: [0.003, 0.008, 0.020],
                  guideChemo: [0, 0.5, 0.9], lifeH: [0, 12, 48], cooptUm: [-1, 10, 40],
                  dwellMin: [0, 5, 20]};
    const ejesLibres = NOMBRES.filter(n => !(n in FIJOS));
    const rec = (i, acc) => {
      if (i === ejesLibres.length) {puntos.push({...acc}); return;}
      for (const v of EJES[ejesLibres[i]]) rec(i + 1, {...acc, [ejesLibres[i]]: v});
    };
    rec(0, {});
    if (puntos.length > 400) {
      process.stderr.write(`Aviso: la rejilla son ${puntos.length} puntos × ${SEEDS} semillas.`
        + " Con siete ejes la rejilla crece como 3^7; usa --diseno lhs salvo que quieras"
        + " leer un efecto marginal concreto.\n");
    }
  } else {
    // Hipercubo latino con PRNG propio y sembrado: el diseño se reproduce exactamente.
    let s = (num("--semilla-diseno", 20261203) >>> 0) || 1;
    const r = () => {s = (s + 0x6D2B79F5) >>> 0; let t = s;
      t = Math.imul(t ^ (t >>> 15), t | 1); t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;};
    const col = {};
    for (const n of NOMBRES) {
      if (n in FIJOS) continue;
      const [lo, hi] = RANGOS[n];
      const idx = Array.from({length: N}, (_, i) => i);
      for (let i = N - 1; i > 0; i--) {const j = (r() * (i + 1)) | 0; [idx[i], idx[j]] = [idx[j], idx[i]];}
      col[n] = idx.map(k => lo + (hi - lo) * (k + r()) / N);
    }
    puntos = Array.from({length: N}, (_, i) =>
      Object.fromEntries(NOMBRES.filter(n => !(n in FIJOS))
        .map(n => [n, +col[n][i].toFixed(4)])));
  }

  if (Object.keys(FIJOS).length) puntos = puntos.map(p => ({...FIJOS, ...p}));

  const MH = modelHash();
  /* Columnas de parámetros: las que de verdad varían o se fijaron en esta corrida. Incluye las
   * que no son ejes del diseño, porque --eje acepta cualquier parámetro del modelo y una
   * columna que no se escribe es una corrida que no se puede interpretar después. */
  const COLP = [...new Set([...NOMBRES.filter(n => n in puntos[0]), ...Object.keys(puntos[0])])];
  const COLS = ["modelo", "punto", ...COLP, "continuo", "seed", "quema", "conservar",
                ...OBS, "deriva", "error"];

  let trabajos = [];
  puntos.forEach((punto, i) => {
    for (let s = 0; s < SEEDS; s++) {
      trabajos.push({punto, idx: i, seed: semilla0 + s, quema: QUEMA, conservar: CONSERVAR,
                     continuo: CONTINUO});
    }
  });
  const clave = j => `${j.idx}|${j.seed}`;

  fs.mkdirSync(path.dirname(path.resolve(OUT)), {recursive: true});
  const hechos = new Set();
  if (resume && fs.existsSync(OUT)) {
    for (const l of fs.readFileSync(OUT, "utf8").trim().split("\n").slice(1)) {
      const c = l.split(",");
      if (c.length > 7) hechos.add(`${c[1]}|${c[1 + COLP.length + 2]}`);
    }
    process.stderr.write(`reanudando: ${hechos.size} réplicas ya estaban hechas\n`);
  } else {
    fs.writeFileSync(OUT, COLS.join(",") + "\n");
  }
  trabajos = trabajos.filter(j => !hechos.has(clave(j)));
  const total = trabajos.length;
  if (!total) {process.stderr.write("nada pendiente\n"); process.exit(0);}

  const sink = fs.createWriteStream(OUT, {flags: "a"});
  process.stderr.write(`${puntos.length} puntos (${DISENO}) × ${SEEDS} semillas = ${total}`
    + ` réplicas · ${QUEMA}+${CONSERVAR} rondas · continuo=${CONTINUO} · ${JOBS} procesos\n`);

  let done = 0, fallidos = 0;
  const t0 = Date.now();
  const enCurso = new Map();

  await new Promise(resolve => {
    let live = 0;
    const siguiente = w => {
      const t = trabajos.shift();
      if (t) {enCurso.set(w, t); w.send(t);} else w.send("stop");
    };
    const lanzar = () => {
      const w = fork(fileURLToPath(import.meta.url), [],
        {env: {...process.env, IH_CAL_WORKER: "1"}});
      live++;
      w.on("message", msg => {
        enCurso.delete(w);
        const n = v => (v === null || v === undefined || !Number.isFinite(v)) ? "" : (+v).toFixed(6);
        const fila = [MH, msg.idx, ...COLP.map(k => msg.punto[k]), msg.continuo, msg.seed,
                      msg.quema, msg.conservar,
                      ...(msg.error ? OBS.map(() => "") : OBS.map(k => n(msg.acc[k]))),
                      msg.error ? "" : n(msg.deriva),
                      msg.error ? JSON.stringify(msg.error) : ""];
        sink.write(fila.join(",") + "\n");
        if (msg.error) fallidos++;
        done++;
        const el = (Date.now() - t0) / 1000;
        process.stderr.write(`\r  ${done}/${total} · ${el.toFixed(0)} s`
          + ` · ETA ${((el / done) * (total - done)).toFixed(0)} s`
          + (fallidos ? ` · ${fallidos} fallidas` : "") + "   ");
        siguiente(w);
      });
      w.on("exit", code => {
        live--;
        const p = enCurso.get(w);
        if (p) {enCurso.delete(w); trabajos.unshift(p);
          process.stderr.write(`\n  worker caído (${code}); se reencola el punto ${p.idx}\n`);}
        if (trabajos.length) lanzar(); else if (live === 0) resolve();
      });
      siguiente(w);
    };
    for (let i = 0; i < Math.min(JOBS, trabajos.length); i++) lanzar();
  });

  sink.end();
  process.stderr.write(`\n✓ ${OUT}${fallidos ? ` · ${fallidos} fallidas` : ""}\n`);
  process.stderr.write("Para puntuar contra los objetivos:  python3 analysis/calibrar_score.py "
    + `${OUT} --objetivos analysis/objetivos_pdac.json\n`);
}
