#!/usr/bin/env node
/**
 * Diagrama de fases de la respuesta a depletar el estroma.
 *
 * El modelo produce el signo que uno quiera para esa respuesta, porque depende del balance
 * entre dos cantidades que nadie ha fijado: la eficacia lítica del efector y la propensión
 * del tumor a diseminarse al soltarse el confinamiento. En vez de afirmar un signo, aquí se
 * mapea la frontera, de modo que la pregunta pase a ser "mide estos dos números y lee de qué
 * lado caes".
 *
 * Reparte las réplicas entre procesos, escribe cada una en cuanto termina y se reanuda, así
 * que una corrida larga se puede interrumpir sin perder trabajo.
 *
 *   node analysis/phase.mjs --nx 12 --ny 12 --seeds 12 --generations 25 --jobs 44
 *   node analysis/phase.mjs --immunity 1.2 --ny 12 --seeds 12      # una sola fila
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

const DEPLETED = {stroma: .14, xlink: .12, caf: .13};
const mean = a => a.reduce((s, x) => s + x, 0) / (a.length || 1);

/* ---------- proceso hijo: una réplica ---------- */
if (process.env.IH_PHASE_WORKER === "1") {
  const {runReplicate} = await import(path.join(HERE, "..", "sim", "core.mjs"));
  process.on("message", job => {
    if (job === "stop") return process.exit(0);
    try {
      const {im, iv, seed, gens, last} = job;
      const una = extra => {
        const {hist} = runReplicate({
          preset: "pdac", params: {immunity: im, invRate: iv, ...extra},
          seed, generations: gens,
        });
        const t = hist.slice(-last);
        return {tumor: mean(t.map(h => h.tumor)),
                kills: mean(t.map(h => h.kills_per_ctl_day)),
                dis: hist[hist.length - 1].disseminated};
      };
      process.send({...job, base: una({}), dep: una(DEPLETED)});
    } catch (e) {
      process.send({...job, error: String(e && e.message || e)});
    }
  });
}

/* ---------- proceso padre ---------- */
else {
  const NX = num("--nx", 4), NY = num("--ny", 4);
  const SEEDS = num("--seeds", 2), GENS = num("--generations", 10), LAST = num("--last", 4);
  const OUT = str("--out", path.join(HERE, "fases.csv"));
  const JOBS = Math.max(1, Math.min(num("--jobs", availableParallelism() - 1), 128));
  const resume = argv.includes("--resume");

  const fixedIm = argv.indexOf("--immunity") >= 0 ? num("--immunity", 1) : null;
  const IMMUNITY = fixedIm !== null ? [fixedIm]
    : Array.from({length: NX}, (_, i) => NX === 1 ? 1 : 0.4 + (2.0 - 0.4) * i / (NX - 1));
  const INVRATE = Array.from({length: NY}, (_, j) =>
    NY === 1 ? 0.0003 : 0.0001 * Math.pow(10, 1.0 * j / (NY - 1)));

  const MH = modelHash();
  const COLS = ["modelo", "immunity", "invRate", "seed",
                "tumor_intacto", "tumor_depletado", "d_tumor",
                "dis_intacto", "dis_depletado", "d_dis",
                "lisis_intacto", "lisis_depletado", "error"];

  let jobs = [];
  for (const im of IMMUNITY) for (const iv of INVRATE) for (let s = 0; s < SEEDS; s++) {
    jobs.push({im, iv, seed: 801 + s, gens: GENS, last: LAST});
  }
  const clave = j => `${j.im.toFixed(4)}|${j.iv.toExponential(4)}|${j.seed}`;

  fs.mkdirSync(path.dirname(path.resolve(OUT)), {recursive: true});
  const hechos = new Set();
  if (resume && fs.existsSync(OUT)) {
    for (const l of fs.readFileSync(OUT, "utf8").trim().split("\n").slice(1)) {
      const c = l.split(",");
      if (c.length > 3) hechos.add(`${(+c[1]).toFixed(4)}|${(+c[2]).toExponential(4)}|${c[3]}`);
    }
    process.stderr.write(`reanudando: ${hechos.size} réplicas ya estaban hechas\n`);
  } else {
    fs.writeFileSync(OUT, COLS.join(",") + "\n");
  }
  jobs = jobs.filter(j => !hechos.has(clave(j)));
  const total = jobs.length;
  if (!total) {process.stderr.write("nada pendiente\n"); process.exit(0);}

  const sink = fs.createWriteStream(OUT, {flags: "a"});
  process.stderr.write(`${IMMUNITY.length}×${INVRATE.length} celdas × ${SEEDS} semillas`
    + ` = ${total} réplicas · ${GENS} generaciones · ${JOBS} procesos\n`);

  let done = 0, fallidos = 0;
  const t0 = Date.now();
  const enCurso = new Map();

  await new Promise(resolve => {
    let live = 0;
    const siguiente = w => {
      const t = jobs.shift();
      if (t) {enCurso.set(w, t); w.send(t);} else w.send("stop");
    };
    const lanzar = () => {
      const w = fork(fileURLToPath(import.meta.url), [],
        {env: {...process.env, IH_PHASE_WORKER: "1"}});
      live++;
      w.on("message", msg => {
        enCurso.delete(w);
        const fila = msg.error
          ? [MH, msg.im.toFixed(4), msg.iv.toExponential(4), msg.seed,
             "", "", "", "", "", "", "", "", JSON.stringify(msg.error)]
          : [MH, msg.im.toFixed(4), msg.iv.toExponential(4), msg.seed,
             msg.base.tumor.toFixed(1), msg.dep.tumor.toFixed(1),
             (msg.dep.tumor - msg.base.tumor).toFixed(1),
             msg.base.dis.toFixed(1), msg.dep.dis.toFixed(1),
             (msg.dep.dis - msg.base.dis).toFixed(1),
             msg.base.kills.toFixed(2), msg.dep.kills.toFixed(2), ""];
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
        if (p) {enCurso.delete(w); jobs.unshift(p);
          process.stderr.write(`\n  worker caído (${code}); se reencola\n`);}
        if (jobs.length) lanzar(); else if (live === 0) resolve();
      });
      siguiente(w);
    };
    for (let i = 0; i < Math.min(JOBS, jobs.length); i++) lanzar();
  });

  sink.end();
  process.stderr.write(`\n✓ ${OUT}${fallidos ? ` · ${fallidos} fallidas` : ""}\n`);
  process.stderr.write("Para la figura:  python3 analysis/phase_plot.py "
    + `${OUT} --outdir analysis/figs\n`);
}
