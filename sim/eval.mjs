#!/usr/bin/env node
/**
 * Evalúa el modelo en una lista de puntos del espacio de parámetros.
 *
 * Pensado para corridas largas en cluster, así que:
 *  - escribe cada punto en cuanto termina, no al final: un job que toca el límite de pared
 *    conserva todo lo ya calculado;
 *  - tolera que un punto falle, lo registra con salidas vacías y sigue;
 *  - con --resume retoma un archivo existente y salta los puntos ya hechos.
 *
 *   node sim/eval.mjs puntos.json --out eval.csv --jobs 8 [--resume]
 *
 * Formato de entrada: [{params:{...}, seeds:2, generations:12, last:5}, ...]
 */
import {fork} from "node:child_process";
import {availableParallelism} from "node:os";
import fs from "node:fs";
import path from "node:path";
import {fileURLToPath} from "node:url";

const HERE = path.dirname(fileURLToPath(import.meta.url));

const OUT = ["kills_per_ctl_day", "tumor", "disseminated", "kappa",
             "frac_antigen_loss", "frac_mhc_loss", "cleared",
             "tumor_soft", "tumor_glyco", "tumor_press", "dist_median", "frac_in_nest",
             "gene_tcr", "gene_pd1", "gene_mmp", "gene_ifng", "gene_squeeze", "gene_cxcr4"];
const FROM_HIST = {
  kills_per_ctl_day: "kills_per_ctl_day", tumor: "tumor", disseminated: "disseminated",
  kappa: "kappa", frac_antigen_loss: "noag", frac_mhc_loss: "loss",
  cleared: h => (h.cleared ? 1 : 0),
  tumor_soft: "tumor_soft", tumor_glyco: "tumor_glyco", tumor_press: "tumor_press",
  dist_median: h => (h.dist_median ?? 0), frac_in_nest: "frac_in_nest",
  gene_tcr: "tcr", gene_pd1: "pd1", gene_mmp: "mmp", gene_ifng: "ifng",
  gene_squeeze: "squeeze", gene_cxcr4: "cxcr4",
};

/* ---------- proceso hijo ---------- */
if (process.env.IH_EVAL_WORKER === "1") {
  const {runReplicate} = await import(path.join(HERE, "core.mjs"));
  process.on("message", job => {
    if (job === "stop") return process.exit(0);
    const {point, index} = job;
    try {
      const {params, seeds = 2, generations = 12, last = 5} = point;
      const acc = Object.fromEntries(OUT.map(k => [k, 0]));
      for (let s = 1; s <= seeds; s++) {
        const {hist} = runReplicate({preset: "pdac", params, seed: 9000 + s, generations});
        const tail = hist.slice(-Math.min(last, hist.length));
        for (const k of OUT) {
          const f = FROM_HIST[k];
          const v = tail.reduce((sum, h) =>
            sum + (typeof f === "function" ? f(h) : (h[f] ?? 0)), 0) / tail.length;
          acc[k] += v / seeds;
        }
      }
      process.send({index, params: point.params, acc});
    } catch (e) {
      // Un punto que explota no debe tumbar una corrida de horas.
      process.send({index, params: point.params, error: String(e && e.message || e)});
    }
  });
}

/* ---------- proceso padre ---------- */
else {
  const argv = process.argv.slice(2);
  const file = argv[0];
  if (!file) throw new Error("falta el JSON de puntos");
  const get = (flag, dflt) => {
    const i = argv.indexOf(flag);
    return i >= 0 ? argv[i + 1] : dflt;
  };
  const out = get("--out", "eval.csv");
  const resume = argv.includes("--resume");
  const jobs = Math.max(1, Math.min(+get("--jobs", availableParallelism() - 1) || 1, 128));

  const points = JSON.parse(fs.readFileSync(file, "utf8"));
  const names = Object.keys(points[0].params);
  const header = ["punto", ...names, ...OUT, "error"].join(",");

  fs.mkdirSync(path.dirname(path.resolve(out)), {recursive: true});
  const hechos = new Set();
  if (resume && fs.existsSync(out)) {
    const lines = fs.readFileSync(out, "utf8").trim().split("\n");
    for (const l of lines.slice(1)) {
      const i = +l.split(",")[0];
      if (Number.isInteger(i)) hechos.add(i);
    }
    process.stderr.write(`reanudando: ${hechos.size} puntos ya estaban hechos\n`);
  } else {
    fs.writeFileSync(out, header + "\n");
  }
  const sink = fs.createWriteStream(out, {flags: "a"});

  let queue = points.map((point, index) => ({point, index}))
                    .filter(j => !hechos.has(j.index));
  const total = queue.length;
  if (!total) {process.stderr.write("nada pendiente\n"); process.exit(0);}

  let done = 0, fallidos = 0;
  const t0 = Date.now();
  const enCurso = new Map();          // worker → trabajo, para reencolar si el worker muere

  await new Promise(resolve => {
    let live = 0;
    const lanzar = () => {
      const w = fork(fileURLToPath(import.meta.url), [], {
        env: {...process.env, IH_EVAL_WORKER: "1"},
      });
      live++;
      w.on("message", msg => {
        enCurso.delete(w);
        const vals = msg.error ? OUT.map(() => "") : OUT.map(k => msg.acc[k].toFixed(6));
        sink.write([msg.index, ...names.map(n => msg.params[n]), ...vals,
                    msg.error ? JSON.stringify(msg.error) : ""].join(",") + "\n");
        if (msg.error) fallidos++;
        done++;
        const el = (Date.now() - t0) / 1000;
        process.stderr.write(`\r  ${done}/${total} puntos · ${el.toFixed(0)} s`
          + ` · ETA ${((el / done) * (total - done)).toFixed(0)} s`
          + (fallidos ? ` · ${fallidos} fallidos` : "") + "   ");
        siguiente(w);
      });
      w.on("exit", code => {
        live--;
        const pendiente = enCurso.get(w);
        if (pendiente) {                       // el worker murió con trabajo en la mano
          enCurso.delete(w);
          queue.unshift(pendiente);
          process.stderr.write(`\n  worker caído (código ${code}); se reencola el punto `
            + `${pendiente.index}\n`);
        }
        if (queue.length) lanzar();            // repone el worker y sigue
        else if (live === 0) resolve();
      });
      siguiente(w);
      return w;
    };
    const siguiente = w => {
      const t = queue.shift();
      if (t) {enCurso.set(w, t); w.send(t);}
      else w.send("stop");
    };
    for (let i = 0; i < Math.min(jobs, queue.length); i++) lanzar();
  });

  sink.end();
  process.stderr.write(`\n✓ ${out}${fallidos ? ` · ${fallidos} punto(s) fallido(s), `
    + `registrados con salidas vacías` : ""}\n`);
}
