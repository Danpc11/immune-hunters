/** Huella del núcleo del modelo, para que cada salida diga qué código la produjo. */
import {createHash} from "node:crypto";
import fs from "node:fs";
import path from "node:path";
import {fileURLToPath} from "node:url";

const HERE = path.dirname(fileURLToPath(import.meta.url));

export function modelHash() {
  try {
    const src = fs.readFileSync(path.join(HERE, "core.mjs"), "utf8");
    return createHash("sha256").update(src).digest("hex").slice(0, 12);
  } catch {
    return "desconocido";
  }
}
export function stamp(extra = {}) {
  return {modelo: modelHash(), fecha: new Date().toISOString(), ...extra};
}
