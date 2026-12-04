# immune-hunters

Neuroevolución de linfocitos virtuales en un microambiente tumoral. Una población de
células inmunes, cada una con su propia red neuronal, evoluciona por selección a lo largo
de rondas sucesivas mientras el tumor prolifera, muta y es editado por la presión que
ellas mismas ejercen.

El modelo corre en dos lugares con **el mismo código**: una página interactiva para
explorar e inspeccionar, y un arnés de línea de comandos para barridos reproducibles en
el cluster. `sim/core.mjs` se extrae automáticamente de `web/index.html`, así que no hay
dos implementaciones que se desincronicen.

```
web/index.html            modelo + interfaz (fuente única del modelo)
sim/core.mjs              núcleo extraído, sin DOM, con PRNG sembrado
sim/run.mjs               arnés de barrido → CSV ordenado
tools/extract-core.py     regenera sim/core.mjs desde la página
cluster/sweep.sbatch      job array de SLURM
cluster/merge.sh          une las particiones del array
analysis/analyze.py       resumen entre semillas y figuras
data/                     salidas (no versionadas)
```

## El modelo

## La infiltración es un flujo

Los efectores no son una dotación fija que se reparte al inicio: **extravasan de los vasos
durante toda la ronda**, a una tasa que depende de la perfusión local, de la quimiocina y de la
activación endotelial por IFN-γ. La ronda arranca con `nSeed` linfocitos y la densidad se
construye sola. Eso cambia el estatus de una cantidad central: la densidad de linfocitos deja de
ser un parámetro que uno fija y pasa a ser un **resultado medible**, comparable con el conteo
por mm² de la imagen multiplex.

Una fracción de los vasos (`vesselIn`) es intratumoral, porque son los únicos que el estrés
sólido puede colapsar; con toda la vasculatura peritumoral, la compresión no tiene por dónde
excluir inmunidad.

**Lo que sale.** El contraste frío/caliente emerge sin ajustarlo: 240 y 225 linfocitos/mm² en
melanoma y mama triple negativo, contra 63 en páncreas. **Lo que no sale**: la compresión
vascular por estrés sólido no produce exclusión medible, ni siquiera con vasos intratumorales,
porque con la vascularidad del preset de PDAC hay apenas uno o dos y su contribución se pierde
frente a los peritumorales. El modelo dice que esa ruta necesitaría mucha más vasculatura
intratumoral para pesar; queda como predicción a contrastar, no como mecanismo demostrado.

Dos censuras a tener presentes: la densidad satura el tope de cómputo `maxAgents` en los
microambientes calientes, así que el contraste real es mayor que el que muestra el modelo; y el
repertorio circulante del que salen los reclutas tiene tamaño fijo, sin diversidad de TCR ni
expansión clonal en ganglio.

## Mecánica del tumor

El tumor no es un objeto pasivo que prolifera y muta: tiene mecánica propia, heredable y bajo
selección. Esto es lo que distingue al modelo, y la razón es que las rutas de escape mecánicas
se estudian poco frente a las moleculares.

**Mecánica celular por pares, al modo de PhysiCell.** Repulsión al solaparse y adhesión de corto
alcance, integradas con dinámica sobreamortiguada. La presión por célula es la suma de las
repulsiones y es la que inhibe la división por contacto, en lugar del conteo de vecinos que se
usaba antes. El estrés sólido del tejido sale de esa presión real, y comprime los vasos.

**Dos rasgos mecánicos heredables del tumor, con su compromiso:**

| rasgo | ventaja | costo | fundamento |
|---|---|---|---|
| blandura cortical | resiste la lisis; se deforma mejor para invadir | se comprime más y deja de dividirse antes bajo presión | Tello-Lafoz et al., *Immunity* 2021: los blancos con más actomiosina son más susceptibles a CTL y NK |
| glicocálix | estorba físicamente la sinapsis y aleja el contacto | radio efectivo mayor, más presión, menos división | mecánica del glicocálix en evasión inmune |

**Resultado: inmunoedición mecánica.** Con 3 semillas y 28 generaciones, bajo presión inmune el
glicocálix sube a 0.381 frente a 0.237 en el control sin lisis, y es más alto en las tres
semillas. La blandura sube a 0.366 frente a 0.289, pero de forma inconsistente entre semillas.
Es decir, **la vía del glicocálix aparece como ruta de escape seleccionable, junto a la pérdida
de antígeno y la de MHC-I**; la de la blandura todavía no se distingue del ruido. Con n = 3
esto es una señal, no un resultado: necesita el barrido del cluster.

```bash
node -e 'import("./sim/core.mjs").then(m=>{ ... })'   # ver analysis/validate.mjs
```

## Mecanobiología del microambiente, con parámetros medidos

La barrera estromal no es un factor de frenado inventado: es física con fuente.

| Ley | Implementación | Fuente |
|---|---|---|
| Velocidad contra densidad de colágeno | v(ρ) = 13.4 − 1.6ρ µm/min, con ρ∈[1,6] mg/mL | Sadjadi et al., *Biophys J* 2020 (10.2 / 7.2 / 5.4 µm/min a 2 / 4 / 5 mg/mL) |
| Límite estérico de poro | migración abolida bajo ~3 µm² de sección, modulable por proteólisis (MMP) y deformabilidad nuclear | Wolf et al., *J Cell Biol* 2013 |
| Guía por contacto | fibras alineadas torcen el rumbo y aceleran a lo largo del eje; cápsula tangencial (TACS-2) atrapa, fibras radiales (TACS-3) abren vías | Salmon et al., *JCI* 2012 |
| Retención por quimiocina | CXCL12 de iCAF frena al linfocito; `cxcr4block` simula AMD3100 | Feig et al., *PNAS* 2013 |
| Citotoxicidad aditiva | la muerte requiere ≥3 golpes subletales que se reparan con vida media de 50 min | Weigelin et al., *Nat Commun* 2021 |
| Rigidez | E = 0.8 + 10·colágeno·(0.5+0.5·entrecruzado) kPa; mecanotransducción de CAF y sinapsis | páncreas normal ~1–2 kPa, PDAC ~10 |

Comprobación independiente: con estos parámetros, y **sin ajustarlos a ese dato**, la tasa
de lisis converge a 2.5–4.9 células por linfocito por día en el preset de tejido laxo, dentro
del rango medido in vivo de 2–16 (mediana ≈4.5) de Halle et al., *Immunity* 2016. En el preset
desmoplásico cae a 0.3–1.1, que es el fenotipo de exclusión.

**Dualidad del estroma.** Los CAFs son agentes con estado continuo myCAF↔iCAF. El myCAF deposita
colágeno y entrecruzado, que confina al tumor y excluye al linfocito; el iCAF secreta CXCL12
retentiva. La rigidez y el TGF-β empujan hacia myCAF, la cercanía al tumor hacia iCAF. El estrés
sólido comprime los vasos, de modo que el estroma también asfixia al tumor, y al soltarse el
confinamiento la célula tumoral se vuelve migratoria.

## El modelo y la red

Cada linfocito lleva una red recurrente 25→12→5: cuatro de sus entradas son copia de su
propia capa oculta en el paso anterior, así que tiene **memoria de trabajo** y la evolución
puede moldear una búsqueda sostenida en lugar de pura reacción. Percibe el gradiente de quimiocina al frente y a
los lados, la densidad de colágeno aquí y adelante, TGF-β, oxígeno, supresión local por
Treg, el blanco más reconocible de su entorno (ángulo, distancia, grado de reconocimiento),
si está acoplado, su energía y su agotamiento. Decide giro, velocidad, formar sinapsis y
secretar MMP. La detección de blancos ocurre a **14 µm, escala de contacto**: no hay
teledetección, así que encontrar el tumor exige quimiotaxis y búsqueda.

Cuatro genes evolucionan, cada uno con su costo:

| gen | qué hace | qué cuesta |
|---|---|---|
| sesgo TCR↔NKR | reparte un mismo recurso entre reconocer antígeno sobre MHC-I y reconocer su ausencia | ningún clon cubre los dos modos de escape a la vez |
| PD-1 | alto, resiste la autorreactividad | alto se agota frente a PD-L1; bajo abre cross-reactividad de baja avidez contra epitelio sano |
| MMP | degrada colágeno y permite cruzar el estroma | energía, y los CAFs reponen la matriz |
| IFN-γ | restaura la presentación de MHC-I y crea blancos para el brazo TCR | induce PD-L1 y le quita blancos al brazo NKR |

**Memoria inmunológica.** Al cerrar cada ronda, los clones que de verdad lisaron dejan
descendencia de memoria que guarda el fenotipo de lo que encontraron. Se reclutan en rondas
siguientes (8 de 36 plazas), alcanzan antes su tasa lítica, resisten mejor el agotamiento y
una fracción ya reside en el tejido en vez de extravasar. La ventaja de un clon tipo T exige
que el antígeno contra el que se formó siga presentado; los clones tipo NK conservan una
ventaja entrenada, débil y no específica. La memoria se desgasta un 7% por ronda.

El microambiente tiene vasos por donde los linfocitos extravasan, un núcleo hipovascular
e hipóxico donde la lisis rinde menos, CAFs que siguen el frente invasor y lo encapsulan,
y Tregs que patrullan el borde. La muerte requiere sinapsis sostenida y apoptosis con
retraso. El tumor hereda MHC-I, antígeno y punto de ajuste de PD-L1 con mutación al
dividirse, y entre rondas la lesión recidiva desde los clones residuales, de modo que
cada población enfrenta el tumor que ella misma editó.

Unidades: 1 paso = 20 s, 1 px = 1 µm, campo de 900 × 675 µm, ronda de 2300 pasos ≈ 12.8 h.

**Lo que está comprimido o ausente.** La proliferación va acelerada ~50× respecto a un
tiempo de duplicación de días. La selección actúa sobre la red completa de un clon entre
rondas: no es maduración de afinidad ni expansión clonal. No hay ganglio linfático, cebado
por dendríticas, memoria, anticuerpos, complemento, macrófagos ni más checkpoints que
PD-1/PD-L1. La geometría es 2D y la difusión isotrópica, sin flujo intersticial. Los
parámetros son plausibles en orden de magnitud, no ajustados a datos: esto es un banco de
hipótesis, no un predictor.

## Correr un barrido

Sin dependencias más allá de Node ≥ 18:

```bash
# una condición, 10 semillas
node sim/run.mjs --preset pdac --seeds 10 --generations 40 --out data/pdac.csv

# rejilla de parámetros
node sim/run.mjs --preset pdac \
  --sweep stroma=0.1,0.5,0.9 --sweep antigen=0.2,0.5,0.8 \
  --seeds 20 --generations 60 --jobs 16 \
  --out data/sweep.csv --champions data/champions.jsonl

node sim/run.mjs --help
```

Presets: `pdac` (desmoplásico, hipovascular, frío), `tnbc` (proliferativo, PD-L1 alto),
`mel` (muy antigénico, control caliente). Cualquier parámetro del preset se puede barrer:
`stroma`, `xlink`, `tacs`, `confine`, `caf`, `icaf`, `vessel`, `mhcLoss`, `antigen`, `pdl1`,
`tgf`, `treg`, `doublingH`, más `policy` (1 = red recurrente, 0 = control nulo de caminata
persistente quimiotáctica), `cxcr4block` (bloqueo tipo AMD3100), `evolve` (0 congela los
genomas, **obligatorio al probar intervenciones**), `accel` (aceleración declarada de la
proliferación) y
`memory` (0/1, reclutamiento de memoria), `memBonus` (0/1, ventaja secundaria sin tocar el
reclutamiento) y `agLoss` (tasa de pérdida de antígeno; 0 la congela).

### Auditoría previa al cluster

Antes de gastar una reserva se auditó lo que se iba a ejecutar allá. Cuatro fallas habrían
costado horas de cómputo:

| falla | consecuencia en el cluster | corrección |
|---|---|---|
| `eval.mjs` escribía el CSV sólo al terminar | un job que toca el límite de pared perdía todo lo calculado | escribe cada punto en cuanto termina, y `--resume` retoma un archivo existente |
| un punto que lanzara excepción tumbaba la corrida completa | tras horas, `rows.map` fallaba sobre un hueco y no quedaba nada | el punto se registra con salidas vacías, el worker caído se repone y su trabajo se reencola |
| `fases.sbatch` usaba `python3` sin verificarlo | el array entero fallaría en nodos sin python en el PATH | la fila se calcula con `awk` |
| `sobol.sbatch` corría el Sobol completo aunque hubiera hecho el tamizaje | el costo es N·(2k+2): 19 parámetros en vez de 8 más que duplica la reserva | `--from-screen` lee la inercia de Morris y muestrea sólo lo que sobrevive |

También se corrigieron dos defectos del modelo que el muestreo habría explorado:

- La puerta estérica de poro era una sigmoide que **nunca llegaba a cero**: con sección nula
  seguía dejando pasar ~29% de la velocidad, lo que contradice el límite físico de Wolf 2013.
- `doublingH` sin guarda daba tasa de división infinita si el muestreo tocaba cero.

Y se eliminó el término `appr`, que ya no entraba en la aptitud pero seguía calculándose.

El flujo completo se verificó de punta a punta en pequeño: tamizaje de Morris, reducción de
dimensión, muestreo de Saltelli y análisis de Sobol.

### Auditoría de métodos: defectos encontrados y corregidos

| defecto | por qué importaba | corrección |
|---|---|---|
| la aptitud incluía un término de cercanía (`3·appr`) | premiaba acercarse al tumor en vez de lisarlo, y la política lo explotaba | aptitud = lisis − `wHealthy`·daño al sano, con el peso explícito y barrible |
| el colágeno depositado por CAFs se acumulaba sin recambio | la matriz tendía a saturarse a 1 en rondas largas | `ecm0` decae hacia el basal del preset; hay recambio |
| la división se limitaba contando vecinos dentro de 11 µm | no era mecánica sino un recuento arbitrario | inhibición por contacto según la presión mecánica real |
| la semilla de recidiva no transmitía los rasgos mecánicos | se reiniciaban cada ronda, de modo que no podían estar bajo selección | la semilla transmite blandura y glicocálix |
| toda la población de linfocitos moría en cada ronda | el observable espacial quedaba inmedible y la tasa se calculaba sobre horas que nadie vivió | gasto energético escalado por `burn`; la tasa es por linfocito-hora vivido |
| la distancia al tumor se reportaba sólo como mediana, y al cierre de la ronda | lo que se compara con imagen multiplex es la distribución, y al cierre ya no hay agentes vivos | instantánea a media ronda con percentiles 10/25/50/75/90 |
| constantes arbitrarias embebidas | no eran barribles ni auditables | expuestas como parámetros (`wHealthy`, `pressCrit`, `soft0`, `glyco0`, `immunity`) |

El parámetro `immunity:0` deja a los linfocitos presentes pero incapaces de lisar, y es el
control de selección que permite distinguir deriva de inmunoedición.

### Estado de validación: qué sobrevive y qué no

El modelo de agente es una **caminata persistente con sesgo quimiotáctico y arresto al
contacto**, con ganancia y persistencia evolucionadas. Se adoptó tras comprobar que supera a un
controlador neuronal recurrente (abajo), y porque ocho rasgos interpretables son calibrables
mientras que 365 pesos no lo son.

**Lo que resiste.** Con la mecánica parametrizada desde Sadjadi 2020 y Wolf 2013, y sin ajustar
a ese dato, la tasa de lisis cae dentro del rango medido in vivo de Halle 2016 (2–16 por
linfocito por día) en los tres microambientes: melanoma 4.9, mama triple negativo 4.3,
páncreas 2.9, cerca de la mediana medida de 4.5. Los rasgos evolucionados divergen de forma marcada entre microambientes, de modo
que el modelo discrimina contextos.

**Lo que NO resiste, y es lo importante.** Al cambiar el modelo de agente por el mejor, tres
resultados cualitativos que el modelo producía antes **se invirtieron**:

| resultado | con controlador neuronal | con caminata |
|---|---|---|
| depleción estromal | empeora el tumor (reproduce HALO-301) | lo mejora: 190 → 125 |
| memoria inmunológica | mejora el control | lo empeora: 118 → 163 |
| CXCR4 / retención | evoluciona a la baja (apoya AMD3100) | evoluciona al alza, 0.82 en PDAC |
| exclusión en PDAC | linfocitos fuera del nido | 33% entra al nido |

Ninguna de esas conclusiones era robusta al modelo de agente: dependían de que el brazo efector
fuera ineficaz. **Hoy el modelo no está lo bastante restringido como para que ninguna de sus
afirmaciones cualitativas sea confiable.** Antes de usarlo para sostener algo hay que (1) correr
el análisis de sensibilidad global en el cluster, (2) fijar con medición los pocos parámetros
que resulten influyentes —en particular la eficacia efectora, la tasa de diseminación y los
valores de MMP y deformabilidad que gobiernan la permeabilidad de la matriz— y (3) volver a
correr `analysis/validate.mjs`.

```bash
node sim/smoke_test.mjs                               # once invariantes del núcleo
node analysis/validate.mjs todo --seeds 5 --generations 25
```

`sim/smoke_test.mjs` comprueba invariantes, no que el programa no truene: reproducibilidad,
rangos de los genes, que la población no se extinga entera, que el observable espacial se pueda
medir, que `immunity:0` apague de verdad la lisis, que los rasgos mecánicos se hereden entre
rondas y que `evolve:0` congele los genes. Cada uno de esos puntos corresponde a un error real
que estuvo produciendo resultados interpretables sin lanzar ninguna excepción. **Correrlo
después de cada cambio al núcleo.**

### Correcciones de física, y por qué la exclusión sigue sin reproducirse

Cinco defectos mecánicos se diagnosticaron con medición, no por inspección:

| defecto | cómo se detectó | corrección |
|---|---|---|
| la proteólisis añadía una apertura constante de 7 µm² | con colágeno 0.9, `mmp=0.5` daba 3.63 µm² contra un crítico de 3.0, así que secretar MMP abría la barrera por densa que fuera la matriz | la MMP reduce la **densidad efectiva**, no añade apertura: 0.13 → 2.12 → 7.58 µm² para mmp 0 → 0.5 → 1 |
| el estrés sólido nunca pasaba de 0.24 y no comprimía nada | medido en los vasos: compresión del 1% | las células crecen antes de dividirse y el estrés usa un cierre continuo por empaquetamiento; con `confine` de 0 a 1 la perfusión intratumoral cae de 1.00 a 0.75 |
| un solo vaso intratumoral producía más reclutas que seis periféricos | quimiocina 0.93 en el intratumoral contra 0.02–0.05 en los periféricos, a 240–300 µm | los vasos peritumorales se colocan en el estroma externo, con quimiocina de 0.21–0.58 |
| la banda desmoplásica era una cáscara de 20–40 µm | el linfocito la cruzaba en 2 h de una ronda de 12.8 h | compartimento ancho con los nidos embebidos |
| la guía por fibras era un multiplicador débil de la rapidez | la quimiotaxis la dominaba sin dificultad | movilidad anisotrópica: libre a lo largo de la fibra, bloqueada al 92% a través |

**Y aun así el modelo no reproduce la exclusión.** Con los rasgos congelados, la fracción de
linfocitos periféricos que alcanza el nido pasa de 3% con `mmp=0` a 90% con `mmp=0.3`, y la
evolución lleva `mmp` a 0.72. Variar la alineación de fibras de 0 a 0.8 da 61, 60, 90, 66 y
77%: ruido, sin tendencia.

La razón es cuantitativa y conviene enunciarla porque define el siguiente paso. En una ronda
de 12.8 h, con quimiotaxis tirando hacia adentro y unos 100 µm de estroma que cruzar, basta
una velocidad radial de 0.3 µm/min para llegar. La exclusión real no es impermeabilidad sino
un **estado estacionario de semanas** donde el flujo que entra se equilibra con la muerte: para
reproducirla, el tiempo de cruce tiene que ser mucho mayor que la vida del efector, es decir
una barrera del orden de veinte veces más restrictiva, o un estroma mucho más grueso, o rondas
mucho más largas. No se ajustó ningún parámetro para forzar el resultado.

### La distribución espacial como blanco de calibración

La mediana de distancia del linfocito al tumor queda en 7 µm en páncreas, 56 en mama y 84 en
melanoma, con 87, 83 y 61% dentro del nido. El orden entre microambientes es el contrario al
observado en imagen multiplex humana. Esa distribución es el blanco de calibración, y los
parámetros que la gobiernan son los que el análisis de sensibilidad debe ordenar.

### El controlador neuronal: resultado negativo

Una caminata persistente con sesgo quimiotáctico, con sólo dos parámetros evolucionados
(ganancia y persistencia), **supera con claridad** a la red recurrente de 365 pesos en el
preset de PDAC, y la brecha no se cierra en 40 generaciones:

| generación | caminata, lisis/d | red, lisis/d |
|---|---|---|
| 5  | 9.49 | 0.49 |
| 20 | 8.84 | 2.19 |
| 39 | 5.95 | 1.23 |

Dos advertencias sobre cómo se llegó a esa tabla. Las dos primeras versiones del control nulo
estaban rotas a favor de la red: una no se arrestaba al contactar (daba exactamente 0 lisis) y
otra giraba usando el gradiente frente-atrás, que no indica hacia dónde girar. El resultado sólo
apareció al corregir el control. Cualquier comparación método contra método necesita que el
control esté tan cuidado como el método que se quiere defender.

La lectura razonable es que, con este presupuesto evolutivo y esta función de aptitud, el
espacio de 365 pesos no se explora lo suficiente, mientras que la política simple arranca cerca
del óptimo. Antes de afirmar nada sobre neuroevolución habría que sembrar la población
imitando la caminata y dejar que la evolución la refine, o reducir el espacio de búsqueda.
Mientras tanto, la contribución defendible de este modelo es la mecanobiología medida, la
dualidad del estroma y la coevolución inmunoedición–memoria, no el controlador neuronal.

```bash
node analysis/policy_contest.mjs --seeds 6 --generations 22
```

### Experimentos incluidos

```bash
# ¿de qué canal sensorial depende que encuentren al tumor?
node analysis/ablation.mjs data/champions.jsonl --seeds 6

# ¿la memoria sirve, y el escape antigénico la anula?
node analysis/rechallenge.mjs --seeds 8 --prime 18 --challenge 1 --ag-loss 0

# tamizaje de sensibilidad (Morris) y luego Sobol en el cluster
python3 analysis/sensitivity.py screen --replicates 10 --generations 15 --jobs 8
python3 analysis/sensitivity.py sobol  --samples 256 --generations 20 --jobs 32

# ¿cuánto del efecto es memoria y cuánto es sólo conservar clones probados?
node sim/run.mjs --preset pdac --sweep memory=0,1 --seeds 8 --generations 45 \
  --out data/memoria_onoff.csv
```

`rechallenge.mjs` mide **sólo la primera ronda** del re-desafío con `--challenge 1`, porque la
memoria se re-forma al cerrar cada ronda y a partir de ahí ya no se está midiendo la memoria
cebada. Y separa la persistencia clonal (los clones de memoria son genomas probados, mejores
que el promedio por sí solos) de la ventaja secundaria, con el brazo `memBonus=0`.

Cada réplica es determinista dada su semilla, así que una corrida se reproduce exactamente
con la misma línea de comandos.

### Cómo se resuelve la ambigüedad del modelo

El modelo produce el signo que uno quiera para la respuesta a depletar el estroma, porque ese
signo depende del balance entre dos cantidades que hoy nadie fijó: la **eficacia lítica del
efector** y la **propensión del tumor a diseminarse** al soltarse el confinamiento. Mientras
ambas sean libres, afirmar un signo es elegirlo.

La salida no es insistir con más mecanismos sino mapear la frontera, de modo que la pregunta
deje de ser "qué dice el modelo" y pase a ser "mide estos dos números y lee de qué lado caes".
Eso es lo que hace `analysis/phase.mjs`, sobre los parámetros `immunity` e `invRate`.

```bash
node analysis/phase.mjs --nx 4 --ny 4 --seeds 2 --generations 9
sbatch cluster/fases.sbatch                       # 12 filas × 12 columnas × 12 semillas
bash  cluster/merge_fases.sh analysis analysis/fases.csv
python3 analysis/phase_plot.py analysis/fases.csv --outdir analysis/figs
```

La salida está en formato largo, una fila por celda y semilla, con la huella del núcleo que la
produjo en la primera columna, de modo que no se puedan mezclar resultados de dos versiones del
modelo sin que se note. `phase_plot.py` raya las celdas cuyo signo no excluye al cero con las
semillas disponibles: ahí el modelo no afirma nada, y decirlo es parte del resultado.

Un mapa grueso (4 × 4 celdas, 2 semillas) ya muestra que depletar empeora en 12 de 16 celdas y
que el gradiente más claro corre a lo largo de la eficacia efectora: con efectores potentes
depletar siempre empeora, con efectores débiles tiende a ayudar. Con 2 semillas por celda, las
celdas individuales no son confiables; la frontera sólo queda definida con el barrido del
cluster.

Los dos números del plano son medibles en una plataforma de cultivo con matriz de densidad
controlada: la eficacia lítica por co-cultivo y la propensión invasiva por ensayo de invasión
al variar el confinamiento.

### En el servidor

El servidor de trabajo no tiene gestor de colas, así que no hay nada que encolar: un solo
proceso reparte el trabajo entre los núcleos disponibles.

```bash
nohup bash cluster/correr.sh fases 44  > logs/fases.log 2>&1 &
nohup bash cluster/correr.sh sobol 44  > logs/sobol.log 2>&1 &
tail -f logs/fases.log
```

El script corre primero las invariantes del núcleo y **no arranca si fallan**. Todas las
corridas escriben incrementalmente y aceptan `--resume`, así que se pueden interrumpir sin
perder trabajo.

### Notas de la versión anterior, con SLURM

```bash
sbatch cluster/sobol.sbatch                  # sensibilidad global sobre los 19 parámetros
sbatch cluster/fases.sbatch                  # diagrama de fases a resolución alta
sbatch cluster/sweep.sbatch                  # barrido de rejilla, editable dentro del script
bash cluster/merge.sh data/sweep data/sweep.csv
python3 analysis/analyze.py data/sweep.csv --last 10
```

El job array reparte las réplicas con `--shard i/n`, así que el número de tareas se
cambia sólo en la directiva `--array`.

## Salida

`sim/run.mjs` escribe un CSV ordenado, una fila por generación por réplica: identificación
(`preset`, `replicate`, `seed`, `gen`), resultado de la ronda (`tumor`, `kills`,
`healthy_kills`, `exhausted_dead`, `cleared`, `relapse`, `fitness_best`, `fitness_mean`),
genes promedio de la población (`gene_tcr`, `gene_pd1`, `gene_mmp`, `gene_ifng`), fenotipo
del tumor superviviente (`frac_mhc_loss`, `frac_antigen_loss`, `pdl1_surface`,
`pdl1_setpoint`, `mhc_mean`) y una columna por parámetro barrido.

`analysis/analyze.py` promedia las últimas generaciones de cada réplica, resume entre
semillas con mediana e intervalo bootstrap, y dibuja la estrategia evolucionada contra
cada parámetro, las trayectorias y la ruta de escape fijada por condición.

## Editar el modelo

El modelo vive en `web/index.html`. Después de tocarlo:

```bash
python3 tools/extract-core.py        # regenera sim/core.mjs
node -e 'import("./sim/core.mjs").then(m=>{
  const a=m.runReplicate({seed:7,generations:3}), b=m.runReplicate({seed:7,generations:3});
  console.log("determinista:", JSON.stringify(a.hist)===JSON.stringify(b.hist));})'
```

El extractor falla si el núcleo quedó con referencias al DOM, y la segunda línea comprueba
que la semilla sigue fijando la corrida.
