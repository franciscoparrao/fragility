# Validación de `fragility`

Objetivo declarado en `CLAUDE.md`: *"Paridad contra OpenQuake risk / benchmarks GEM."*

## Qué se valida acá (y qué no)

La cadena sísmica ya valida sus capas aguas arriba, y este harness NO las repite:

- **GMPEs punto a punto**: `tremor` vs hazardlib, paridad 1e-8 en ln(mediana)/φ/τ
  (`tremor/crates/tremor-core/src/gmpe/*` + `tremor/validation/reference/gmpe_reference.py`).
- **Peligro (Cornell-McGuire sobre la zonación real de Chile)**: `asperity/validation/`
  vs hazardlib sobre las mismas fuentes reales (`ssm_chile.xml`), con brechas
  conocidas y documentadas allá (geometría de ruptura, ~0.5–2x según componente).

Lo que valida ESTE harness es la capa nueva de `fragility` — fragilidad
lognormal → distribución de estados de daño → razón de pérdida esperada →
pérdida de escenario y AAL — contra el cálculo nativo de
`openquake.risklib.scientific` y `openquake.hazardlib`.

## Cómo correr

```bash
# venv (una vez): misma receta que asperity/validation (pin de gdal al sistema)
python3 -m venv ~/venvs/openquake
cd ~/venvs/openquake
echo "gdal==$(gdal-config --version)" > constraints.txt
./bin/pip install "gdal==$(gdal-config --version)"
./bin/pip install openquake.engine fiona -c constraints.txt

cd /ruta/a/fragility
~/venvs/openquake/bin/python validation/openquake_risk_parity.py
```

El script compila y corre `examples/oq_risk_side.rs` (lado fragility) vía
cargo, computa el lado OpenQuake, compara y escribe
`openquake_risk_parity_result.json`. Los números de referencia están
horneados en `crates/fragility-core/tests/openquake_reference.rs`, que corre
con `cargo test` normal (sin Python) — el patrón de asperity.

Correlación espacial (sección E), en dos pasos:

```bash
cargo run --release --example corr_dump > /tmp/corr_dump.json
~/venvs/openquake/bin/python validation/openquake_spatial_correlation_parity.py /tmp/corr_dump.json
```

El efecto está además horneado en un test determinista sin Python
(`corr::tests::correlation_fattens_compact_tail_but_not_disperse`).

Benchmark GEM de riesgo (sección F):

```bash
cargo run --release -q --example gem_risk_side > /tmp/gem_risk.json
~/venvs/openquake/bin/python validation/openquake_gem_risk_parity.py /tmp/gem_risk.json
```

Números horneados sin Python en `tests/openquake_reference.rs::gem_risk_matches_openquake_classical`.

## Equivalencia de modelos (sin desajuste de modelo, por construcción)

- **Fragilidad**: OQ `FragilityFunctionContinuous` se parametriza con
  (media, desviación) de la lognormal en unidades de IM. Para nuestra
  (θ = mediana, β = sigma-ln): `mean = θ·exp(β²/2)`,
  `stddev = mean·√(exp(β²)−1)` — con eso la CDF de OQ se reduce
  algebraicamente a Φ(ln(im/θ)/β), la misma curva. Toda discrepancia restante
  es de implementación/discretización, no de modelo.
- **Mecanismo**: `scenario_loss` usa `Bssa14::default()` (= `Unspecified`),
  que no es alcanzable vía `rake` en OQ (mismo hallazgo de la paridad de
  tremor). La paridad de escenario se hace con **strike-slip (rake=0) en
  ambos lados**; un test aparte (tripwire) verifica que el caso `Unspecified`
  real queda pegado al SS validado (difieren solo en e0 vs e1 de BSSA14).
- **Distancia**: Rjb de fuente puntual = distancia epicentral plana
  (`tremor::distance::rjb_point`), replicada tal cual en el script — es una
  decisión de modelado compartida, no un objeto de validación.

## Resultados (2026-07-17, openquake-engine 3.25.1)

### A. Escenario (M7.0 demo, 3 activos, BSSA14 SS, fragilidad demo)

| Activo | Rjb (km) | PGA OQ (g) | PGA fragility (g) | Pérdida OQ | Pérdida fragility | ratio |
|---|---|---|---|---|---|---|
| (-71.6, -33.0) | 5.6 | 0.37256 | 0.37256 | 31 955.4 | 31 955.4 | 1.00000 |
| (-71.7, -33.1) | 10.9 | 0.26072 | 0.26072 | 45 773.3 | 45 773.2 | 1.00000 |
| (-70.65, -33.45) | 98.9 | 0.03245 | 0.03245 | 355.2 | 355.2 | 1.00001 |

**Paridad esencialmente exacta** (≤1e-5 relativo): mismo modelo, misma
matemática, verificado extremo a extremo (distancia → GMPE → fragilidad →
pérdida). El total con `Unspecified` real da ratio U/SS = 0.9408 (solo el
término de mecanismo de BSSA14 a M7) — cubierto por el test tripwire.

### B. AAL desde curva de peligro fija (aísla la capa de riesgo)

Misma curva de 7 niveles en ambos lados; OQ vía
`scientific.classical_damage(investigation_time=1)` × razones de daño:

| | AAL / valor expuesto |
|---|---|
| OpenQuake classical_damage | 8.1741e-3 |
| fragility `aal_from_curve` | 8.0716e-3 |
| **ratio** | **0.9875** |

Diferencia ~1.3%, de **discretización**: fragility integra por punto medio en
los bines de la curva dada; OQ re-muestrea la curva de peligro a su propia
grilla interna. (Hasta el 2026-11-20 el ratio era 0.9629: `aal_from_curve`
descartaba la tasa sobre el último nivel, 1.0 g aquí; ver F3.) No es una brecha de modelo (un error de modelo
rompería la banda ±10% del test por mucho).

### C. Calibración de fragilidad por tipología (2026-07-18)

Las curvas por tipología de `FragilitySet::gem_chile()` provienen del modelo
global de GEM — **Martins & Silva (2021)**, Bull. Earthquake Eng. 19:6719-6745,
repo oficial `github.com/lmartins88/global_fragility_vulnerability`
(**CC BY-SA 4.0**), sucesor del modelo SARA (Villar-Vega et al. 2017) — la
misma familia GEM que la zonación sísmica de `asperity`.

- `validation/data/gem_fragility/`: copia de las curvas fuente (fragilidad +
  vulnerabilidad, IM=PGA) de las 6 clases usadas + licencia.
- `validation/reference/fit_gem_fragility.py`: regresión probit → (θ, β) por
  estado, y mínimos cuadrados de la vulnerabilidad oficial → razones de daño.
  **Ajuste exacto** (error 0.0000): las curvas GEM son lognormales puras y su
  modelo de consecuencia es [0.05, 0.20, 0.60, 1.00] — `gem_chile()` es una
  reparametrización sin pérdida del modelo oficial.
- Mapeo tipología censal → clase GEM documentado en `fragility.rs` (incluida
  la decisión de `precarious` → W-WWD y no MUR, que era menos frágil que adobe).

⚠ Nota de calibración absoluta: con las curvas GEM el AAL de la cartera piloto
baja ~8x respecto del placeholder HAZUS (0.51% → 0.06% del valor expuesto).
El nivel absoluto probablemente SUBESTIMA: Vs30 nominal 600 m/s (suelo rígido,
sin amplificación de sitio real) y la brecha de peligro de asperity vs OQ
(documentada allá) empujan hacia abajo. La comparación relativa entre
tipologías/zonas es la parte robusta hoy; el nivel absoluto mejora con Vs30
real por activo (pendiente) y los refinamientos de peligro de asperity.

### D. Curvas EP event-based (2026-07-20)

`openquake_event_based_parity.py` valida la maquinaria de curvas EP — la
Event Loss Table con correlación espacial por desagregación de Gauss-Hermite
del término inter-evento + promediado por ley de grandes números (LLN) del
intra-evento (`ep.rs`, `EventLossMode::InterEvent`) — que A/B/C no tocan.

**Diseño controlado**: una FUENTE PUNTUAL + BSSA14 strike-slip
(= `BooreEtAl2014` rake=0, validada a 1e-8). Con un punto, el peligro es
idéntico en ambos lados por construcción; la única diferencia es la
aproximación de la ELT. El Monte Carlo de referencia (`YEARS=400 000`) ES el
algoritmo de `event_based_risk` — muestreo Poisson de rupturas + campo de
movimiento con split inter/intra + pérdida — sobre la GMPE de hazardlib, con
el modelo alineado EXACTO a fragility (misma curva de pérdida media, intra
independiente por activo, sin incertidumbre secundaria). fragility dumpea su
ELT; Python la invierte con el mismo código que su MC, aislando la
construcción de la ELT de la inversión EP.

No se usa el motor `event_based_risk` completo a propósito: su vulnerabilidad
lleva CoV de pérdida (que fragility no modela) y acoplarlo a un modelo de
fuentes real reintroduciría la brecha de peligro — ambos confundirían lo que
se aísla. Queda como extensión (motor + CoV=0).

**Resultado — la aproximación LLN CONVERGE al event-based al crecer la
cartera**, justo como predice la teoría y como dice la limitación documentada
en `ep.rs`. Ratio fragility-inter / MC de la pérdida OEP a T=1000 años:

| Cartera | AAL (inter/MC) | OEP T=1000 (inter/MC) |
|---|---|---|
| N=1   | 0.97 | **0.62** (un solo activo: subestima fuerte la cola) |
| N=10  | 1.02 | 0.96 |
| N=50  | 1.00 | 1.00 |
| N=200 | 0.99 | 0.97 (dentro del ruido de MC) |

- **AAL exacto en todo N** (0.97–1.02): la esperanza no depende de la
  aproximación, solo la forma de la cola.
- **N=1 es el peor caso y es COHERENTE**: el ratio inter/MC cruza de 1.77 a
  T=50 a 0.62 a T=1000. Con un activo, fragility reemplaza su pérdida
  intra-evento aleatoria por la esperanza → distribución más angosta con la
  misma media → hombro más alto, cola más delgada. A partir de N≈50 el
  promediado LLN es válido y las curvas coinciden dentro de ~5%.
- **El modo `Mean` (sin desagregación inter-evento) subestima la cola** en
  todo N: a N=200, T=1000, OEP 584 588 (mean) vs 764 045 (inter) vs 785 527
  (MC) — se pierde ~26% de la cola. Confirma que la correlación espacial del
  término inter-evento es necesaria y que `InterEvent` la captura bien.

Salida completa en `openquake_event_based_result.txt`; el caso Rust está en
`crates/fragility-core/examples/eb_dump.rs`.

### E. Correlación espacial intra-evento — `EventLossMode::Correlated` (2026-07-21)

La sección D valida el modelo con el intra-evento INDEPENDIENTE por activo
(promediado LLN). El modo `Correlated` (`corr.rs`) levanta esa suposición:
correlaciona espacialmente el término intra-evento con Jayaram & Baker (2009),
ρ(h)=exp(−3h/b), b=8.5 km para PGA (de `tremor::jayaram_baker_range_km`) —
activos cercanos se sacuden juntos dentro de un evento, lo que engorda la cola
de carteras compactas. No tiene forma cerrada: Monte Carlo por evento
(ubicación de ruptura compartida + η inter-evento compartido + ε=L·z con
L=Cholesky de la matriz JB) → Year Loss Table.

`openquake_spatial_correlation_parity.py` valida el modo nativo contra un Monte
Carlo de referencia en Python/scipy (Cholesky JB de `scipy.linalg`) sobre LOS
MISMOS sitios (fuente puntual + BSSA14 SS, como A/D). La métrica es la razón
**cola corr/indep** de cada lado — comparar el modo correlacionado contra el
control independiente (identidad) en la misma maquinaria cancela toda
diferencia de modelo/discretización y aísla el efecto de correlación, lo único
que `corr.rs` implementa. (No hay paridad bit a bit: dos RNG distintos.)

**Resultado — el efecto de correlación coincide dentro del ruido de MC** (razón
corr/indep de la pérdida OEP, Rust nativo vs Python/scipy; `YEARS=400 000`):

| T (años) | COMPACTA ~6 km |  | DISPERSA ~80 km |  |
|---|---|---|---|---|
|  | Rust | Python | Rust | Python |
| 50   | 0.80 | 0.81 | 1.00 | 1.00 |
| 100  | 0.96 | 0.94 | 1.00 | 1.00 |
| 200  | 1.08 | 1.07 | 1.01 | 1.01 |
| 500  | 1.21 | 1.18 | 1.01 | 1.00 |
| 1000 | 1.29 | 1.30 | 1.00 | 1.00 |

Máx `|Rust/Python − 1|` = 0.022 (compacta), 0.014 (dispersa).

- **Compacta**: la correlación engorda la cola profunda ~30 % a T=1000 y la
  adelgaza a T bajo (< 1): promediar el intra correlacionado da una
  distribución con la misma media pero más pesada en la cola y más liviana en
  el hombro — física correcta, reproducida por ambos lados. El cruce por 1 cae
  entre T=100 y 200 en ambos.
- **Dispersa**: ρ≈0 entre activos ⇒ corr≡indep (~1.00 en todo T): el modo
  `Correlated` recupera exactamente la independencia cuando los sitios están
  lejos, confirmando que `InterEvent` (secciones A–D) es EXACTO para carteras
  dispersas y que la corrección aplica solo donde debe.
- **AAL invariante**: 2 991 (corr) vs el cerrado — la correlación no cambia la
  esperanza, solo la cola.

Salida completa en `spatial_correlation_parity_result.txt`; el dump Rust está
en `crates/fragility-core/examples/corr_dump.rs`. La medición previa (que
motivó construir el modo, mismo diseño) sigue en `measure_spatial_correlation.py`
/ `spatial_correlation_result.txt`.

### F. Benchmark GEM de riesgo — classical_risk por tipología (2026-07-29)

Cierra el objetivo declarado ("paridad OpenQuake risk / benchmarks GEM"),
desbloqueado por las fragilidades GEM calibradas (sección C). Mientras B validó
`aal_from_curve` vs `classical_damage` con la fragilidad demo, F lo hace contra
el kernel `classical_risk` (`scientific.classical` → `average_loss`) usando la
**vulnerabilidad GEM PUBLICADA** de cada clase chilena
(`data/gem_fragility/vuln_*.csv`, Martins & Silva 2021, CC BY-SA 4.0), sobre
una curva de peligro PGA fija de la zonación real de Chile (aísla de la brecha
de peligro). Como ambos lados usan la misma clase sobre el mismo eje numérico,
la etiqueta de IMT se cancela y se valida la reparametrización (θ,β,dr) + la
integral de AAL contra OpenQuake.

**F1 — paridad esencialmente exacta** (AAL por unidad de valor; ratio
fragility/OQ):

| tipología | clase GEM | ratio |
|---|---|---|
| rc | CR_LWAL-DUM_H2 | 1.0040 |
| masonry | MCF_LWAL-DUL_H1 | 1.0009 |
| timber | W_LFM-DUL_H1 | 1.0017 |
| light | W-WWD_LWAL-DNO_H1 | 1.0043 |
| adobe | MUR-ADO_LWAL-DNO_H1 | 1.0063 |

Máx `|ratio − 1|` = 0.0063, con la grilla de peligro del reporte
(`report::default_levels()`, log 0.01–10 g). (Sutileza de método detectada al construirlo: la
grilla de razones de pérdida de `scientific.classical` DEBE ser log-concentrada
cerca de 0; una grilla lineal 0..1 sub-resuelve las clases resistentes —rc,
timber acumulan casi todo su AAL en LR<0.02 sobre el eje PGA— y `average_loss`
sobreestima por trapecio convexo, dando un 0.80 espurio. Con la grilla correcta,
la paridad es ~1.00.) Números horneados en
`crates/fragility-core/tests/openquake_reference.rs::gem_risk_matches_openquake_classical`
(corre sin Python); dump Rust en `examples/gem_risk_side.rs`.

**F2 — sesgo de IMT (hallazgo → RESUELTO)**: al construir F se descubrió que
**5 de las 6 clases GEM están calibradas en SA(0.3s), no PGA** (solo MCF es
PGA); el fit (`reference/fit_gem_fragility.py`) leyó la columna 0 como PGA sin
mirar el header. El motor era todo-PGA, así que para esas clases alimentaba PGA
a umbrales θ en SA(0.3s) → **subestimaba la demanda**. Midiendo el AAL con el
peligro SA(0.3s) correcto (asperity lo produce) vs PGA:

| tipología | IMT nativo | aal_sa03/aal_pga |
|---|---|---|
| rc | SA(0.3s) | 3.08 |
| masonry | PGA | 3.33 *(PGA correcto — no es sesgo)* |
| timber | SA(0.3s) | 3.46 |
| light | SA(0.3s) | 2.59 |
| adobe | SA(0.3s) | 2.48 |

Es decir, el motor subestimaba el AAL de las clases SA(0.3s) por **2.5–3.5×**
(con la grilla vieja truncada en 2.0 g la tabla daba 2.33–2.95, y el texto
decía "~2.3–2.5×", que dejaba fuera a madera, 2.95) —
una causa concreta (y no reconocida en la sesión 6) del caveat "el nivel
absoluto probablemente subestima".

**Fix aplicado (2026-07-29)**: `FragilityModel` lleva ahora su IM de demanda
(`im`, `gem_chile()` lo asigna por clase); `loss`/`ep`/`corr` evalúan el peligro
de cada activo en el IM de su tipología (agrupando por IM — a lo más 2 curvas de
peligro), y el escenario usa `shakemap::im_median_field` por grupo. Para PGA el
resultado es idéntico a antes (mismo `predict_geo`); las 5 clases SA(0.3s) ahora
usan su curva correcta (AAL 2.5–3.5× mayor). `FragilityModel::demo()` sigue en
PGA → las secciones A/B/D/E (todas sobre `demo()`) quedan bit-idénticas. El
dumper `gem_risk_side.rs` emite ambas columnas (aal_pga y aal_sa03) para dejar
el sesgo medido en el registro; el motor usa la que corresponde. Resultado
completo en `openquake_gem_risk_parity_result.txt` / `.json`.

**F3 — bug de cola de `aal_from_curve` (hallazgo 2026-11-20 → RESUELTO)**.
Un review simulado de la charla del XVII Congreso Geológico Chileno detectó que
la integral del AAL descartaba la tasa sobre el último nivel de la grilla:
sumaba `ELR(im_mid)·(λ_i − λ_{i+1})` entre niveles y `λ(último)` nunca recibía
pérdida. Con la grilla del reporte (lineal 0.05–1.5 g) la cola pesa en
SA(0.3s): en Valparaíso λ(1.5 g) ≈ 1.2e-3/año (T ≈ 830 años).

**Por qué F1 no lo atrapó**: `scientific.classical` de OQ interpola las PoE
sobre las IML de la vulnerabilidad con `numpy.interp`, que deja la PoE
constante sobre el último nivel de peligro, así que OQ también trunca. Ambos
lados truncaban igual en 2.0 g y la paridad era real pero ciega a la cola.

**Fix**: (1) `aal_from_curve` suma el término de cola `λ(último)·ELR(último)`
(cota inferior); (2) la grilla por defecto pasa a log 0.01–10 g, 61 niveles,
donde la cola es despreciable; (3) F1 se regeneró con esa grilla en ambos lados
(tabla de arriba). Tests nuevos: `loss::tests::tail_above_last_level_is_counted`
y `truncated_grid_with_tail_is_bounded_and_default_converges` (ambos fallan con
el kernel viejo; verificado).

**Convergencia** (piloto Valparaíso por zona, 932 activos;
`examples/aal_convergence.rs`, grilla maestra log 0.005–20 g, 241 niveles):

| integral | AAL (UF) | AAL/TV | adobe/rc por valor |
|---|---|---|---|
| kernel viejo, 0.05–1.5 g sin cola | 134 730 | 0.0782% | 9.62 |
| 0.05–1.5 g + término de cola | 179 515 | 0.1042% | 8.73 |
| log hasta 3 g + cola | 202 539 | 0.1176% | 7.33 |
| log hasta 5 g + cola | 205 411 | 0.1193% | 7.04 |
| log hasta 10 g + cola | 205 899 | 0.1195% | 6.99 |
| log hasta 20 g + cola | 205 911 | 0.1195% | 6.99 |
| **ELT (sin grilla de IM)** | **205 823** | **0.1195%** | — |

El AAL converge desde ~8 g (cambio <0.01% de 8 a 20 g), el piso es irrelevante
(0.005 vs 0.05 g: <0.02%) y la integral convergida coincide con el AAL de la
ELT, que se calcula por otro camino sin grilla de IM (diferencia 0.04%). El
kernel viejo subestimaba el AAL total en 35% (el convergido es +53% sobre él).

### H. Peligro SA(0.3s) de asperity vs OpenQuake hazardlib (2026-11-26)

**Por qué**: tras F3 el AAL de las 5 clases GEM en SA(0.3s) depende de la cola
alta de la curva SA(0.3s) de asperity, que nunca se había comparado contra
OpenQuake (asperity validó solo PGA, en Santiago). El review de la charla del
congreso lo marcó como hueco.

**Diseño** (el de `asperity/validation/openquake_parity.py`, ampliado): mismas
fuentes (`asperity/validation/data/ssm_chile.xml`), mismas GMPEs (BSSA14 /
Montalva17 SInter / SSlab), `truncation_level=99` (asperity no trunca), por
componente, en PGA y SA(0.3s), grilla log 0.01–10 g de 31 niveles, en dos
sitios: Santiago (vs30 500, chequeo del harness) y Valparaíso (vs30 600, sitio
de F y del piloto). Las GMPEs ya estaban validadas punto a punto en tremor
(1e-8, SA(0.3s) incluido): lo que se mide acá es el pipeline de fuentes. La
brecha se traduce a AAL integrando la fragilidad GEM de cada clase, en su IM
nativo, con el mismo kernel que `aal_from_curve`. Lado Rust:
`examples/hazard_sa_dump.rs` (verifica que la suma por componentes sea
`chile_hazard_curve_batch`); salida en `hazard_sa_dump_rust.json`. Script:
`openquake_sa03_hazard_parity.py` (~2.5 min, el intraslab domina).

**Chequeo del harness**: Santiago PGA reproduce la paridad publicada de
asperity (OQ/asperity total 1.03–1.20 entre 0.05 y 1 g; 475 años: 0.439 vs
0.458 g, −4.3%; antes −4.5%).

**Curva total, OQ/asperity**:

| g | Valparaíso SA(0.3) | Valparaíso PGA | Santiago SA(0.3) | Santiago PGA |
|---|---|---|---|---|
| 0.05 | 0.97 | 0.96 | 1.12 | 1.17 |
| 0.20 | 1.04 | 1.01 | 1.16 | 1.18 |
| 0.50 | 1.07 | 0.99 | 1.07 | 1.10 |
| 1.00 | 1.06 | 0.94 | 0.96 | 1.03 |
| 1.58 | 1.04 | 0.89 | 0.90 | 0.94 |
| 2.51 | 1.01 | 0.83 | 0.83 | 0.80 |
| 3.98 | 0.97 | 0.76 | 0.72 | 0.54 |

Nivel a 475 / 2475 años en SA(0.3s): Valparaíso 1.157 / 2.379 g (asperity) vs
1.189 / 2.394 g (OQ), −2.7% / −0.6%; Santiago 0.831 / 1.609 vs 0.827 / 1.550 g,
+0.4% / +3.8%.

**AAL por unidad de valor, asperity/OQ** (lo que importa para fragility):

| tipología | IM | Valparaíso | Santiago |
|---|---|---|---|
| rc | SA(0.3) | 0.953 | 0.956 |
| masonry | PGA | 1.044 | 0.933 |
| timber | SA(0.3) | 0.946 | 0.998 |
| light | SA(0.3) | 0.946 | 0.921 |
| adobe | SA(0.3) | 0.948 | 0.913 |

**Lectura**:
- En SA(0.3s) la brecha es del mismo tamaño que en PGA, o menor. En
  Valparaíso la curva total queda en 0.92–1.07 hasta 6 g. Con peligro de OQ,
  el AAL de las clases SA(0.3s) sería ~5% mayor en Valparaíso y 0–9% mayor en
  Santiago. La cola alta de SA(0.3s) no es una fuente grande de error en las
  cifras del piloto.
- **El acuerdo del total esconde compensaciones entre componentes**. En
  Valparaíso asperity sobreestima el intraslab (OQ/asperity 0.77–0.89) y la
  corteza; domina la interfase (1.0–1.1). En Santiago el intraslab va al revés
  (1.14–1.88). La paridad del total depende de la mezcla de fuentes del sitio:
  no se puede extrapolar a otros sitios sin medir.
- Corteza: OQ da 0 en Valparaíso sobre ~0.5 g, donde asperity aún da tasa
  (geometría fija/distancia de asperity). Pesa poco en el total.
- **OQ guarda las PoE en float32**: bajo ~1e-6/año sus tasas son múltiplos de
  2⁻²⁴ (PGA Valparaíso termina en 5.96e-8 = 2⁻²⁴), así que las razones en esa
  zona (y los ceros de OQ en 6.3 g) no son confiables. No mueve el AAL.

Test horneado sin Python:
`tests/openquake_reference.rs::sa03_hazard_and_aal_match_openquake_valparaiso`
(curva OQ de Valparaíso en PGA y SA(0.3s) vs la curva viva de asperity; banda
0.85–1.15 en la curva donde λ_OQ > 1e-5 y ±10% en el AAL de cada clase).

### G. Lo que queda fuera (pendiente)

- **AAL extremo a extremo con el engine completo** (`classical_risk` sobre
  `ssm_chile.xml`): H ya integra la fragilidad sobre curvas de hazardlib en dos
  sitios (asperity/OQ 0.91–1.04), y F valida el kernel de riesgo. Correr el
  engine completo sobre una cartera solo repetiría esas dos piezas juntas.
  Lo que sí falta es medir H en más sitios (norte, sur, cuencas), porque el
  acuerdo del total depende de la mezcla de fuentes.
- **EP/OEP/AEP** contra OQ `event_based_risk`: requiere corridas largas del
  engine completo (catálogos estocásticos sobre las 25 401 fuentes). La
  matemática de pérdida por evento de la ELT es la misma ya validada en A/B/D, y
  el AAL de la ELT cruza con el AAL por curva a ratio 1.019
  (`examples/aal_check.rs`).
- Benchmarks GEM con portafolios de referencia completos (exposición + AAL país
  publicado por GEM): F valida la capa de riesgo por clase; el AAL país
  agregado espera el arreglo del sesgo de IMT (F2) para el nivel absoluto.
