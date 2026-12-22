# fragility

Riesgo y pérdidas sísmicas en Rust. Prioridad #4 (último) de la sub-familia
sísmica — el capstone que **reusa toda la cadena**:

- `asperity-core` (path-dep) → curva de peligro para la Pérdida Anual Esperada (AAL).
- `tremor-core` (path-dep) → campo de movimiento para la pérdida de escenario.
- `asperity_core::stats::normal_cdf` → curvas de fragilidad lognormales.

## Estado

Compila offline vía path-deps reales a asperity/tremor, std-only. Al día
2026-07-17: `tremor` y `asperity` avanzaron mucho desde el scaffold inicial
(GMPEs reales, zonación sísmica real de Chile) — el build de fragility se
había roto por deriva de API de `asperity::hazard::hazard_curve` (pasó de
recibir una única fuente a `&[&dyn Source]` + un parámetro `Im`); corregido,
y de paso modernizado para dejar de usar placeholders donde ya no hace falta.

Implementado y testeado:
- Curvas de fragilidad lognormales por estado de daño (`FragilityModel`).
- Razón de pérdida esperada E[LR | IM] ∈ [0,1].
- Pérdida de escenario: evento → `tremor::shakemap::median_field` con
  **BSSA14 real** (ya no `GenericAttenuation` placeholder) → fragilidad →
  pérdida por activo.
- Pérdida Anual Esperada (AAL): integra la pérdida sobre la curva de peligro
  **real de Chile** (`asperity_core::chile::chile_hazard_curve_batch` — 113
  fallas corticales + 4 zonas interfase + 20 sub-zonas intraslab, no una
  fuente puntual genérica de juguete).
- **Curvas de excedencia de pérdida** (`ep`): Event Loss Table (fuente × bin
  de magnitud G-R de la zonación real de Chile, con la incertidumbre de la
  GMPE convuelta en forma cerrada con la fragilidad) → **OEP** analítica
  (Poisson) y **AEP** por Monte Carlo determinista (seed fija, RNG propio sin
  dependencias). Chequeo cruzado: AAL por ELT vs AAL por curva de peligro
  coinciden dentro de ~2% (`examples/aal_check.rs`).
- **Reporte de cartera** (`report`, integración RiesgoView): AAL por activo +
  tabla EP (pérdida OEP/AEP a períodos de retorno estándar 25–1000 años) +
  escenario opcional, en un solo objeto (`PortfolioReport`). El CLI lo emite
  como JSON versionado (`"schema": "fragility-report/1"`) para consumo
  programático; un backend Rust (RiesgoView/Axum) puede saltarse el CLI y usar
  `report::portfolio_report` por path-dep.
- **Validación contra OpenQuake risklib** (`validation/`): la capa de riesgo
  (fragilidad → daño → pérdida) validada contra
  `openquake.risklib.scientific` + hazardlib — escenario con paridad
  esencialmente exacta (ratio 1.00000–1.00001 por activo) y AAL desde curva
  fija a ratio 0.963 (diferencia de discretización, no de modelo). Números
  horneados en `tests/openquake_reference.rs` (corre sin Python); ver
  `validation/README.md`.

Stub / v1:
- ~~Dataset de exposición real~~ **RESUELTO** (2026-07-17): existe
  `~/proyectos/exposure-chile/` — exposición residencial por manzana censal
  del Censo 2024 INE (materialidad de paredes → 6 tipologías, valor de
  reposición UF), CSV directamente consumible por este CLI. Compartido con
  `firespread`/RiesgoView.
- ~~Tipología por activo~~ **RESUELTO** (2026-07-18): `Typology` (6 clases del
  dataset + `Generic`) por `Asset`, `FragilitySet` con curva por tipología;
  el CLI lee la 4ª columna del CSV y el JSON del reporte la incluye por activo.
- ~~Curvas de fragilidad calibradas~~ **RESUELTO** (2026-07-18):
  `FragilitySet::gem_chile()` — modelo global de GEM (Martins & Silva 2021,
  CC BY-SA 4.0, sucesor del SARA de Villar-Vega 2017), reparametrización
  EXACTA de las curvas oficiales (probit fit error 0.0000, razones de daño
  [0.05, 0.20, 0.60, 1.00] despejadas de la vulnerabilidad oficial). Mapeo
  censal→GEM documentado en `fragility.rs`; harness en
  `validation/reference/fit_gem_fragility.py`. ⚠ El nivel ABSOLUTO de pérdida
  probablemente subestima (Vs30 nominal sin amplificación de sitio + brecha
  de peligro documentada en asperity) — lo relativo entre tipologías/zonas es
  lo robusto.
- ~~Vs30 por activo~~ **RESUELTO** (2026-07-18): `Asset.vs30` (5ª columna del
  CSV de exposure-chile, muestreada del mosaico global Vs30 del USGS —
  Wald & Allen 2007 + insets) usado en escenario/AAL/ELT/reporte; nominal
  600 m/s como fallback. Efecto medido: Santiago centro (cuenca, Vs30~309)
  AAL +40% vs nominal; Valparaíso (cerros, ~589) casi sin cambio.
- ~~Correlación espacial del movimiento~~ **RESUELTO** (2026-07-18):
  `EventLossMode::InterEvent` (default) desagrega el término inter-evento
  (η·τ, común a toda la cartera — la fuente dominante de correlación espacial)
  en 13 nodos de Gauss-Hermite: 13 sub-eventos por evento, AAL invariante,
  cola de EP realista (medido: pérdidas de cola 1.1–2x a T=25–500 años).
- ~~Correlación intra-evento por distancia (Jayaram-Baker)~~ **RESUELTO**
  (2026-07-21): `EventLossMode::Correlated` (`corr.rs`, `report --correlated`)
  correlaciona espacialmente el término intra-evento (ρ(h)=exp(−3h/b), b=8.5 km
  para PGA) vía Monte Carlo por evento (ubicación de ruptura + η inter-evento
  compartidos, ε=L·z con L=Cholesky de la matriz JB) → Year Loss Table. Engorda
  la cola de carteras COMPACTAS (~30% a T=1000 en ~6 km) y es exacto ≡ `InterEvent`
  en dispersas (recupera la independencia cuando ρ≈0). AAL invariante. Validado
  contra un MC scipy en `validation/openquake_spatial_correlation_parity.py`
  (razón corr/indep dentro de ~2% del oráculo). Single-thread, para carteras
  compactas de N modesto (municipio/aseguradora).
- ~~Validación de EP contra event_based~~ **RESUELTO** (2026-07-20):
  `validation/openquake_event_based_parity.py` — la ELT con correlación
  espacial converge al Monte Carlo event-based (hazardlib) al crecer la
  cartera: AAL exacto en todo N, y la cola OEP/AEP coincide dentro de ~5% para
  N≥50 (para N=1 subestima, límite LLN documentado y cuantificado). Extensión
  pendiente: el motor `event_based_risk` completo con CoV=0.
- ~~Benchmark GEM de riesgo~~ **RESUELTO** (2026-07-29): la vulnerabilidad GEM
  publicada de cada clase → `scientific.classical` de OpenQuake vs
  `aal_from_curve` sobre `gem_chile()`, **paridad 1.0009–1.0063** por tipología
  (sección F de `validation/README.md`). El 2026-11-20 se corrigió un bug de
  cola en `aal_from_curve` (descartaba la tasa sobre el último nivel de la
  grilla; AAL ~35% bajo en el piloto Valparaíso) y la grilla por defecto pasó
  a log 0.01–10 g (sección F3). Al construirlo se detectó y **corrigió**
  un sesgo de IMT: 5 de 6 clases GEM están calibradas en SA(0.3s), no PGA — el
  motor era todo-PGA y subestimaba su AAL 2.5–3.5×. Ahora `FragilityModel`
  lleva su IM de demanda y `loss`/`ep`/`corr` evalúan el peligro de cada activo
  en el IM de su clase.

## ⚠ Valores ilustrativos

El peligro/movimiento vienen de GMPEs y zonación REALES (BSSA14 vía `tremor`,
zonación real de Chile vía `asperity`); la fragilidad es el modelo global GEM
por tipología (`gem_chile()`, Martins & Silva 2021) y la exposición el Censo
2024 (`exposure-chile`). Lo que queda nominal: los valores de reposición UF por
tipología (el Vs30 ya es real por activo — proxy topográfico USGS a 30 arcsec,
sin microzonificación local; el IM de demanda ya es el correcto por clase —
SA(0.3s) o PGA según GEM, desde 2026-07-29). El ranking relativo (tipologías,
zonas, carteras) es lo robusto; el nivel absoluto de pérdida hereda el valor de
reposición nominal más la brecha de peligro documentada en `asperity/validation`.

## Uso

```sh
# Escenario: pérdida por activo para un evento
cargo run -p fragility-cli -- <ev_lon> <ev_lat> <depth> <mag> exposure.csv
# Probabilístico: AAL + tabla OEP/AEP sobre la zonación real de Chile
cargo run --release -p fragility-cli -- ep exposure.csv
# Reporte de cartera (JSON estable, integración RiesgoView; evento opcional)
cargo run --release -p fragility-cli -- report exposure.csv [<ev_lon> <ev_lat> <depth> <mag>]
# ...con correlación espacial intra-evento (cola realista en carteras compactas)
cargo run --release -p fragility-cli -- report exposure.csv --correlated
cargo test
```

## Licencia

El código se distribuye bajo MIT o Apache-2.0, a elección de quien lo use (`LICENSE-MIT`, `LICENSE-APACHE`).

### Datos de terceros

- `validation/data/gem_fragility/`: curvas de fragilidad y vulnerabilidad de GEM (Martins y Silva 2021), CC BY-SA 4.0 (ver `LICENSE-GEM.md` en esa carpeta).

## Citación

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25545546.svg)](https://doi.org/10.5281/zenodo.25545546)

Parra, F. (2026). fragility: seismic damage and loss estimation (scenario, AAL, loss exceedance) in Rust (v0.1.0). Zenodo. https://doi.org/10.5281/zenodo.25545546

GitHub muestra la cita en formato APA y BibTeX desde `CITATION.cff` («Cite this repository»).
