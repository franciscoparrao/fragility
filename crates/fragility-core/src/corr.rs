//! Correlación espacial intra-evento (Jayaram & Baker 2009) — el tercer
//! [`EventLossMode`](crate::ep::EventLossMode), `Correlated`.
//!
//! Los modos `Mean`/`InterEvent` de [`crate::ep`] tratan el término
//! INTRA-evento de la GMPE (φ) como INDEPENDIENTE entre activos y lo promedian
//! (ley de grandes números): exacto para el AAL y para carteras dispersas,
//! pero SUBESTIMA la cola de EP de carteras COMPACTAS, donde activos cercanos
//! se sacuden juntos dentro de un mismo evento (la diversificación intra que
//! el promediado supone no existe). Medido en
//! `validation/measure_spatial_correlation.py`: la cola a T=1000 años engorda
//! ~30 % en una cartera de ~6 km (dentro del rango de correlación JB de 8.5 km
//! para PGA) y es negligible (~1.00) en una de ~80 km.
//!
//! Este modo NO tiene forma cerrada: la pérdida por evento es una variable
//! aleatoria cuya correlación espacial entre sitios importa, así que no se
//! puede colapsar a una Event Loss Table de pares `(tasa, pérdida media)`.
//! Se simula por Monte Carlo por evento y se produce directamente una **Year
//! Loss Table** — `(pérdida agregada, pérdida máxima de un evento)` por año —
//! la misma forma que [`crate::ep::EventLossTable::simulate_annual`], para que
//! la capa de EP/reporte la consuma igual sin importar el modo.
//!
//! Por ocurrencia de un evento (fuente × bin de magnitud, tasa ν·años):
//! - **ubicación de ruptura** muestreada de la distribución de distancia de la
//!   fuente y **compartida** entre todos los sitios (un solo terremoto, una
//!   sola ubicación — el índice de celda/nodo de
//!   [`Source::for_each_distance`] es el mismo lugar físico para todos los
//!   sitios; para una fuente puntual es un no-op),
//! - término **inter-evento** η ~ N(0,1) **compartido** (η·τ, correlación
//!   espacial perfecta — igual que `InterEvent`),
//! - término **intra-evento** ε = L·z con z ~ N(0,I) y L = Cholesky inferior
//!   de la matriz de correlación JB (ρ(h) = exp(−3h/b)); ε tiene varianza
//!   unitaria por sitio y covarianza JB entre sitios.
//!
//! La pérdida del sitio i es `value_i · LR(exp(ln_med_i + η·τ_i + ε_i·φ_i))`
//! con la curva de fragilidad DETERMINISTA aplicada al IM realizado (la β de
//! la fragilidad queda como su propia dispersión; no se convoluciona con σ
//! porque σ ya está muestreado). Reduce exactamente al caso de fuente puntual
//! de la referencia (una ubicación) y recupera la independencia cuando los
//! sitios están lejos (L → I ⇒ ε → z).
//!
//! Determinista (RNG propio con seed fija, sin dependencias) y **single-thread**:
//! el campo correlacionado acopla a todos los activos, así que no se puede
//! particionar por activo como el resto de `fragility` (ver [`crate::parallel`]).
//! Alcance V1: carteras compactas de N modesto (municipio/aseguradora) — el
//! Cholesky es O(N²) memoria / O(N³) una vez; NO usar sobre la cartera
//! nacional (cientos de miles de activos).

use crate::exposure::Asset;
use crate::fragility::FragilitySet;
use asperity_core::chile;
use asperity_core::source::Source;
use tremor_core::gmpe::bssa14::Bssa14;
use tremor_core::gmpe::montalva17::Montalva17;
use tremor_core::gmpe::{FaultMechanism, Gmpe};
use tremor_core::shakemap::jayaram_baker_range_km;

/// Matriz de correlación espacial de la cartera factorizada (Cholesky inferior).
/// Construir una vez por cartera con [`SpatialCorrelation::jayaram_baker`].
#[derive(Debug, Clone)]
pub struct SpatialCorrelation {
    /// Factor de Cholesky inferior L (L·Lᵀ = R), fila por fila (l[i] tiene i+1
    /// entradas). Muestrear el campo correlacionado con [`apply`](Self::apply).
    l: Vec<Vec<f64>>,
}

impl SpatialCorrelation {
    /// Cholesky de la matriz de correlación de Jayaram & Baker (2009) para PGA
    /// no clusterizado: ρ(h) = exp(−3·h/b) con b = rango de correlación de
    /// tremor ([`jayaram_baker_range_km`]`(0.0, false)` = 8.5 km). `h` es la
    /// distancia horizontal entre sitios (aproximación plana local, misma que
    /// usa la referencia de validación).
    pub fn jayaram_baker(assets: &[Asset]) -> Self {
        let n = assets.len();
        let b = jayaram_baker_range_km(0.0, false);
        // R (simétrica, diagonal 1) con un jitter chico para PD numérica.
        let mut r = vec![vec![0.0f64; n]; n];
        for i in 0..n {
            r[i][i] = 1.0 + 1e-10;
            for j in 0..i {
                let h = inter_site_km(&assets[i], &assets[j]);
                let rho = (-3.0 * h / b).exp();
                r[i][j] = rho;
                r[j][i] = rho;
            }
        }
        Self { l: cholesky_lower(&r) }
    }

    /// Correlación IDENTIDAD (L = I): intra-evento independiente por activo —
    /// el control exacto de la correlación JB (equivale al `chol = None` de la
    /// referencia). Con la MISMA cartera y seed que `jayaram_baker`, aísla el
    /// efecto de la correlación de todo lo demás.
    pub fn independent(n: usize) -> Self {
        let mut l: Vec<Vec<f64>> = (0..n).map(|i| vec![0.0f64; i + 1]).collect();
        for (i, row) in l.iter_mut().enumerate() {
            row[i] = 1.0;
        }
        Self { l }
    }

    /// Campo correlacionado ε = L·z (z ~ N(0,I)) en `out`. `z` y `out` tienen
    /// largo N; ε[i] = Σ_{j≤i} L[i][j]·z[j].
    fn apply(&self, z: &[f64], out: &mut [f64]) {
        for (i, row) in self.l.iter().enumerate() {
            let mut acc = 0.0;
            for (j, &lij) in row.iter().enumerate() {
                acc += lij * z[j];
            }
            out[i] = acc;
        }
    }

    /// N (número de activos).
    pub fn len(&self) -> usize {
        self.l.len()
    }

    pub fn is_empty(&self) -> bool {
        self.l.is_empty()
    }
}

/// Distancia horizontal (km) entre dos activos, aproximación plana local
/// (111.32 km/grado, corrección del meridiano por cos de la latitud media) —
/// idéntica a `dist_km` de `validation/measure_spatial_correlation.py`. Es la
/// distancia de superficie sitio-sitio del modelo de correlación JB, NO la
/// hipocentral.
fn inter_site_km(a: &Asset, b: &Asset) -> f64 {
    const KM_PER_DEG: f64 = 111.32;
    let lat_m = 0.5 * (a.lat + b.lat).to_radians();
    let dx = (b.lon - a.lon) * lat_m.cos() * KM_PER_DEG;
    let dy = (b.lat - a.lat) * KM_PER_DEG;
    (dx * dx + dy * dy).sqrt()
}

/// Cholesky inferior de una matriz simétrica definida positiva (algoritmo de
/// Cholesky–Banachiewicz). Devuelve L (fila i con i+1 entradas) tal que
/// L·Lᵀ = A. Sin dependencias (el resto de la cadena es std-only).
fn cholesky_lower(a: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = a.len();
    let mut l: Vec<Vec<f64>> = (0..n).map(|i| vec![0.0f64; i + 1]).collect();
    for i in 0..n {
        for j in 0..=i {
            let mut s = a[i][j];
            // k indexa L[i] y L[j] a la vez (producto punto de dos filas) — no
            // es un range-loop de índice único.
            #[allow(clippy::needless_range_loop)]
            for k in 0..j {
                s -= l[i][k] * l[j][k];
            }
            if i == j {
                // A es correlación + jitter ⇒ PD; si s cae a ~0 por redondeo,
                // se satura a un piso chico en vez de producir NaN.
                l[i][j] = s.max(1e-12).sqrt();
            } else {
                l[i][j] = s / l[j][j];
            }
        }
    }
    l
}

/// RNG determinista sin dependencias (SplitMix64, Steele et al. 2014) con
/// muestreo gaussiano por Box-Muller — independiente del RNG de `ep.rs` para
/// no alterar los números horneados de aquel Monte Carlo. NO criptográfico.
struct Rng {
    state: u64,
    spare: Option<f64>,
}

impl Rng {
    fn new(seed: u64) -> Self {
        Self { state: seed, spare: None }
    }

    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Uniforme en [0, 1) con 53 bits de mantisa.
    fn next_f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }

    /// N(0,1) por Box-Muller (guarda el segundo del par). Todos los gaussianos
    /// producidos son iid, sin importar cómo se enruten (η, z_i).
    fn next_gaussian(&mut self) -> f64 {
        if let Some(g) = self.spare.take() {
            return g;
        }
        let u1 = self.next_f64().max(f64::MIN_POSITIVE);
        let u2 = self.next_f64();
        let r = (-2.0 * u1.ln()).sqrt();
        let (s, c) = (2.0 * std::f64::consts::PI * u2).sin_cos();
        self.spare = Some(r * s);
        r * c
    }

    /// Muestra Poisson(λ): Knuth (exacto) para λ chico, aproximación normal
    /// redondeada para λ grande (mismo criterio que `ep::poisson`).
    fn poisson(&mut self, lambda: f64) -> usize {
        if lambda <= 0.0 {
            return 0;
        }
        if lambda < 30.0 {
            let l = (-lambda).exp();
            let mut k = 0usize;
            let mut p = 1.0;
            loop {
                p *= self.next_f64();
                if p < l {
                    return k;
                }
                k += 1;
            }
        } else {
            let z = self.next_gaussian();
            (lambda + lambda.sqrt() * z).round().max(0.0) as usize
        }
    }
}

/// Acumula en `agg`/`max` (arrays de `years`) las ocurrencias Monte Carlo de
/// un grupo fuente-GMPE homogéneo (una GMPE, fuentes que la comparten). El
/// llamador pasa UN mismo RNG a todos los grupos, en un orden fijo, para que
/// la Year Loss Table sea determinista bit a bit.
#[allow(clippy::too_many_arguments)]
fn simulate_group<G: Gmpe>(
    gmpe: &G,
    sources: &[&dyn Source],
    frags: &FragilitySet,
    assets: &[Asset],
    dm: f64,
    corr: &SpatialCorrelation,
    years: usize,
    agg: &mut [f64],
    max: &mut [f64],
    rng: &mut Rng,
) {
    let n = assets.len();
    let mut z = vec![0.0f64; n];
    let mut eps = vec![0.0f64; n];
    // Reutilizados por (fuente × bin): pesos de ubicación (comunes a todos los
    // sitios) y predicciones GMPE por [sitio][ubicación].
    let mut cum_w: Vec<f64> = Vec::new();
    let mut preds: Vec<Vec<(f64, f64, f64)>> = Vec::with_capacity(n);

    for s in sources {
        for (m, nu) in s.gr().bin_rates(dm) {
            // Predicciones por sitio y ubicación de ruptura. El número y el
            // orden de ubicaciones es el MISMO para todos los sitios (depende
            // solo de la fuente y la magnitud), así que la ubicación k es el
            // mismo lugar físico en todos — base del muestreo compartido.
            cum_w.clear();
            preds.clear();
            for (idx, a) in assets.iter().enumerate() {
                let im = frags.model(a.typology).im;
                let mut per_loc = Vec::new();
                s.for_each_distance(a.lon, a.lat, m, &mut |w, r| {
                    let p = gmpe.predict(im, m, r, a.vs30);
                    per_loc.push((p.ln_median, p.tau, p.phi));
                    if idx == 0 {
                        let acc = cum_w.last().copied().unwrap_or(0.0) + w;
                        cum_w.push(acc);
                    }
                });
                preds.push(per_loc);
            }
            let total_w = cum_w.last().copied().unwrap_or(0.0);
            if total_w <= 0.0 {
                continue;
            }

            let occ = rng.poisson(nu * years as f64);
            for _ in 0..occ {
                // Ubicación de ruptura compartida entre sitios.
                let u = rng.next_f64() * total_w;
                let loc = cum_w.partition_point(|&c| c <= u).min(cum_w.len() - 1);
                // Inter-evento compartido + intra-evento correlacionado.
                let eta = rng.next_gaussian();
                for zi in z.iter_mut() {
                    *zi = rng.next_gaussian();
                }
                corr.apply(&z, &mut eps);

                let mut loss = 0.0;
                for (i, a) in assets.iter().enumerate() {
                    let (ln_med, tau, phi) = preds[i][loc];
                    let pga = (ln_med + eta * tau + eps[i] * phi).exp();
                    loss += a.value * frags.model(a.typology).expected_loss_ratio(pga);
                }
                // Dispersa la ocurrencia en un año uniforme del período.
                let yr = ((rng.next_f64() * years as f64) as usize).min(years - 1);
                agg[yr] += loss;
                if loss > max[yr] {
                    max[yr] = loss;
                }
            }
        }
    }
}

/// Year Loss Table para UN grupo fuente-GMPE arbitrario con una correlación
/// espacial DADA — el bloque general (una GMPE, un conjunto de fuentes
/// homogéneo en ella), análogo a [`crate::ep::event_loss_table`]. Pasar
/// [`SpatialCorrelation::jayaram_baker`] para el modelo real o
/// [`SpatialCorrelation::independent`] para el control. Expuesto para
/// validación controlada (fuente puntual + una GMPE, sin la zonación de Chile).
///
/// Devuelve `years` pares `(pérdida agregada del año, pérdida máxima de un
/// evento del año)`, listos para cuantiles de EP.
#[allow(clippy::too_many_arguments)]
pub fn year_loss_table<G: Gmpe>(
    gmpe: &G,
    sources: &[&dyn Source],
    frags: &FragilitySet,
    assets: &[Asset],
    dm: f64,
    years: usize,
    seed: u64,
    corr: &SpatialCorrelation,
) -> Vec<(f64, f64)> {
    assert!(years > 0, "years debe ser > 0");
    assert_eq!(corr.len(), assets.len(), "la correlación debe cubrir todos los activos");
    let mut agg = vec![0.0f64; years];
    let mut max = vec![0.0f64; years];
    let mut rng = Rng::new(seed);
    simulate_group(gmpe, sources, frags, assets, dm, corr, years, &mut agg, &mut max, &mut rng);
    agg.into_iter().zip(max).collect()
}

/// Conveniencia: [`year_loss_table`] con la correlación de Jayaram-Baker
/// construida sobre `assets` (el modelo real de correlación espacial).
pub fn correlated_year_loss_table<G: Gmpe>(
    gmpe: &G,
    sources: &[&dyn Source],
    frags: &FragilitySet,
    assets: &[Asset],
    dm: f64,
    years: usize,
    seed: u64,
) -> Vec<(f64, f64)> {
    let corr = SpatialCorrelation::jayaram_baker(assets);
    year_loss_table(gmpe, sources, frags, assets, dm, years, seed, &corr)
}

/// Year Loss Table correlacionada sobre la zonación sísmica REAL de Chile —
/// mismas fuentes, agrupamiento por GMPE y `dm` que
/// [`crate::ep::chile_event_loss_table`], pero con el intra-evento
/// espacialmente correlacionado (Jayaram-Baker). Devuelve `(years, n_eventos
/// base)` — el conteo de eventos base (fuente × bin M, sin expandir por η)
/// para trazabilidad del reporte.
///
/// UN solo RNG recorre todos los regímenes tectónicos en orden fijo (cortical
/// por mecanismo → interfase → intraslab por zona), así que la salida es
/// determinista bit a bit. Single-thread a propósito (ver el módulo).
pub fn chile_correlated_year_loss_table(
    frags: &FragilitySet,
    assets: &[Asset],
    dm: f64,
    years: usize,
    seed: u64,
) -> (Vec<(f64, f64)>, usize) {
    assert!(years > 0, "years debe ser > 0");
    let corr = SpatialCorrelation::jayaram_baker(assets);
    let mut agg = vec![0.0f64; years];
    let mut max = vec![0.0f64; years];
    let mut rng = Rng::new(seed);
    let mut base_events = 0usize;

    let faults = chile::crustal_faults();
    let mechanisms = chile::crustal_mechanisms();
    for mech in [FaultMechanism::StrikeSlip, FaultMechanism::Reverse, FaultMechanism::Normal] {
        let group: Vec<&dyn Source> = faults
            .iter()
            .zip(&mechanisms)
            .filter(|(_, &m)| m == mech)
            .map(|(f, _)| f as &dyn Source)
            .collect();
        if !group.is_empty() {
            base_events += count_base_events(&group, dm);
            simulate_group(&Bssa14 { mech }, &group, frags, assets, dm, &corr, years, &mut agg, &mut max, &mut rng);
        }
    }

    let interface = chile::interface_zones();
    let interface_refs: Vec<&dyn Source> = interface.iter().map(|z| z as &dyn Source).collect();
    base_events += count_base_events(&interface_refs, dm);
    simulate_group(&Montalva17::interface(), &interface_refs, frags, assets, dm, &corr, years, &mut agg, &mut max, &mut rng);

    for (zone, depth) in chile::intraslab_zones().iter().zip(chile::intraslab_depths_km()) {
        let refs: [&dyn Source; 1] = [zone as &dyn Source];
        base_events += count_base_events(&refs, dm);
        simulate_group(&Montalva17::intraslab(depth), &refs, frags, assets, dm, &corr, years, &mut agg, &mut max, &mut rng);
    }

    (agg.into_iter().zip(max).collect(), base_events)
}

/// Número de eventos base (fuente × bin de magnitud) de un grupo — barato (no
/// evalúa la GMPE), solo para el conteo de trazabilidad del reporte.
fn count_base_events(sources: &[&dyn Source], dm: f64) -> usize {
    sources.iter().map(|s| s.gr().bin_rates(dm).len()).sum()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::exposure::Exposure;
    use crate::fragility::{FragilityModel, FragilitySet};
    use asperity_core::recurrence::GutenbergRichter;
    use asperity_core::source::PointSource;

    /// Cuantil empírico superior (orden descendente) en probabilidad de
    /// excedencia p = 1 − exp(−1/T) — misma convención que `report::aep_quantile`.
    fn quantile_at_rp(mut vals: Vec<f64>, t: f64) -> f64 {
        vals.sort_by(|a, b| b.partial_cmp(a).unwrap());
        let n = vals.len();
        let p = 1.0 - (-1.0 / t).exp();
        let pos = p * n as f64 - 0.5;
        if pos <= 0.0 {
            return vals[0];
        }
        let i = pos.floor() as usize;
        if i + 1 >= n {
            return vals[n - 1];
        }
        let frac = pos - i as f64;
        vals[i] * (1.0 - frac) + vals[i + 1] * frac
    }

    /// Grilla cuadrada de N activos de lado `extent_deg`, al este de la fuente
    /// puntual de validación (réplica de `grid_portfolio` de la referencia).
    fn grid_portfolio(n: usize, extent_deg: f64) -> Vec<Asset> {
        let side = (n as f64).sqrt().ceil() as usize;
        let step = extent_deg / (side.saturating_sub(1).max(1)) as f64;
        let mut pts = Vec::new();
        'outer: for i in 0..side {
            for j in 0..side {
                if pts.len() == n {
                    break 'outer;
                }
                let lon = -70.5 + step * (i as f64 - side as f64 / 2.0);
                let lat = -33.0 + step * (j as f64 - side as f64 / 2.0);
                pts.push(Asset::with_site(lon, lat, 100_000.0, crate::exposure::Typology::Generic, 600.0));
            }
        }
        pts
    }

    fn validation_source() -> PointSource {
        PointSource {
            lon: -71.0,
            lat: -33.0,
            depth: 20.0,
            gr: GutenbergRichter { a: 4.0, b: 1.0, m_min: 5.0, m_max: 7.5 },
        }
    }

    #[test]
    fn cholesky_reconstructs_the_matrix() {
        // Matriz de correlación 3×3 conocida, PD.
        let a = vec![
            vec![1.0, 0.5, 0.3],
            vec![0.5, 1.0, 0.2],
            vec![0.3, 0.2, 1.0],
        ];
        let l = cholesky_lower(&a);
        // L·Lᵀ == A.
        #[allow(clippy::needless_range_loop)]
        for i in 0..3 {
            for j in 0..=i {
                let mut s = 0.0;
                for k in 0..=j {
                    s += l[i][k] * l[j][k];
                }
                assert!((s - a[i][j]).abs() < 1e-12, "L·Lᵀ[{i}][{j}]={s} != {}", a[i][j]);
            }
        }
    }

    #[test]
    fn correlation_matrix_limits_are_identity_and_ones() {
        // Dos activos coincidentes → ρ≈1; muy separados → ρ≈0.
        let near = [Asset::new(-70.5, -33.0, 1.0), Asset::new(-70.5, -33.0, 1.0)];
        let far = [Asset::new(-70.5, -33.0, 1.0), Asset::new(-68.0, -33.0, 1.0)];
        let cn = SpatialCorrelation::jayaram_baker(&near);
        let cf = SpatialCorrelation::jayaram_baker(&far);
        // ε del par coincidente: ambas componentes casi iguales (correlación ~1).
        let (zn, mut en) = (vec![1.0, -1.0], vec![0.0, 0.0]);
        cn.apply(&zn, &mut en);
        assert!((en[0] - en[1]).abs() < 1e-3, "coincidentes deberían co-moverse: {en:?}");
        // ε del par lejano: la 2ª componente casi ortogonal a z[0].
        let (zf, mut ef) = (vec![1.0, 0.0], vec![0.0, 0.0]);
        cf.apply(&zf, &mut ef);
        assert!(ef[1].abs() < 0.1, "lejanos casi independientes: {ef:?}");
    }

    #[test]
    fn deterministic_with_fixed_seed() {
        let src = validation_source();
        let refs: [&dyn Source; 1] = [&src];
        let gmpe = Bssa14 { mech: FaultMechanism::StrikeSlip };
        let frags = FragilitySet::uniform(FragilityModel::demo());
        let assets = grid_portfolio(16, 0.04);
        let a = correlated_year_loss_table(&gmpe, &refs, &frags, &assets, 0.2, 2000, 7);
        let b = correlated_year_loss_table(&gmpe, &refs, &frags, &assets, 0.2, 2000, 7);
        assert_eq!(a, b, "el Monte Carlo correlacionado no fue determinista");
    }

    /// El corazón de la feature: la correlación espacial engorda la cola de
    /// una cartera COMPACTA (activos dentro del rango JB) y es negligible en
    /// una DISPERSA (activos mucho más separados que el rango). Se compara la
    /// cola correlacionada contra el MC INDEPENDIENTE (chol = I), el control
    /// exacto — no contra la ELT cerrada, para aislar el efecto de correlación
    /// del error de cuadratura/inversión.
    #[test]
    fn correlation_fattens_compact_tail_but_not_disperse() {
        let src = validation_source();
        let refs: [&dyn Source; 1] = [&src];
        let gmpe = Bssa14 { mech: FaultMechanism::StrikeSlip };
        let frags = FragilitySet::uniform(FragilityModel::demo());
        let years = 120_000;
        let t = 500.0;

        for (name, extent, lo, hi) in [
            ("compacta", 0.04_f64, 1.08_f64, 2.0_f64),
            ("dispersa", 0.8_f64, 0.90_f64, 1.10_f64),
        ] {
            let assets = grid_portfolio(64, extent);
            let n = assets.len();
            // Correlacionado (JB) vs independiente (identidad) sobre la MISMA
            // cartera, mismo seed y misma maquinaria: la ÚNICA diferencia es la
            // matriz de correlación intra-evento.
            let jb = SpatialCorrelation::jayaram_baker(&assets);
            let id = SpatialCorrelation::independent(n);
            let corr = year_loss_table(&gmpe, &refs, &frags, &assets, 0.2, years, 20260721, &jb);
            let indep = year_loss_table(&gmpe, &refs, &frags, &assets, 0.2, years, 20260721, &id);

            let max_corr: Vec<f64> = corr.iter().map(|&(_, m)| m).collect();
            let max_indep: Vec<f64> = indep.iter().map(|&(_, m)| m).collect();
            let qc = quantile_at_rp(max_corr, t);
            let qi = quantile_at_rp(max_indep, t);
            let ratio = qc / qi;
            assert!(
                (lo..=hi).contains(&ratio),
                "cartera {name}: cola corr/indep a T={t} = {ratio:.3} fuera de [{lo}, {hi}] (qc={qc:.0} qi={qi:.0})"
            );
        }
    }

    /// El AAL es INVARIANTE al modo (la esperanza de la pérdida no cambia con
    /// la correlación): el AAL de la Year Loss Table correlacionada coincide
    /// con el AAL cerrado de la ELT `InterEvent` dentro del ruido de MC.
    #[test]
    fn correlated_aal_matches_closed_form() {
        use crate::ep::{event_loss_table, EventLossMode};
        let src = validation_source();
        let refs: [&dyn Source; 1] = [&src];
        let gmpe = Bssa14 { mech: FaultMechanism::StrikeSlip };
        let frags = FragilitySet::uniform(FragilityModel::demo());
        let assets = grid_portfolio(36, 0.04);
        let years = 200_000;

        let ylt = correlated_year_loss_table(&gmpe, &refs, &frags, &assets, 0.2, years, 20260721);
        let aal_mc: f64 = ylt.iter().map(|&(agg, _)| agg).sum::<f64>() / years as f64;

        let expo = Exposure::new(assets);
        let elt = event_loss_table(&gmpe, &refs, &frags, &expo, 0.2, EventLossMode::InterEvent);
        let aal_closed = elt.aal();

        let rel = (aal_mc - aal_closed).abs() / aal_closed;
        assert!(rel < 0.05, "AAL MC={aal_mc:.1} cerrado={aal_closed:.1} rel={rel:.4}");
    }
}
