//! Curvas de excedencia de pérdida (EP) sobre la zonación real de Chile.
//!
//! Construye una **Event Loss Table** (ELT), el objeto estándar de la
//! modelación CAT: un "evento" es un par (fuente, bin de magnitud G-R) de la
//! zonación de Chile (`asperity_core::chile` — 113 fallas corticales BSSA14 +
//! 4 zonas interfase y 20 sub-zonas intraslab Montalva17, mismas fuentes y
//! GMPEs que `loss::aal`), con su tasa anual ν(M) y su pérdida media de
//! cartera E[L | evento].
//!
//! La pérdida media por evento es EXACTA aunque la ubicación dentro de la
//! fuente sea incierta: la esperanza es lineal, así que se integra por activo
//! sobre la distribución de distancia de la fuente (`Source::for_each_distance`)
//! sin necesitar la ubicación conjunta. La incertidumbre aleatoria de la GMPE
//! (sigma total, ln) entra en forma cerrada vía
//! [`crate::fragility::FragilityModel::expected_loss_ratio_lognormal`].
//!
//! De la ELT salen:
//! - **AAL**: Σ ν·E[L] — misma integral que `loss::aal` (que discretiza la
//!   curva de peligro en niveles de IM); sirve de chequeo cruzado.
//! - **OEP** (*Occurrence EP*): probabilidad anual de que la MAYOR pérdida de
//!   un solo evento supere x. Analítica bajo Poisson: OEP(x) = 1 − exp(−Λ(x)),
//!   con Λ(x) = Σ tasas de los eventos con pérdida > x.
//! - **AEP** (*Aggregate EP*): probabilidad anual de que la SUMA de pérdidas
//!   del año supere x. Monte Carlo determinista (RNG propio con seed fija —
//!   sin dependencias, reproducible bit a bit).
//!
//! Correlación espacial ([`EventLossMode::InterEvent`], el default del CLI):
//! el término INTER-evento de la GMPE (η·τ, común a todos los sitios — la
//! fuente dominante de correlación espacial de cartera) se desagrega en 13
//! nodos de Gauss-Hermite: cada evento (fuente, bin M) se convierte en 13
//! sub-eventos con tasa ν·w_k y pérdida L(η_k), donde por activo la pérdida
//! usa mediana desplazada η_k·τ y dispersión residual φ (intra-evento). El
//! término intra-evento se asume INDEPENDIENTE entre activos y se promedia
//! (ley de grandes números — exacto para carteras grandes; en carteras de
//! pocos activos subestima la varianza residual, documentado). El AAL es
//! invariante (la esperanza no cambia); la cola de OEP/AEP se engorda, que
//! es el efecto físico buscado. [`EventLossMode::Mean`] conserva el
//! comportamiento anterior (pérdida media, sigma total en forma cerrada) —
//! para AAL/validación es idéntico e ideal.

use crate::exposure::Exposure;
use crate::fragility::FragilitySet;
use crate::parallel;
use asperity_core::chile;
use asperity_core::source::Source;
use tremor_core::gmpe::bssa14::Bssa14;
use tremor_core::gmpe::montalva17::Montalva17;
use tremor_core::gmpe::{FaultMechanism, Gmpe};

/// Cómo construir la pérdida por evento de la ELT.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum EventLossMode {
    /// Pérdida MEDIA por evento (sigma total de la GMPE en forma cerrada).
    /// AAL exacto; cola de EP sin incertidumbre secundaria.
    Mean,
    /// Desagrega el término inter-evento (η común a la cartera) en 13 nodos
    /// de Gauss-Hermite — correlación espacial perfecta del término
    /// entre-evento, intra-evento independiente promediado por activo.
    #[default]
    InterEvent,
    /// Además del inter-evento, correlaciona espacialmente el término
    /// INTRA-evento (Jayaram-Baker) — engorda la cola de EP de carteras
    /// compactas. NO tiene forma cerrada: se simula por Monte Carlo por evento
    /// y produce una Year Loss Table, no una ELT de pares `(tasa, pérdida)`;
    /// ver [`crate::corr`]. Los constructores de ELT
    /// ([`event_loss_table`]/[`chile_event_loss_table`]) tratan este modo como
    /// [`InterEvent`](Self::InterEvent) (misma pérdida MEDIA por evento — el
    /// AAL es invariante); la cola correlacionada real sale de
    /// [`crate::corr::chile_correlated_year_loss_table`], por donde el reporte
    /// enruta este modo.
    Correlated,
}

/// Nodos y pesos de Gauss-Hermite (13 puntos, probabilists': peso N(0,1)),
/// generados con `numpy.polynomial.hermite_e.hermegauss(13)` y normalizados
/// (Σw = 1, Σw·z² = 1 — verificado en tests).
const GH13: [(f64, f64); 13] = [
    (-5.8001672523865, 2.722627642805891e-08),
    (-4.59139844893652, 1.152659652733385e-05),
    (-3.56344438028163, 6.812363504429274e-04),
    (-2.62068997343221, 1.177056050599653e-02),
    (-1.72541837958824, 7.916895586045e-02),
    (-0.85667949351945, 2.378715229641363e-01),
    (0.0, 3.409923409923409e-01),
    (0.85667949351945, 2.378715229641363e-01),
    (1.72541837958824, 7.916895586045e-02),
    (2.62068997343221, 1.177056050599653e-02),
    (3.56344438028163, 6.812363504429274e-04),
    (4.59139844893652, 1.152659652733385e-05),
    (5.8001672523865, 2.722627642805891e-08),
];

/// Un evento de la ELT: tasa anual de ocurrencia y pérdida media de cartera.
#[derive(Debug, Clone, Copy)]
pub struct EventLoss {
    /// Tasa anual de ocurrencia (Poisson) del evento.
    pub rate: f64,
    /// Pérdida media de cartera si el evento ocurre (unidad de `Asset::value`).
    pub loss: f64,
}

/// Event Loss Table: la lista de eventos (fuente × bin de magnitud) con su
/// tasa y pérdida media. Construir con [`chile_event_loss_table`].
#[derive(Debug, Clone, Default)]
pub struct EventLossTable {
    pub events: Vec<EventLoss>,
}

/// Agrega a `out` los eventos (fuente × bin G-R) de un grupo de fuentes
/// homogéneo en GMPE — mismo agrupamiento que `chile_hazard_curve_batch`.
fn push_events<G: Gmpe>(
    gmpe: &G,
    sources: &[&dyn Source],
    frags: &FragilitySet,
    assets: &[crate::exposure::Asset],
    dm: f64,
    mode: EventLossMode,
    out: &mut Vec<EventLoss>,
) {
    for s in sources {
        for (m, nu_m) in s.gr().bin_rates(dm) {
            match mode {
                EventLossMode::Mean => {
                    let mut loss = 0.0;
                    for a in assets {
                        let model = frags.model(a.typology);
                        // `for_each_distance` (no `distance_distribution`): el
                        // hot path — evita materializar un Vec por (fuente ×
                        // bin M × activo). Ver `Source::for_each_distance`.
                        let mut e_lr = 0.0;
                        s.for_each_distance(a.lon, a.lat, m, &mut |w, r| {
                            let p = gmpe.predict(model.im, m, r, a.vs30);
                            e_lr += w * model.expected_loss_ratio_lognormal(p.ln_median, p.sigma());
                        });
                        loss += a.value * e_lr;
                    }
                    out.push(EventLoss { rate: nu_m, loss });
                }
                // `Correlated` no tiene forma cerrada de ELT; para el AAL /
                // conteo de eventos se representa por su media, idéntica a
                // `InterEvent` (la correlación intra no cambia la esperanza).
                // La cola correlacionada real vive en `crate::corr`.
                EventLossMode::InterEvent | EventLossMode::Correlated => {
                    // Un sub-evento por nodo η_k: mediana desplazada η_k·τ
                    // (común a TODOS los activos — correlación perfecta del
                    // término entre-evento), dispersión residual φ.
                    let mut losses = [0.0f64; GH13.len()];
                    for a in assets {
                        let model = frags.model(a.typology);
                        s.for_each_distance(a.lon, a.lat, m, &mut |w, r| {
                            let p = gmpe.predict(model.im, m, r, a.vs30);
                            for (k, &(z, _)) in GH13.iter().enumerate() {
                                losses[k] += a.value
                                    * w
                                    * model.expected_loss_ratio_lognormal(
                                        p.ln_median + z * p.tau,
                                        p.phi,
                                    );
                            }
                        });
                    }
                    for (k, &(_, wk)) in GH13.iter().enumerate() {
                        out.push(EventLoss { rate: nu_m * wk, loss: losses[k] });
                    }
                }
            }
        }
    }
}

/// ELT de la cartera para UN grupo fuente-GMPE arbitrario (una GMPE, un
/// conjunto de fuentes homogéneo en ella). Es el bloque de construcción
/// general — [`chile_event_loss_table`] lo aplica por régimen tectónico y
/// suma. Expuesto para validación controlada (una sola fuente + una GMPE,
/// sin la zonación completa de Chile) y para modelos de fuentes ad hoc.
pub fn event_loss_table<G: Gmpe>(
    gmpe: &G,
    sources: &[&dyn Source],
    frags: &FragilitySet,
    exposure: &Exposure,
    dm: f64,
    mode: EventLossMode,
) -> EventLossTable {
    let mut events = Vec::new();
    push_events(gmpe, sources, frags, &exposure.assets, dm, mode, &mut events);
    EventLossTable { events }
}

/// ELT de la cartera sobre la zonación sísmica REAL de Chile completa —
/// mismas fuentes, mismo agrupamiento por GMPE y mismo `dm` que
/// `chile_hazard_curve_batch` (BSSA14 por mecanismo para las 113 fallas
/// corticales, Montalva17 interfase para las 4 zonas, Montalva17 intraslab
/// con profundidad real para las 20 sub-zonas).
pub fn chile_event_loss_table(
    frags: &FragilitySet,
    exposure: &Exposure,
    dm: f64,
    mode: EventLossMode,
) -> EventLossTable {
    // Paralelo POR ACTIVO: cada hilo recorre la zonación completa para su
    // trozo de cartera y produce la MISMA secuencia de eventos (mismas
    // fuentes, mismos bines, mismo orden) con pérdidas parciales; se suman en
    // orden de trozo (determinista — ver `crate::parallel`).
    let parts = parallel::map_chunks(&exposure.assets, |assets| {
        events_for_assets(frags, assets, dm, mode)
    });
    let mut events = match parts.first() {
        Some(first) => first.clone(),
        None => return EventLossTable::default(),
    };
    for part in parts.iter().skip(1) {
        debug_assert_eq!(events.len(), part.len(), "los hilos produjeron ELTs distintas");
        for (e, p) in events.iter_mut().zip(part) {
            e.loss += p.loss;
        }
    }
    EventLossTable { events }
}

/// La ELT de un SUBCONJUNTO de activos sobre la zonación completa de Chile
/// (tasas correctas; pérdidas = solo las de esos activos). Sumar las de todos
/// los subconjuntos da la ELT de la cartera, porque la pérdida por evento es
/// aditiva en los activos.
fn events_for_assets(
    frags: &FragilitySet,
    assets: &[crate::exposure::Asset],
    dm: f64,
    mode: EventLossMode,
) -> Vec<EventLoss> {
    let mut events = Vec::new();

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
            push_events(&Bssa14 { mech }, &group, frags, assets, dm, mode, &mut events);
        }
    }

    let interface = chile::interface_zones();
    let interface_refs: Vec<&dyn Source> = interface.iter().map(|z| z as &dyn Source).collect();
    push_events(&Montalva17::interface(), &interface_refs, frags, assets, dm, mode, &mut events);

    for (zone, depth) in chile::intraslab_zones().iter().zip(chile::intraslab_depths_km()) {
        let refs: [&dyn Source; 1] = [zone as &dyn Source];
        push_events(&Montalva17::intraslab(depth), &refs, frags, assets, dm, mode, &mut events);
    }
    events
}



impl EventLossTable {
    /// Pérdida Anual Esperada desde la ELT: Σ ν·E[L]. Debe ser consistente
    /// con `loss::aal` (misma integral, discretizada distinto).
    pub fn aal(&self) -> f64 {
        self.events.iter().map(|e| e.rate * e.loss).sum()
    }

    /// Λ(x): tasa anual de eventos con pérdida > x, para cada umbral. Es la
    /// "curva de excedencia en tasa" — se puede invertir a período de retorno
    /// con `asperity_core::hazard::return_period` / `level_at_return_period`.
    pub fn exceedance_rates(&self, thresholds: &[f64]) -> Vec<f64> {
        thresholds
            .iter()
            .map(|&t| self.events.iter().filter(|e| e.loss > t).map(|e| e.rate).sum())
            .collect()
    }

    /// OEP: probabilidad anual de que la mayor pérdida de UN evento supere
    /// cada umbral. Analítica bajo Poisson: 1 − exp(−Λ(x)).
    pub fn oep(&self, thresholds: &[f64]) -> Vec<f64> {
        self.exceedance_rates(thresholds).into_iter().map(|l| 1.0 - (-l).exp()).collect()
    }

    /// AEP: probabilidad anual de que la pérdida AGREGADA del año supere cada
    /// umbral. Monte Carlo de `years` años simulados con seed fija
    /// (determinista): por año, N° de eventos ~ Poisson(Λ_total) y cada
    /// evento se sortea proporcional a su tasa. AEP(x) ≥ OEP(x) siempre
    /// (la suma anual domina al máximo anual).
    pub fn aep(&self, thresholds: &[f64], years: usize, seed: u64) -> Vec<f64> {
        let annual = self.simulate_annual(years, seed);
        thresholds
            .iter()
            .map(|&t| annual.iter().filter(|&&(agg, _)| agg > t).count() as f64 / years as f64)
            .collect()
    }

    /// Simulación anual (Year Loss Table): por año, (pérdida AGREGADA,
    /// pérdida MÁXIMA de un evento). Es el Monte Carlo detrás de
    /// [`aep`](Self::aep), expuesto para estadísticas de cuantil exactas
    /// (sin grilla) y para que OEP y AEP del reporte salgan de la MISMA
    /// simulación (consistencia máximo ≤ suma por año garantizada).
    pub fn simulate_annual(&self, years: usize, seed: u64) -> Vec<(f64, f64)> {
        assert!(years > 0, "years debe ser > 0");
        let mut cum = Vec::with_capacity(self.events.len());
        let mut acc = 0.0;
        for e in &self.events {
            acc += e.rate;
            cum.push(acc);
        }
        let total_rate = acc;

        let mut annual = Vec::with_capacity(years);
        let mut rng = SplitMix64(seed);
        for _ in 0..years {
            let k = poisson(&mut rng, total_rate);
            let mut agg = 0.0;
            let mut max = 0.0f64;
            for _ in 0..k {
                let u = rng.next_f64() * total_rate;
                let i = cum.partition_point(|&c| c <= u).min(self.events.len() - 1);
                agg += self.events[i].loss;
                max = max.max(self.events[i].loss);
            }
            annual.push((agg, max));
        }
        annual
    }
}

/// RNG determinista sin dependencias (SplitMix64, Steele et al. 2014) — solo
/// para el Monte Carlo de AEP; NO criptográfico.
struct SplitMix64(u64);

impl SplitMix64 {
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Uniforme en [0, 1) con 53 bits de mantisa.
    fn next_f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// Muestra Poisson(λ): Knuth (exacto) para λ chico; aproximación normal
/// redondeada para λ grande (donde Knuth se vuelve O(λ) y el producto de
/// uniformes tiende a underflow).
fn poisson(rng: &mut SplitMix64, lambda: f64) -> usize {
    if lambda <= 0.0 {
        return 0;
    }
    if lambda < 30.0 {
        let l = (-lambda).exp();
        let mut k = 0usize;
        let mut p = 1.0;
        loop {
            p *= rng.next_f64();
            if p < l {
                return k;
            }
            k += 1;
        }
    } else {
        // Box-Muller sobre dos uniformes.
        let u1 = rng.next_f64().max(f64::MIN_POSITIVE);
        let u2 = rng.next_f64();
        let z = (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos();
        (lambda + lambda.sqrt() * z).round().max(0.0) as usize
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::exposure::Asset;
    use crate::fragility::FragilityModel;
    use crate::loss;

    /// Envoltorio corto para los tests (modo Mean, el barato).
    fn elt_mean(expo: &Exposure, frag: &FragilitySet, dm: f64) -> EventLossTable {
        chile_event_loss_table(frag, expo, dm, EventLossMode::Mean)
    }

    fn demo_exposure() -> Exposure {
        Exposure::new(vec![
            Asset::new(-71.6, -33.0, 100_000.0),
            Asset::new(-71.7, -33.1, 250_000.0),
        ])
    }

    /// La ELT es cara de construir (zonación completa de Chile por bin de
    /// magnitud), así que un solo test end-to-end la construye UNA vez y
    /// verifica todas las propiedades sobre ella.
    #[test]
    fn elt_end_to_end() {
        let frag = FragilitySet::uniform(FragilityModel::demo());
        let expo = demo_exposure();
        let dm = 0.25;
        let elt = chile_event_loss_table(&frag, &expo, dm, EventLossMode::Mean);

        // Estructura: hay eventos, tasas positivas, pérdidas acotadas por el
        // valor expuesto (LR ≤ 1 por activo).
        assert!(!elt.events.is_empty());
        let tv = expo.total_value();
        for e in &elt.events {
            assert!(e.rate > 0.0, "tasa no positiva: {e:?}");
            assert!((0.0..=tv).contains(&e.loss), "pérdida fuera de [0, TV]: {e:?}");
        }

        // AAL de la ELT consistente con el AAL por curva de peligro (misma
        // integral, discretizada distinto: la curva trunca IM fuera de
        // [levels[0], levels[n-1]], la ELT no — banda ancha a propósito).
        let levels = [0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0];
        let aal_hc = loss::aal(&frag, &expo, &levels, dm);
        let aal_elt = elt.aal();
        assert!(aal_elt > 0.0 && aal_elt.is_finite());
        let ratio = aal_elt / aal_hc;
        assert!((0.3..=3.0).contains(&ratio), "aal_elt={aal_elt:.1} aal_hc={aal_hc:.1} ratio={ratio:.2}");

        // OEP: en [0, 1], monótona no creciente en el umbral, y OEP(0) =
        // 1 − exp(−Λ_total sobre eventos con pérdida > 0).
        let thresholds = [0.0, 0.001 * tv, 0.01 * tv, 0.05 * tv, 0.2 * tv];
        let oep = elt.oep(&thresholds);
        for p in &oep {
            assert!((0.0..=1.0).contains(p), "oep fuera de [0,1]: {oep:?}");
        }
        for w in oep.windows(2) {
            assert!(w[0] >= w[1] - 1e-12, "oep no monótona: {oep:?}");
        }
        let lambda_pos: f64 = elt.events.iter().filter(|e| e.loss > 0.0).map(|e| e.rate).sum();
        assert!((oep[0] - (1.0 - (-lambda_pos).exp())).abs() < 1e-12);

        // AEP: determinista con la misma seed, y domina a la OEP en todo
        // umbral (agregado anual ≥ máximo anual) módulo ruido de MC.
        let years = 4000;
        let aep = elt.aep(&thresholds, years, 42);
        let aep_again = elt.aep(&thresholds, years, 42);
        assert_eq!(aep, aep_again, "AEP no determinista con la misma seed");
        for (i, (&a, &o)) in aep.iter().zip(&oep).enumerate() {
            assert!(a >= o - 0.02, "AEP < OEP en umbral {i}: aep={a:.4} oep={o:.4}");
        }
    }

    #[test]
    fn gh13_weights_are_a_probability_with_unit_variance() {
        let sw: f64 = GH13.iter().map(|&(_, w)| w).sum();
        let sz2: f64 = GH13.iter().map(|&(z, w)| w * z * z).sum();
        assert!((sw - 1.0).abs() < 1e-12, "Σw={sw}");
        assert!((sz2 - 1.0).abs() < 1e-12, "Σw·z²={sz2}");
    }

    #[test]
    fn inter_event_mode_preserves_aal_and_fattens_the_tail() {
        let frag = FragilitySet::uniform(FragilityModel::demo());
        let expo = demo_exposure();
        let dm = 0.25;
        let mean = chile_event_loss_table(&frag, &expo, dm, EventLossMode::Mean);
        let corr = chile_event_loss_table(&frag, &expo, dm, EventLossMode::InterEvent);

        // 13 sub-eventos por evento.
        assert_eq!(corr.events.len(), mean.events.len() * GH13.len());

        // El AAL es invariante (la esperanza no cambia al desagregar η);
        // banda chica por el error de cuadratura GH sobre una función acotada.
        let (a_mean, a_corr) = (mean.aal(), corr.aal());
        let rel = (a_corr - a_mean).abs() / a_mean;
        assert!(rel < 0.02, "AAL mean={a_mean:.1} corr={a_corr:.1} rel={rel:.4}");

        // La cola se engorda: en el umbral alto donde el modo media ya casi
        // no excede, el modo correlacionado debe exceder con MÁS tasa.
        let tv = expo.total_value();
        let hi = [0.30 * tv];
        let lam_mean = mean.exceedance_rates(&hi)[0];
        let lam_corr = corr.exceedance_rates(&hi)[0];
        assert!(
            lam_corr > lam_mean,
            "cola no engordó: mean={lam_mean:.3e} corr={lam_corr:.3e}"
        );
    }

    /// El invariante que sostiene la paralelización por activo: la ELT de la
    /// cartera completa es la SUMA (evento a evento) de las ELTs de sus
    /// partes, porque la pérdida por evento es aditiva en los activos. Si
    /// esto se rompe, el resultado dependería del particionado (= del número
    /// de hilos), no solo en el último bit.
    #[test]
    fn elt_is_additive_over_asset_subsets() {
        let frag = FragilitySet::uniform(FragilityModel::demo());
        let dm = 0.5;
        let assets = demo_exposure().assets;
        let whole = elt_mean(&Exposure::new(assets.clone()), &frag, dm);
        let a = elt_mean(&Exposure::new(vec![assets[0]]), &frag, dm);
        let b = elt_mean(&Exposure::new(vec![assets[1]]), &frag, dm);

        assert_eq!(whole.events.len(), a.events.len());
        for ((w, x), y) in whole.events.iter().zip(&a.events).zip(&b.events) {
            assert!((w.rate - x.rate).abs() < 1e-15, "las tasas deben ser iguales");
            let sum = x.loss + y.loss;
            let d = (w.loss - sum).abs();
            assert!(d <= 1e-9 * sum.max(1.0), "pérdida no aditiva: {} vs {sum}", w.loss);
        }
    }

    #[test]
    fn poisson_mean_is_close_for_small_and_large_lambda() {
        let mut rng = SplitMix64(7);
        for lambda in [0.5, 5.0, 80.0] {
            let n = 20_000;
            let mean: f64 = (0..n).map(|_| poisson(&mut rng, lambda) as f64).sum::<f64>() / n as f64;
            assert!(
                (mean - lambda).abs() < 0.05 * lambda + 0.05,
                "lambda={lambda} media empírica={mean}"
            );
        }
    }
}
