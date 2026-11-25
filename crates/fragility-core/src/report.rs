//! Reporte de riesgo de cartera — la salida orientada a PRODUCTO
//! (RiesgoView: municipios/seguros). Combina en un solo objeto lo que las
//! otras capas calculan por separado:
//!
//! - por activo: valor, AAL propio y (opcional) pérdida de escenario,
//! - de cartera: AAL total, pérdida total de escenario, y la tabla EP con la
//!   pérdida OEP/AEP a períodos de retorno estándar (el "informe de
//!   exposición" que piden las aseguradoras).
//!
//! `core` sin I/O: acá viven los structs y el cálculo; la serialización
//! (JSON del CLI, el backend SaaS futuro vía path-dep) vive afuera. La
//! inversión pérdida↔período de retorno reusa
//! [`asperity_core::hazard::level_at_return_period`] sobre la curva Λ(x) de
//! la ELT (misma matemática que invertir una curva de peligro).

use crate::ep::{chile_event_loss_table, EventLossMode};
use crate::exposure::Exposure;
use crate::fragility::FragilitySet;
use crate::loss;
use tremor_core::Event;

/// Configuración del reporte. `Default` da valores razonables para Chile.
#[derive(Debug, Clone)]
pub struct ReportConfig {
    /// Niveles de IM (g, crecientes; PGA o SA(0.3s) según la tipología) para
    /// las curvas de peligro del AAL. Ver [`default_levels`].
    pub levels: Vec<f64>,
    /// Ancho de bin de magnitud para la G-R.
    pub dm: f64,
    /// Períodos de retorno (años) de la tabla EP.
    pub return_periods: Vec<f64>,
    /// Años simulados del Monte Carlo de AEP.
    pub mc_years: usize,
    /// Seed del Monte Carlo (determinista).
    pub seed: u64,
    /// Cómo construir la pérdida por evento de la ELT (default:
    /// [`EventLossMode::InterEvent`] — correlación espacial del término
    /// entre-evento; la cola de EP realista).
    pub elt_mode: EventLossMode,
}

/// Grilla de IM por defecto para el AAL: 61 niveles log-espaciados entre
/// 0.01 y 10 g (20 por década), la misma para PGA y SA(0.3s).
///
/// Reemplaza (2026-11-20) a la grilla lineal 0.05–1.5 g, que truncaba la cola
/// del peligro: en SA(0.3s) la tasa de excedencia en 1.5 g en Valparaíso es
/// ~1.2e-3/año (T ≈ 830 años) y el AAL quedaba ~35% bajo. Convergencia
/// medida en el piloto Valparaíso por zona (`examples/aal_convergence.rs`,
/// grilla maestra 0.005–20 g): el AAL cambia <0.01% al subir el techo de
/// 8 a 20 g y <0.01% al bajar el piso de 0.02 a 0.005 g; coincide con el AAL
/// de la ELT (que no usa grilla de IM) dentro de 0.05%.
pub fn default_levels() -> Vec<f64> {
    let (lo, hi, n) = (0.01_f64, 10.0_f64, 61);
    (0..n).map(|i| (lo.ln() + (hi / lo).ln() * f64::from(i) / f64::from(n - 1)).exp()).collect()
}

impl Default for ReportConfig {
    fn default() -> Self {
        Self {
            levels: default_levels(),
            dm: 0.1,
            return_periods: vec![25.0, 50.0, 100.0, 250.0, 500.0, 1000.0],
            mc_years: 20_000,
            seed: 42,
            elt_mode: EventLossMode::InterEvent,
        }
    }
}

/// Riesgo de un activo individual.
#[derive(Debug, Clone, Copy)]
pub struct AssetRisk {
    pub lon: f64,
    pub lat: f64,
    pub value: f64,
    /// Tipología constructiva del activo.
    pub typology: crate::exposure::Typology,
    /// Pérdida Anual Esperada del activo (misma unidad que `value`).
    pub aal: f64,
    /// Pérdida esperada bajo el escenario pedido (si se pidió).
    pub scenario_loss: Option<f64>,
}

/// Un punto de la tabla EP: pérdida con período de retorno `return_years`.
#[derive(Debug, Clone, Copy)]
pub struct EpPoint {
    pub return_years: f64,
    /// Pérdida de OCURRENCIA (mayor evento del año) con ese período de
    /// retorno — `None` si cae fuera del rango resoluble por la ELT.
    pub oep_loss: Option<f64>,
    /// Pérdida AGREGADA (suma del año) con ese período de retorno, del Monte
    /// Carlo — `None` si cae fuera del rango resuelto.
    pub aep_loss: Option<f64>,
}

/// Reporte de riesgo de la cartera completa.
#[derive(Debug, Clone)]
pub struct PortfolioReport {
    pub assets: Vec<AssetRisk>,
    pub total_value: f64,
    /// AAL de cartera (= Σ AAL por activo, por linealidad).
    pub total_aal: f64,
    /// Pérdida total del escenario pedido (si se pidió).
    pub scenario_total: Option<f64>,
    pub ep: Vec<EpPoint>,
    /// N° de eventos de la ELT subyacente (trazabilidad).
    pub elt_events: usize,
}

/// Construye el reporte de riesgo de la cartera sobre la zonación real de
/// Chile: AAL por activo (curvas de peligro batch), tabla EP de cartera
/// (ELT → OEP analítica + AEP Monte Carlo determinista) y, si `event` viene,
/// la pérdida de escenario por activo (BSSA14 vía `loss::scenario_loss`).
pub fn portfolio_report(
    frags: &FragilitySet,
    exposure: &Exposure,
    event: Option<&Event>,
    cfg: &ReportConfig,
) -> PortfolioReport {
    // AAL por activo (paralelo por activo, ver crate::parallel).
    let aal_per_asset = loss::asset_aals(frags, exposure, &cfg.levels, cfg.dm);

    // Escenario (opcional).
    let scenario = event.map(|ev| loss::scenario_loss(frags, ev, exposure));

    let assets: Vec<AssetRisk> = exposure
        .assets
        .iter()
        .enumerate()
        .map(|(i, a)| AssetRisk {
            lon: a.lon,
            lat: a.lat,
            value: a.value,
            typology: a.typology,
            aal: aal_per_asset[i],
            scenario_loss: scenario.as_ref().map(|(_, per)| per[i]),
        })
        .collect();

    // Year Loss Table de cartera → tabla EP. `Correlated` no tiene forma
    // cerrada (correlación espacial intra-evento): se simula por Monte Carlo
    // por evento (`crate::corr`). `Mean`/`InterEvent` construyen la ELT cerrada
    // y muestrean años de ella. Ambos caminos entregan la MISMA forma —
    // `(agregado, máximo)` por año — que consume `ep_from_annual`.
    let (annual, elt_events) = match cfg.elt_mode {
        EventLossMode::Correlated => crate::corr::chile_correlated_year_loss_table(
            frags,
            &exposure.assets,
            cfg.dm,
            cfg.mc_years,
            cfg.seed,
        ),
        mode => {
            let elt = chile_event_loss_table(frags, exposure, cfg.dm, mode);
            (elt.simulate_annual(cfg.mc_years, cfg.seed), elt.events.len())
        }
    };
    let ep = ep_from_annual(&annual, exposure.total_value(), &cfg.return_periods);

    PortfolioReport {
        total_value: exposure.total_value(),
        total_aal: aal_per_asset.iter().sum(),
        scenario_total: scenario.as_ref().map(|(t, _)| *t),
        assets,
        ep,
        elt_events,
    }
}

/// Invierte las curvas EP a pérdida-por-período-de-retorno desde UNA MISMA
/// simulación anual (Year Loss Table, práctica CAT estándar) — sin grilla de
/// umbrales (cuantizaba: Λ(x) es escalonada) y con OEP/AEP consistentes por
/// construcción (máximo ≤ suma por año ⇒ cuantiles ordenados; mezclar OEP
/// analítico con AEP Monte Carlo producía OEP > AEP en la cola, donde el MC
/// trunca los eventos más raros que 1/años). Cuantil empírico en la
/// probabilidad equivalente p* = 1 − exp(−1/T). Las curvas OEP ANALÍTICAS
/// exactas siguen disponibles en [`EventLossTable::oep`]/`exceedance_rates`.
fn ep_from_annual(annual: &[(f64, f64)], total_value: f64, return_periods: &[f64]) -> Vec<EpPoint> {
    if annual.is_empty() || total_value <= 0.0 {
        return return_periods
            .iter()
            .map(|&t| EpPoint { return_years: t, oep_loss: None, aep_loss: None })
            .collect();
    }
    // (agregado, máximo) por año, ordenados descendentes por separado (los
    // cuantiles de orden preservan máximo ≤ suma).
    let mut agg: Vec<f64> = annual.iter().map(|&(a, _)| a).collect();
    let mut max: Vec<f64> = annual.iter().map(|&(_, m)| m).collect();
    agg.sort_by(|a, b| b.partial_cmp(a).expect("pérdidas finitas"));
    max.sort_by(|a, b| b.partial_cmp(a).expect("pérdidas finitas"));

    return_periods
        .iter()
        .map(|&t| {
            let p = 1.0 - (-1.0 / t).exp();
            EpPoint {
                return_years: t,
                oep_loss: aep_quantile(&max, p),
                aep_loss: aep_quantile(&agg, p),
            }
        })
        .collect()
}

/// Cuantil empírico superior de las pérdidas anuales (orden descendente) en
/// probabilidad de excedencia `p`, con interpolación lineal entre posiciones.
fn aep_quantile(annual_desc: &[f64], p: f64) -> Option<f64> {
    let n = annual_desc.len();
    if n == 0 || p <= 0.0 || p >= 1.0 {
        return None;
    }
    let pos = p * n as f64 - 0.5; // convención de punto medio
    if pos <= 0.0 {
        return None; // más raro de lo que el MC resuelve: no extrapolar
    }
    let i = pos.floor() as usize;
    if i + 1 >= n {
        return Some(annual_desc[n - 1]);
    }
    let frac = pos - i as f64;
    Some(annual_desc[i] * (1.0 - frac) + annual_desc[i + 1] * frac)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::exposure::Asset;

    fn demo_exposure() -> Exposure {
        Exposure::new(vec![
            Asset::new(-71.6, -33.0, 100_000.0),
            Asset::new(-71.7, -33.1, 250_000.0),
        ])
    }

    /// Un solo test end-to-end (el reporte construye la zonación de Chile dos
    /// veces: curvas de peligro + ELT — caro en debug).
    #[test]
    fn report_end_to_end() {
        let frag = FragilitySet::uniform(crate::FragilityModel::demo());
        let expo = demo_exposure();
        let cfg = ReportConfig { dm: 0.25, mc_years: 4000, ..ReportConfig::default() };
        let ev = Event::new(-71.6, -33.05, 20.0, 7.0);
        let r = portfolio_report(&frag, &expo, Some(&ev), &cfg);

        // Consistencia interna: totales = suma del detalle.
        assert_eq!(r.assets.len(), 2);
        assert!((r.total_value - expo.total_value()).abs() < 1e-9);
        let sum_aal: f64 = r.assets.iter().map(|a| a.aal).sum();
        assert!((r.total_aal - sum_aal).abs() / r.total_aal < 1e-12);
        assert!(r.total_aal > 0.0);
        let sum_sc: f64 = r.assets.iter().map(|a| a.scenario_loss.unwrap()).sum();
        assert!((r.scenario_total.unwrap() - sum_sc).abs() / sum_sc < 1e-12);
        assert!(r.elt_events > 0);

        // Escenario coincide con loss::scenario_loss directo.
        let (direct, _) = crate::loss::scenario_loss(&frag, &ev, &expo);
        assert!((r.scenario_total.unwrap() - direct).abs() < 1e-9);

        // Tabla EP: pérdida OEP crece con el período de retorno (donde resuelve)
        // y AEP ≥ OEP al mismo período (agregado domina al máximo).
        let resolved: Vec<(f64, f64)> = r
            .ep
            .iter()
            .filter_map(|p| p.oep_loss.map(|l| (p.return_years, l)))
            .collect();
        assert!(resolved.len() >= 2, "EP no resolvió casi ningún período: {:?}", r.ep);
        for w in resolved.windows(2) {
            assert!(w[1].1 >= w[0].1, "OEP no monótona en T: {resolved:?}");
        }
        for p in &r.ep {
            if let (Some(o), Some(a)) = (p.oep_loss, p.aep_loss) {
                assert!(a >= o * 0.95, "AEP < OEP en T={}: aep={a:.0} oep={o:.0}", p.return_years);
            }
        }

        // Sin escenario: los campos de escenario quedan None.
        let r2 = portfolio_report(&frag, &expo, None, &cfg);
        assert!(r2.scenario_total.is_none());
        assert!(r2.assets.iter().all(|a| a.scenario_loss.is_none()));
    }
}
