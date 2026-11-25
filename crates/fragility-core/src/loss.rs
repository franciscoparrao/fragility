//! Pérdidas: escenario (vía `tremor`) y anual esperada AAL (vía `asperity`).

use crate::exposure::Exposure;
use crate::fragility::{FragilityModel, FragilitySet};
use asperity_core::chile;
use tremor_core::gmpe::bssa14::Bssa14;
use tremor_core::gmpe::Im;
use tremor_core::shakemap;
use tremor_core::{Event, Site};


/// Pérdida de escenario para un evento: campo de movimiento de `tremor`
/// (GMPE cortical real BSSA14, no `GenericAttenuation` placeholder) +
/// fragilidades POR TIPOLOGÍA de cada activo. Devuelve (pérdida total,
/// pérdida por activo).
///
/// **IMT por tipología**: cada activo se evalúa en el IM en que su curva de
/// fragilidad está calibrada (`FragilityModel::im`) — SA(0.3s) para las clases
/// GEM que lo usan, PGA para las demás. Los activos se agrupan por IM y se
/// resuelve un campo mediano genérico por grupo (`shakemap::im_median_field`);
/// para PGA el resultado es idéntico a `median_field` (mismo `predict_geo`).
pub fn scenario_loss(
    frags: &FragilitySet,
    event: &Event,
    exposure: &Exposure,
) -> (f64, Vec<f64>) {
    let gmpe = Bssa14::default();
    let n = exposure.assets.len();
    let mut per = vec![0.0; n];

    for im in distinct_ims(frags, &exposure.assets) {
        let idxs: Vec<usize> =
            (0..n).filter(|&i| frags.model(exposure.assets[i].typology).im == im).collect();
        let sites: Vec<Site> = idxs
            .iter()
            .map(|&i| {
                let a = &exposure.assets[i];
                Site::new(a.lon, a.lat, a.vs30)
            })
            .collect();
        let medians = shakemap::im_median_field(
            &gmpe,
            event,
            shakemap::Source::Point,
            shakemap::DistanceMetric::Rjb,
            im,
            &sites,
        );
        for (k, &i) in idxs.iter().enumerate() {
            let a = &exposure.assets[i];
            per[i] = a.value * frags.model(a.typology).expected_loss_ratio(medians[k]);
        }
    }
    (per.iter().sum(), per)
}

/// Los IM de demanda DISTINTOS presentes en la cartera (según la tipología de
/// cada activo). Son 1–2 en la práctica (PGA y/o SA(0.3s)); se recorren sin
/// ordenar (`Im` no es `Ord`), con chequeo de pertenencia lineal.
fn distinct_ims(frags: &FragilitySet, assets: &[crate::exposure::Asset]) -> Vec<Im> {
    let mut out: Vec<Im> = Vec::new();
    for a in assets {
        let im = frags.model(a.typology).im;
        if !out.contains(&im) {
            out.push(im);
        }
    }
    out
}

/// Pérdida Anual Esperada (AAL): integra la pérdida sobre la curva de
/// peligro REAL de Chile (`asperity_core::chile::chile_hazard_curve_batch`
/// -- 113 fallas corticales + 4 zonas interfase + 20 sub-zonas intraslab,
/// construidas una sola vez y reusadas para todos los activos) para cada
/// activo. `levels` en g (crecientes), `dm` para la G-R. Ya no recibe una
/// fuente puntual genérica: el peligro es siempre la zonación real de
/// Chile, coherente con que `fragility` (RiesgoView) es un producto
/// específico para Chile.
pub fn aal(frags: &FragilitySet, exposure: &Exposure, levels: &[f64], dm: f64) -> f64 {
    asset_aals(frags, exposure, levels, dm).iter().sum()
}

/// AAL de CADA activo (misma integral que [`aal`], conservando el detalle).
/// Paralelo por activo — cada hilo construye la zonación una vez para su
/// trozo de cartera (ver [`crate::parallel`] para el determinismo).
pub fn asset_aals(
    frags: &FragilitySet,
    exposure: &Exposure,
    levels: &[f64],
    dm: f64,
) -> Vec<f64> {
    crate::parallel::map_chunks(&exposure.assets, |assets| {
        // Agrupa por IM de la tipología: la curva de peligro de cada activo se
        // computa en el IM en que su fragilidad está calibrada (PGA o SA(0.3s)).
        // Solo hay 1–2 IMs, así que a lo más se construye la zonación dos veces.
        let mut out = vec![0.0f64; assets.len()];
        for im in distinct_ims(frags, assets) {
            let idxs: Vec<usize> =
                (0..assets.len()).filter(|&i| frags.model(assets[i].typology).im == im).collect();
            let sites: Vec<(f64, f64, f64)> =
                idxs.iter().map(|&i| (assets[i].lon, assets[i].lat, assets[i].vs30)).collect();
            let curves = chile::chile_hazard_curve_batch(&sites, im, levels, dm);
            for (k, &i) in idxs.iter().enumerate() {
                let a = &assets[i];
                out[i] = a.value * aal_from_curve(frags.model(a.typology), levels, &curves[k]);
            }
        }
        out
    })
    .into_iter()
    .flatten()
    .collect()
}

/// AAL POR UNIDAD DE VALOR desde una curva de peligro ya calculada (`levels`
/// en g crecientes, `rates` = tasa anual de excedencia en cada nivel). Es el
/// kernel de integración de [`aal`], expuesto aparte para poder alimentar una
/// curva de peligro arbitraria (p. ej. de OpenQuake, para validación, o de un
/// PSHA externo).
///
/// **Cola sobre el último nivel**: la tasa `rates[last]` (eventos con IM >
/// `levels[last]`) recibe pérdida `ELR(levels[last])` — cota INFERIOR de su
/// contribución real, porque la ELR es creciente en IM. Sin este término la
/// integral descartaba toda la cola (bug corregido el 2026-11-20: con la
/// grilla vieja 0.05–1.5 g, SA(0.3s) en Valparaíso tiene λ(1.5 g) ≈ 1.2e-3/año,
/// T ≈ 830 años, y el AAL quedaba subestimado). El término solo es una red de
/// seguridad: la grilla debe llegar lo bastante alto como para que la cola
/// sea despreciable (ver [`crate::report::default_levels`]). Bajo
/// `levels[0]` no se integra nada: el primer nivel debe estar donde la ELR ≈ 0.
pub fn aal_from_curve(frag: &FragilityModel, levels: &[f64], rates: &[f64]) -> f64 {
    assert_eq!(levels.len(), rates.len(), "levels y rates deben tener el mismo largo");
    let mut total = 0.0;
    for i in 0..levels.len().saturating_sub(1) {
        let im_mid = 0.5 * (levels[i] + levels[i + 1]);
        let dlambda = (rates[i] - rates[i + 1]).max(0.0);
        total += frag.expected_loss_ratio(im_mid) * dlambda;
    }
    if let (Some(&l), Some(&r)) = (levels.last(), rates.last()) {
        total += frag.expected_loss_ratio(l) * r.max(0.0);
    }
    total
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

    #[test]
    fn scenario_loss_is_positive_and_bounded() {
        let (total, per) = scenario_loss(
            &FragilitySet::uniform(FragilityModel::demo()),
            &Event::new(-71.6, -33.05, 20.0, 7.0),
            &demo_exposure(),
        );
        assert!(total > 0.0);
        assert!(total <= demo_exposure().total_value());
        assert_eq!(per.len(), 2);
    }

    /// Curva sintética de cola conocida: λ(x) = λ0·(x/x0)^(−k).
    fn power_curve(levels: &[f64]) -> Vec<f64> {
        levels.iter().map(|&x| 1e-2 * (x / 0.05_f64).powf(-2.0)).collect()
    }

    fn logspace(lo: f64, hi: f64, n: usize) -> Vec<f64> {
        (0..n).map(|i| (lo.ln() + (hi / lo).ln() * i as f64 / (n - 1) as f64).exp()).collect()
    }

    /// Regresión del bug de cola (2026-11-20): si TODA la tasa está sobre el
    /// último nivel (curva plana), la integral entre niveles da 0 y el AAL
    /// debe ser exactamente λ·ELR(último nivel). El kernel viejo daba 0.
    #[test]
    fn tail_above_last_level_is_counted() {
        let f = FragilityModel::demo();
        let levels = [0.05, 0.1, 0.5, 1.0, 1.5];
        let rates = [1e-3; 5];
        let aal = aal_from_curve(&f, &levels, &rates);
        let expect = 1e-3 * f.expected_loss_ratio(1.5);
        assert!(expect > 0.0);
        assert!((aal - expect).abs() < 1e-15, "aal={aal:e} esperado={expect:e}");
    }

    /// Con una cola de potencia conocida, la grilla truncada en 1.5 g debe
    /// quedar ACOTADA entre el kernel sin cola (subestima) y la referencia
    /// fina hasta 100 g, y la grilla por defecto del reporte debe converger a
    /// la referencia (<1%). Falla con el kernel viejo (sin término de cola):
    /// la truncada quedaría lejos de la referencia y el default no llegaría.
    #[test]
    fn truncated_grid_with_tail_is_bounded_and_default_converges() {
        // Hormigón GEM (θ altos): la clase que concentra su pérdida en la cola.
        let set = FragilitySet::gem_chile();
        let f = set.model(crate::exposure::Typology::Rc).clone();
        let fine = logspace(0.005, 100.0, 4000);
        let reference = aal_from_curve(&f, &fine, &power_curve(&fine));

        let trunc: Vec<f64> = (1..=30).map(|i| 0.05 * f64::from(i)).collect();
        let r_trunc = power_curve(&trunc);
        let with_tail = aal_from_curve(&f, &trunc, &r_trunc);
        let no_tail: f64 = (0..trunc.len() - 1)
            .map(|i| {
                f.expected_loss_ratio(0.5 * (trunc[i] + trunc[i + 1]))
                    * (r_trunc[i] - r_trunc[i + 1])
            })
            .sum();
        // La cola de esta curva pesa: el kernel viejo pierde >10%.
        assert!(no_tail < 0.9 * reference, "no_tail={no_tail:e} ref={reference:e}");
        assert!(no_tail < with_tail && with_tail <= reference * 1.001);

        let def = crate::report::default_levels();
        let d = aal_from_curve(&f, &def, &power_curve(&def));
        assert!((d / reference - 1.0).abs() < 0.01, "default/ref = {}", d / reference);
    }

    #[test]
    fn aal_is_positive_and_finite() {
        let a = aal(
            &FragilitySet::uniform(FragilityModel::demo()),
            &demo_exposure(),
            &[0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0],
            0.1,
        );
        assert!(a.is_finite() && a > 0.0, "aal={a}");
    }
}
