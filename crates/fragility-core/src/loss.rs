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
pub fn aal_from_curve(frag: &FragilityModel, levels: &[f64], rates: &[f64]) -> f64 {
    let mut total = 0.0;
    for i in 0..levels.len().saturating_sub(1) {
        let im_mid = 0.5 * (levels[i] + levels[i + 1]);
        let dlambda = (rates[i] - rates[i + 1]).max(0.0);
        total += frag.expected_loss_ratio(im_mid) * dlambda;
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
