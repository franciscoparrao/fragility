//! Curvas de fragilidad (lognormal) y razón de pérdida esperada.
//!
//! Reusa `asperity_core::stats::normal_cdf` (que a su vez vive en la cadena
//! sísmica) para la CDF lognormal.

use crate::exposure::Typology;
use asperity_core::stats::normal_cdf;
use tremor_core::gmpe::{Im, SaPeriod};

/// Modelo de fragilidad de una tipología: umbrales (θ, β) por estado de daño
/// alcanzado (Slight, Moderate, Extensive, Complete), razón de daño por estado
/// (None + los 4) y el **IM de demanda** en que la curva está calibrada. Este
/// último es clave: el modelo global de GEM calibra unas clases en PGA y otras
/// en SA(0.3s) (según el período fundamental de la tipología), y el motor DEBE
/// evaluar el peligro en ese IM para cada activo — evaluar todo en PGA
/// subestima la demanda de las clases SA(0.3s) ~2.3–2.5× (ver benchmark GEM,
/// sección F de `validation/README.md`). Curvas calibradas:
/// [`FragilitySet::gem_chile`]; [`FragilityModel::demo`] es ilustrativo.
#[derive(Debug, Clone)]
pub struct FragilityModel {
    /// (θ en unidades de `im`, β) por estado de daño, con θ crecientes.
    pub states: Vec<(f64, f64)>,
    /// Razón de daño (loss ratio) por estado: len = states.len() + 1.
    pub damage_ratios: Vec<f64>,
    /// IM de demanda en que están definidos `states` (el peligro se evalúa en
    /// este IM para los activos de la tipología).
    pub im: Im,
}

impl FragilityModel {
    /// Modelo demo ILUSTRATIVO (hormigón armado genérico, IM = PGA en g).
    pub fn demo() -> Self {
        Self {
            states: vec![(0.10, 0.6), (0.20, 0.6), (0.40, 0.6), (0.80, 0.6)],
            damage_ratios: vec![0.0, 0.02, 0.10, 0.50, 1.0],
            im: Im::Pga,
        }
    }

    /// Probabilidad de alcanzar o superar cada estado de daño dado el IM.
    pub fn prob_exceed(&self, im: f64) -> Vec<f64> {
        self.states
            .iter()
            .map(|&(th, b)| {
                if im <= 0.0 {
                    0.0
                } else {
                    normal_cdf((im / th).ln() / b)
                }
            })
            .collect()
    }

    /// Razón de pérdida esperada E[LR | IM] ∈ [0, 1].
    pub fn expected_loss_ratio(&self, im: f64) -> f64 {
        let pe = self.prob_exceed(im);
        self.loss_ratio_from_prob(&pe)
    }

    /// Razón de pérdida esperada cuando el IM es INCIERTO, lognormal con
    /// mediana ln `ln_im_median` y desviación total ln `sigma_ln` — la forma
    /// exacta de una GMPE. La convolución fragilidad Φ × IM lognormal tiene
    /// forma cerrada: P(DS≥k) = Φ((ln_med − ln θ_k) / √(β_k² + σ²)), así que
    /// no hace falta cuadratura. Con `sigma_ln = 0` coincide con
    /// [`expected_loss_ratio`](Self::expected_loss_ratio)`(exp(ln_im_median))`.
    pub fn expected_loss_ratio_lognormal(&self, ln_im_median: f64, sigma_ln: f64) -> f64 {
        let pe: Vec<f64> = self
            .states
            .iter()
            .map(|&(th, b)| normal_cdf((ln_im_median - th.ln()) / (b * b + sigma_ln * sigma_ln).sqrt()))
            .collect();
        self.loss_ratio_from_prob(&pe)
    }

    /// Combina P(DS≥k) por estado con las razones de daño (esperanza sobre la
    /// distribución de estados de daño).
    fn loss_ratio_from_prob(&self, pe: &[f64]) -> f64 {
        let n = pe.len();
        let mut lr = (1.0 - pe[0]) * self.damage_ratios[0]; // None
        for k in 0..n - 1 {
            lr += (pe[k] - pe[k + 1]) * self.damage_ratios[k + 1];
        }
        lr += pe[n - 1] * self.damage_ratios[n]; // Complete
        lr
    }
}

/// Fragilidad POR TIPOLOGÍA: un [`FragilityModel`] para cada
/// [`Typology`] del dataset de exposición. Las funciones de pérdida
/// ([`crate::loss`], [`crate::ep`], [`crate::report`]) buscan acá la curva de
/// cada activo.
#[derive(Debug, Clone)]
pub struct FragilitySet {
    models: [FragilityModel; Typology::ALL.len()],
}

impl FragilitySet {
    /// La misma fragilidad para toda tipología — reproduce el comportamiento
    /// pre-tipologías (útil para tests/validación con un solo modelo).
    pub fn uniform(model: FragilityModel) -> Self {
        Self { models: std::array::from_fn(|_| model.clone()) }
    }

    /// Fragilidad CALIBRADA por tipología desde el modelo global de GEM:
    /// Martins L. & Silva V. (2021) *Development of a fragility and
    /// vulnerability model for global seismic risk analyses*, Bull. Earthquake
    /// Eng. 19:6719–6745 — datos oficiales de los autores
    /// (github.com/lmartins88/global_fragility_vulnerability, CC BY-SA 4.0),
    /// sucesor del modelo SARA (Villar-Vega et al. 2017) para Sudamérica: la
    /// misma familia GEM que la zonación sísmica de `asperity`. IM = PGA (g).
    ///
    /// Parámetros (θ, β) ajustados por regresión probit sobre las curvas
    /// discretas oficiales y razones de daño despejadas por mínimos cuadrados
    /// de las curvas de vulnerabilidad oficiales — ajuste EXACTO (error 0.0000:
    /// las curvas GEM son lognormales puras y su modelo de consecuencia es
    /// [0.05, 0.20, 0.60, 1.00]); esta codificación es una reparametrización
    /// sin pérdida. Ver `validation/reference/fit_gem_fragility.py` (regenera
    /// este bloque) y `validation/data/gem_fragility/` (copia fuente + licencia).
    ///
    /// Mapeo tipología censal → clase GEM (taxonomía GEM v3), elección
    /// documentada para el stock chileno:
    /// - `rc` → `CR_LWAL-DUM_H2` (muro de hormigón, ductilidad media, 2 pisos
    ///   — el sistema residencial chileno de hormigón por excelencia),
    /// - `masonry` → `MCF_LWAL-DUL_H1` (albañilería CONFINADA 1 piso — la
    ///   albañilería chilena moderna es mayoritariamente confinada),
    /// - `timber` → `W_LFM-DUL_H1` (marco de madera liviano 1 piso),
    /// - `light` → `W-WWD_LWAL-DNO_H1` (ultra-liviana sin ductilidad —
    ///   tabique sin forro),
    /// - `adobe` → `MUR-ADO_LWAL-DNO_H1` (adobe sin refuerzo — match exacto),
    /// - `precarious` → `W-WWD_LWAL-DNO_H1` (no existe clase "materiales de
    ///   desecho" en GEM; se evaluó MUR no reforzada pero es MENOS frágil que
    ///   adobe — habría invertido el ordenamiento; el stock precario es 0.2%
    ///   de las viviendas, sin efecto de cartera),
    /// - `Generic` → la curva de `masonry` (la tipología MODAL de Chile,
    ///   46.5% del stock censal — mejor supuesto que una curva arbitraria
    ///   para activos sin tipología).
    ///
    /// Limitaciones documentadas: clase única por tipología (sin mezcla de
    /// alturas — el censo no da pisos por vivienda en manzana; `H1`/`H2`
    /// representan el stock residencial bajo dominante) y sin distinguir
    /// albañilería confinada de no reforzada (el censo no lo distingue).
    pub fn gem_chile() -> Self {
        let dr = vec![0.0, 0.05, 0.20, 0.60, 1.0];
        // El IM de calibración de cada clase GEM importa: 5 de las 6 usan
        // SA(0.3s) (su período fundamental), solo MCF usa PGA. Ver el header
        // de cada `vuln_*.csv` en `validation/data/gem_fragility/` y la
        // sección F2 de `validation/README.md`.
        let sa03 = Im::Sa(SaPeriod::T0_3);
        let m = |states: [(f64, f64); 4], im: Im| FragilityModel {
            states: states.to_vec(),
            damage_ratios: dr.clone(),
            im,
        };
        let rc = m([(0.6826, 0.632), (2.4088, 0.632), (3.8742, 0.632), (5.1620, 0.632)], sa03);
        let masonry = m([(0.5648, 0.370), (0.9409, 0.370), (1.2001, 0.370), (1.3999, 0.370)], Im::Pga);
        let timber = m([(0.6205, 0.430), (1.1282, 0.430), (1.6366, 0.430), (2.1123, 0.430)], sa03);
        let wwd = m([(0.2802, 0.554), (0.6792, 0.554), (0.9846, 0.554), (1.2375, 0.554)], sa03);
        let adobe = m([(0.2486, 0.584), (0.6208, 0.584), (0.9177, 0.584), (1.1684, 0.584)], sa03);
        let mut set = Self::uniform(masonry.clone());
        set.set(Typology::Rc, rc);
        set.set(Typology::Timber, timber);
        set.set(Typology::Light, wwd.clone());
        set.set(Typology::Adobe, adobe);
        set.set(Typology::Precarious, wwd);
        // Masonry y Generic quedan en la curva MCF (uniform de arriba).
        set
    }

    /// La curva de fragilidad de una tipología.
    pub fn model(&self, t: Typology) -> &FragilityModel {
        &self.models[t.index()]
    }

    /// Reemplaza la curva de una tipología (p. ej. al calibrar).
    pub fn set(&mut self, t: Typology, model: FragilityModel) {
        self.models[t.index()] = model;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn set_uniform_is_uniform_and_gem_chile_orders_typologies() {
        let u = FragilitySet::uniform(FragilityModel::demo());
        for t in Typology::ALL {
            assert_eq!(u.model(t).states, FragilityModel::demo().states);
        }
        // gem_chile: adobe es la tipología más vulnerable a todo IM; a IM
        // medio-alto (donde mandan las medianas θ) albañilería > hormigón.
        // OJO: a IM bajo el orden mas/rc se invierte legítimamente — la β
        // ancha del RC (0.632, mezcla de alturas/config) le da más cola
        // izquierda que la β angosta de la MCF (0.370); no exigirlo ahí.
        let s = FragilitySet::gem_chile();
        for im in [0.1, 0.3, 0.6, 1.0] {
            let rc = s.model(Typology::Rc).expected_loss_ratio(im);
            let mas = s.model(Typology::Masonry).expected_loss_ratio(im);
            let ado = s.model(Typology::Adobe).expected_loss_ratio(im);
            assert!(ado > mas && ado > rc, "im={im}: adobe={ado} masonry={mas} rc={rc}");
            if im >= 0.6 {
                assert!(mas > rc, "im={im}: masonry={mas} rc={rc}");
            }
        }
    }

    #[test]
    fn loss_ratio_increases_with_im() {
        let f = FragilityModel::demo();
        assert!(f.expected_loss_ratio(0.5) > f.expected_loss_ratio(0.05));
    }

    #[test]
    fn lognormal_with_zero_sigma_matches_deterministic() {
        let f = FragilityModel::demo();
        for im in [0.05, 0.2, 0.8] {
            let det = f.expected_loss_ratio(im);
            let ln0 = f.expected_loss_ratio_lognormal(im.ln(), 0.0);
            assert!((det - ln0).abs() < 1e-12, "im={im} det={det} ln0={ln0}");
        }
    }

    #[test]
    fn lognormal_sigma_smooths_but_preserves_bounds() {
        let f = FragilityModel::demo();
        for im in [0.05f64, 0.2, 0.8] {
            let lr = f.expected_loss_ratio_lognormal(im.ln(), 0.7);
            assert!((0.0..=1.0).contains(&lr), "lr={lr} im={im}");
        }
        // Con incertidumbre, un IM mediano muy bajo igual produce pérdida > 0
        // (la cola alta de la lognormal cruza los umbrales).
        assert!(f.expected_loss_ratio_lognormal(0.01f64.ln(), 0.7) > 0.0);
    }

    #[test]
    fn loss_ratio_bounded() {
        let f = FragilityModel::demo();
        for im in [0.0, 0.05, 0.2, 0.8, 3.0] {
            let lr = f.expected_loss_ratio(im);
            assert!((0.0..=1.0).contains(&lr), "lr={lr} im={im}");
        }
    }
}
