//! Paridad de la capa de RIESGO contra OpenQuake risklib/hazardlib 3.25.1.
//!
//! Los valores de referencia se generaron con
//! `validation/openquake_risk_parity.py` (2026-07-17, openquake-engine
//! 3.25.1) — ver `validation/README.md` para la metodología y cómo
//! regenerarlos. Si se cambian el evento/exposición/fragilidad demo o la
//! curva fija, hay que regenerar la referencia con el script.
//!
//! Qué valida cada test (la capa de PELIGRO se valida en asperity/tremor):
//! - `scenario_pipeline_matches_openquake`: distancia → BSSA14 (SS) →
//!   fragilidad → pérdida por activo, contra hazardlib+risklib. La paridad es
//!   esencialmente exacta (~1e-5 relativo): mismo modelo, misma matemática.
//! - `scenario_loss_unspecified_close_to_ss`: `scenario_loss` real usa
//!   mecanismo `Unspecified` (no alcanzable vía rake en OQ, mismo hallazgo
//!   que la paridad de GMPEs de tremor) — tripwire de que se mantiene pegado
//!   al caso SS validado (difieren solo en el término e0/e1 de BSSA14).
//! - `aal_from_curve_matches_classical_damage`: la integral de AAL sobre una
//!   curva de peligro FIJA contra `scientific.classical_damage` — aislada de
//!   la brecha de peligro asperity↔OQ (documentada en asperity/validation).
//!   La diferencia restante (~4%) es de discretización (fragility integra por
//!   punto medio en los bines de la curva; OQ re-muestrea la curva a su
//!   propia grilla), no de modelo.

use fragility_core::{loss, Asset, Exposure, FragilityModel, FragilitySet, Typology};
use tremor_core::gmpe::bssa14::Bssa14;
use tremor_core::{shakemap, Event, FaultMechanism, Site};

const NOMINAL_VS30: f64 = 600.0;

fn demo_event() -> Event {
    Event::new(-71.6, -33.05, 20.0, 7.0)
}

fn demo_exposure() -> Exposure {
    Exposure::new(vec![
        Asset::new(-71.6, -33.0, 100_000.0),
        Asset::new(-71.7, -33.1, 250_000.0),
        Asset::new(-70.65, -33.45, 500_000.0),
    ])
}

/// Referencia OQ (hazardlib BooreEtAl2014 rake=0 + risklib
/// FragilityFunctionContinuous equivalente): PGA mediana y pérdida por activo.
const OQ_SCENARIO_PGA_G: [f64; 3] = [0.372555, 0.260716, 0.032453];
const OQ_SCENARIO_LOSS: [f64; 3] = [31955.39, 45773.25, 355.16];

#[test]
fn scenario_pipeline_matches_openquake() {
    let frag = FragilityModel::demo();
    let expo = demo_exposure();
    let sites: Vec<Site> =
        expo.assets.iter().map(|a| Site::new(a.lon, a.lat, NOMINAL_VS30)).collect();
    let gmpe = Bssa14 { mech: FaultMechanism::StrikeSlip };
    let field = shakemap::median_field(&gmpe, &demo_event(), &sites);

    for (i, (a, r)) in expo.assets.iter().zip(&field).enumerate() {
        let pga_rel = (r.pga_g - OQ_SCENARIO_PGA_G[i]).abs() / OQ_SCENARIO_PGA_G[i];
        assert!(pga_rel < 1e-4, "activo {i}: PGA={} OQ={} rel={pga_rel:.2e}", r.pga_g, OQ_SCENARIO_PGA_G[i]);
        let l = a.value * frag.expected_loss_ratio(r.pga_g);
        let loss_rel = (l - OQ_SCENARIO_LOSS[i]).abs() / OQ_SCENARIO_LOSS[i];
        assert!(loss_rel < 1e-3, "activo {i}: pérdida={l:.2} OQ={} rel={loss_rel:.2e}", OQ_SCENARIO_LOSS[i]);
    }
}

#[test]
fn scenario_loss_unspecified_close_to_ss() {
    // scenario_loss usa Bssa14::default() (Unspecified). Referencia: total SS
    // validado contra OQ. El ratio U/SS observado es 0.9408 (solo el término
    // de mecanismo e0 vs e1 de BSSA14 a M7); banda de tripwire alrededor.
    let (total_u, _) = loss::scenario_loss(
        &FragilitySet::uniform(FragilityModel::demo()),
        &demo_event(),
        &demo_exposure(),
    );
    let total_ss: f64 = OQ_SCENARIO_LOSS.iter().sum();
    let ratio = total_u / total_ss;
    assert!(
        (0.85..=1.05).contains(&ratio),
        "U/SS fuera de banda: total_u={total_u:.1} total_ss={total_ss:.1} ratio={ratio:.4}"
    );
}

/// Curva de peligro FIJA compartida con el script de paridad (misma curva en
/// ambos lados — aísla la capa de riesgo de la brecha de peligro).
const FIXED_LEVELS: [f64; 7] = [0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0];
const FIXED_RATES: [f64; 7] = [0.135, 0.0563, 0.0169, 0.00713, 0.00194, 0.000634, 0.000252];
/// `scientific.classical_damage(investigation_time=1)` × razones de daño.
const OQ_AAL_PER_VALUE: f64 = 0.008174137876176825;

#[test]
fn aal_from_curve_matches_classical_damage() {
    let aal = loss::aal_from_curve(&FragilityModel::demo(), &FIXED_LEVELS, &FIXED_RATES);
    let ratio = aal / OQ_AAL_PER_VALUE;
    // Observado: 0.9629. Banda ±10%: cubre la diferencia de discretización
    // sin dejar pasar un error de modelo (un factor 2 la rompería de sobra).
    assert!(
        (0.90..=1.10).contains(&ratio),
        "aal={aal:.6e} OQ={OQ_AAL_PER_VALUE:.6e} ratio={ratio:.4}"
    );
}

// --- Benchmark GEM de riesgo (classical_risk por tipología) --------------
// `validation/openquake_gem_risk_parity.py` (sección F del README): la
// vulnerabilidad GEM PUBLICADA de cada clase chilena (Martins & Silva 2021)
// → `scientific.classical` de OpenQuake sobre una curva de peligro PGA fija de
// la zonación real de Chile; su `average_loss` (AAL por unidad de valor) se
// hornea acá y se compara con `loss::aal_from_curve` sobre `gem_chile()`.
// Valida la reparametrización (θ,β,dr) + la integral de AAL contra el kernel
// classical_risk de OpenQuake con los datos oficiales de GEM (la etiqueta de
// IMT se cancela: ambos lados usan la misma clase sobre el mismo eje numérico).
//
// Curva de peligro PGA fija: zonación real de Chile en (-71.62, -33.03),
// vs30=600, niveles 0.05..2.0 g por 0.05, dm=0.1 — dumpeada por
// `examples/gem_risk_side.rs`. Si cambia esa curva o `gem_chile()`, regenerar.
const GEM_RATES_PGA: [f64; 40] = [
    7.7436272806e-02, 3.6027689465e-02, 2.1918921552e-02, 1.4930741947e-02, 1.0836231763e-02,
    8.1957021839e-03, 6.3834027933e-03, 5.0836553082e-03, 4.1203419744e-03, 3.3878151204e-03,
    2.8191337056e-03, 2.3700264723e-03, 2.0101885325e-03, 1.7182785405e-03, 1.4789055712e-03,
    1.2807426129e-03, 1.1153061792e-03, 9.7614445992e-04, 8.5828402829e-04, 7.5784470278e-04,
    6.7176641083e-04, 5.9761224198e-04, 5.3342431123e-04, 4.7761684861e-04, 4.2889593080e-04,
    3.8619854447e-04, 3.4864585384e-04, 3.1550702554e-04, 2.8617098383e-04, 2.6012418077e-04,
    2.3693297053e-04, 2.1622953710e-04, 1.9770058634e-04, 1.8107820415e-04, 1.6613242369e-04,
    1.5266514972e-04, 1.4050516711e-04, 1.2950402052e-04, 1.1953259765e-04, 1.1047828399e-04,
];
/// AAL por unidad de valor de `scientific.classical` con la vulnerabilidad GEM
/// de cada clase (rc, masonry, timber, light, adobe) sobre `GEM_RATES_PGA`.
const OQ_GEM_AAL: [(Typology, f64); 5] = [
    (Typology::Rc, 2.105766e-04),
    (Typology::Masonry, 6.995149e-04),
    (Typology::Timber, 4.126922e-04),
    (Typology::Light, 1.899338e-03),
    (Typology::Adobe, 2.321970e-03),
];

#[test]
fn gem_risk_matches_openquake_classical() {
    let levels: Vec<f64> = (1..=40).map(|i| 0.05 * f64::from(i)).collect();
    let frags = FragilitySet::gem_chile();
    for (typ, oq_aal) in OQ_GEM_AAL {
        let aal = loss::aal_from_curve(frags.model(typ), &levels, &GEM_RATES_PGA);
        let ratio = aal / oq_aal;
        // Observado 1.0003–1.0013: la reparametrización GEM es exacta y la
        // integral coincide con classical_risk. Banda ±2% (un error de modelo
        // — p. ej. razones de daño mal despejadas — la rompería de sobra).
        assert!(
            (0.98..=1.02).contains(&ratio),
            "{typ:?}: aal={aal:.6e} OQ={oq_aal:.6e} ratio={ratio:.4}"
        );
    }
}
