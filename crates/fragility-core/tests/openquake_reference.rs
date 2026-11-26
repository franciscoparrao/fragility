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
//!   La diferencia restante (~1%) es de discretización (fragility integra por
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
    // Observado: 0.9875 (0.9629 antes del fix de cola del 2026-11-20). Banda ±10%: cubre la diferencia de discretización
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
// vs30=600, niveles `report::default_levels()` (log 0.01..10 g, 61), dm=0.1 —
// dumpeada por `examples/gem_risk_side.rs`. Si cambia esa curva, la grilla o
// `gem_chile()`, regenerar. (Hasta 2026-11-20 la grilla era 0.05..2.0 g: ambos
// lados truncaban la cola igual y la paridad escondía el bug de cola.)
const GEM_RATES_PGA: [f64; 61] = [
    3.3952695843e-01, 3.0972087854e-01, 2.8191557021e-01, 2.5604393956e-01, 2.3203702182e-01,
    2.0982309667e-01, 1.8932712383e-01, 1.7047054311e-01, 1.5317144209e-01, 1.3734505392e-01,
    1.2290451820e-01, 1.0976182015e-01, 9.7828818303e-02, 8.7018278873e-02, 7.7244847794e-02,
    6.8425913312e-02, 6.0482329477e-02, 5.3338987091e-02, 4.6925233596e-02, 4.1175148790e-02,
    3.6027689465e-02, 3.1426714507e-02, 2.7320905243e-02, 2.3663593080e-02, 2.0412507765e-02,
    1.7529460912e-02, 1.4979980421e-02, 1.2732914650e-02, 1.0760024928e-02, 9.0355861118e-03,
    7.5360132344e-03, 6.2395307076e-03, 5.1258955044e-03, 4.1761809959e-03, 3.3726234255e-03,
    2.6985274270e-03, 2.1382226510e-03, 1.6770605314e-03, 1.3014376985e-03, 9.9883290466e-04,
    7.5784470278e-04, 5.6821919010e-04, 4.2085993891e-04, 3.0781539567e-04, 2.2224216752e-04,
    1.5834540157e-04, 1.1129965983e-04, 7.7155165006e-05, 5.2735011072e-05, 3.5528961659e-05,
    2.3588930888e-05, 1.5430327267e-05, 9.9423218536e-06, 6.3089417461e-06, 3.9418196982e-06,
    2.4245386122e-06, 1.4678407483e-06, 8.7453296970e-07, 5.1269027543e-07, 2.9570176675e-07,
    1.6777020609e-07,
];
/// AAL por unidad de valor de `scientific.classical` con la vulnerabilidad GEM
/// de cada clase (rc, masonry, timber, light, adobe) sobre `GEM_RATES_PGA`.
const OQ_GEM_AAL: [(Typology, f64); 5] = [
    (Typology::Rc, 2.450932e-04),
    (Typology::Masonry, 8.090467e-04),
    (Typology::Timber, 5.027981e-04),
    (Typology::Light, 1.992133e-03),
    (Typology::Adobe, 2.406447e-03),
];

#[test]
fn gem_risk_matches_openquake_classical() {
    let levels = fragility_core::report::default_levels();
    let frags = FragilitySet::gem_chile();
    for (typ, oq_aal) in OQ_GEM_AAL {
        let aal = loss::aal_from_curve(frags.model(typ), &levels, &GEM_RATES_PGA);
        let ratio = aal / oq_aal;
        // Observado 1.0009–1.0063 (grilla 0.01..10 g; con 0.05..2.0 g era 1.0003–1.0013): la reparametrización GEM es exacta y la
        // integral coincide con classical_risk. Banda ±2% (un error de modelo
        // — p. ej. razones de daño mal despejadas — la rompería de sobra).
        assert!(
            (0.98..=1.02).contains(&ratio),
            "{typ:?}: aal={aal:.6e} OQ={oq_aal:.6e} ratio={ratio:.4}"
        );
    }
}

// --- Peligro SA(0.3s) de asperity vs OpenQuake hazardlib (sección H) -----
// `validation/openquake_sa03_hazard_parity.py` (2026-11-26, openquake-engine
// 3.25.1): curva TOTAL de hazardlib (mismas fuentes `ssm_chile.xml`, mismas
// GMPEs, truncation_level=99) en Valparaíso (-71.62, -33.03, vs30=600),
// grilla log 0.01..10 g de 31 niveles, dm=0.1. Se hornea la curva de OQ y se
// compara con la curva VIVA de asperity: atrapa una regresión del peligro
// SA(0.3s) de asperity y su efecto en el AAL de las 5 clases GEM.
// OQ guarda las PoE en float32: bajo ~1e-6/año sus tasas son múltiplos de
// 2^-24 (las dos últimas de PGA lo muestran), así que esos niveles no se
// comparan.
const OQ_VALPO_PGA: [f64; 31] = [
    3.219394e-01, 2.660487e-01, 2.182757e-01, 1.779063e-01, 1.441462e-01,
    1.161571e-01, 9.310193e-02, 7.419305e-02, 5.872245e-02, 4.608219e-02,
    3.576954e-02, 2.738213e-02, 2.060089e-02, 1.517619e-02, 1.090307e-02,
    7.608432e-03, 5.136355e-03, 3.341641e-03, 2.086792e-03, 1.246563e-03,
    7.100052e-04, 3.843404e-04, 1.971310e-04, 9.561023e-05, 4.369113e-05,
    1.877564e-05, 7.510213e-06, 2.801422e-06, 9.536748e-07, 3.576279e-07,
    5.960465e-08,
];
const OQ_VALPO_SA03: [f64; 31] = [
    4.303213e-01, 3.649567e-01, 3.073516e-01, 2.570696e-01, 2.136058e-01,
    1.764103e-01, 1.448935e-01, 1.184277e-01, 9.636185e-02, 7.804178e-02,
    6.285394e-02, 5.025255e-02, 3.978973e-02, 3.111112e-02, 2.394593e-02,
    1.808616e-02, 1.336082e-02, 9.622784e-03, 6.734365e-03, 4.564681e-03,
    2.985222e-03, 1.877626e-03, 1.131141e-03, 6.504336e-04, 3.563193e-04,
    1.850297e-04, 9.078196e-05, 4.220097e-05, 1.841800e-05, 7.629424e-06,
    2.801422e-06,
];

#[test]
fn sa03_hazard_and_aal_match_openquake_valparaiso() {
    use asperity_core::chile::chile_hazard_curve_batch;
    use tremor_core::gmpe::{Im, SaPeriod};
    let levels: Vec<f64> = (0..31).map(|i| (0.01_f64.ln() + 1000_f64.ln() * f64::from(i) / 30.0).exp()).collect();
    let site = [(-71.62, -33.03, 600.0)];
    let asp_pga = chile_hazard_curve_batch(&site, Im::Pga, &levels, 0.1).pop().unwrap();
    let asp_sa = chile_hazard_curve_batch(&site, Im::Sa(SaPeriod::T0_3), &levels, 0.1).pop().unwrap();

    // Curva SA(0.3s): observado OQ/asperity 0.92–1.07 donde λ_OQ > 1e-5.
    for (i, (&a, &o)) in asp_sa.iter().zip(&OQ_VALPO_SA03).enumerate() {
        if o > 1e-5 {
            let r = o / a;
            assert!((0.85..=1.15).contains(&r), "SA(0.3) {:.3} g: asp={a:.3e} OQ={o:.3e} r={r:.3}", levels[i]);
        }
    }
    // AAL por unidad de valor en el IM nativo de cada clase: observado
    // asperity/OQ 0.946–0.953 (SA) y 1.044 (masonry, PGA). Banda ±10%.
    let frags = FragilitySet::gem_chile();
    for t in [Typology::Rc, Typology::Masonry, Typology::Timber, Typology::Light, Typology::Adobe] {
        let m = frags.model(t);
        let (asp, oq) = if m.im == Im::Pga { (&asp_pga, &OQ_VALPO_PGA) } else { (&asp_sa, &OQ_VALPO_SA03) };
        let r = loss::aal_from_curve(m, &levels, asp) / loss::aal_from_curve(m, &levels, oq);
        assert!((0.90..=1.10).contains(&r), "{t:?}: AAL asperity/OQ = {r:.3}");
    }
}
