//! Lado fragility de la paridad contra OpenQuake risklib — imprime JSON con:
//! - pérdida de escenario por activo con BSSA14 **strike-slip** (rake=0, el
//!   único mecanismo alcanzable en OQ vía rake para el caso demo; el
//!   `Unspecified` de `scenario_loss` difiere solo en el término e0/e1 de
//!   BSSA14, ínfimo para PGA y verificado aparte en tremor), replicando el
//!   pipeline exacto de `loss::scenario_loss` (median_field → fragilidad).
//! - AAL por unidad de valor sobre la curva de peligro FIJA compartida con
//!   `validation/openquake_risk_parity.py` (misma curva en ambos lados).
//!
//! Las constantes (evento, activos, curva fija) deben mantenerse en sync con
//! `validation/openquake_risk_parity.py` y `tests/openquake_reference.rs`.

use fragility_core::{loss, Asset, Exposure, FragilityModel, FragilitySet};
use tremor_core::gmpe::bssa14::Bssa14;
use tremor_core::{shakemap, Event, FaultMechanism, Site};

const NOMINAL_VS30: f64 = 600.0;
const FIXED_LEVELS: [f64; 7] = [0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0];
const FIXED_RATES: [f64; 7] = [0.135, 0.0563, 0.0169, 0.00713, 0.00194, 0.000634, 0.000252];

fn main() {
    let frag = FragilityModel::demo();
    let frags = FragilitySet::uniform(frag.clone());
    let event = Event::new(-71.6, -33.05, 20.0, 7.0);
    let expo = Exposure::new(vec![
        Asset::new(-71.6, -33.0, 100_000.0),
        Asset::new(-71.7, -33.1, 250_000.0),
        Asset::new(-70.65, -33.45, 500_000.0),
    ]);

    // Pipeline de scenario_loss pero con mecanismo SS explícito.
    let sites: Vec<Site> =
        expo.assets.iter().map(|a| Site::new(a.lon, a.lat, NOMINAL_VS30)).collect();
    let gmpe = Bssa14 { mech: FaultMechanism::StrikeSlip };
    let field = shakemap::median_field(&gmpe, &event, &sites);
    let losses_ss: Vec<f64> = expo
        .assets
        .iter()
        .zip(&field)
        .map(|(a, r)| a.value * frag.expected_loss_ratio(r.pga_g))
        .collect();
    let pgas: Vec<f64> = field.iter().map(|r| r.pga_g).collect();

    // scenario_loss real (mecanismo Unspecified) como referencia adicional.
    let (total_unspec, _) = loss::scenario_loss(&frags, &event, &expo);

    let aal_per_value = loss::aal_from_curve(&frag, &FIXED_LEVELS, &FIXED_RATES);

    println!("{{");
    println!("  \"pga_g_ss\": {pgas:?},");
    println!("  \"scenario_losses_ss\": {losses_ss:?},");
    println!("  \"scenario_total_unspecified\": {total_unspec},");
    println!("  \"aal_per_value_fixed_curve\": {aal_per_value}");
    println!("}}");
}
