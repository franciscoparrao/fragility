//! Lado fragility de la validación de correlación espacial intra-evento (ver
//! `validation/openquake_spatial_correlation_parity.py`).
//!
//! Emite, como JSON, la cola de pérdida de OCURRENCIA (cuantil del máximo
//! evento anual) a varios períodos de retorno para dos carteras — COMPACTA
//! (dentro del rango de correlación JB) y DISPERSA (mucho mayor) — calculada
//! con la maquinaria nativa de [`fragility_core::corr`] en DOS modos sobre la
//! MISMA cartera, mismo seed y misma maquinaria:
//!   - `corr`  = correlación de Jayaram-Baker (el modelo `Correlated`),
//!   - `indep` = correlación identidad (control exacto, intra independiente).
//!
//! El caso es una FUENTE PUNTUAL + BSSA14 strike-slip (idéntico a
//! `measure_spatial_correlation.py` y a la validación event-based): con un
//! punto el peligro es idéntico en ambos lados por construcción, así que lo
//! único que la referencia mide es la aproximación de correlación. Python
//! recomputa `corr`/`indep` con su propio Monte Carlo (Cholesky JB de
//! scipy) y compara la razón corr/indep de cada lado — el contraste cancela
//! diferencias de modelo/discretización y aísla el efecto de correlación.

use asperity_core::recurrence::GutenbergRichter;
use asperity_core::source::{PointSource, Source};
use fragility_core::corr::{year_loss_table, SpatialCorrelation};
use fragility_core::{Asset, FragilityModel, FragilitySet, Typology};
use tremor_core::gmpe::bssa14::Bssa14;
use tremor_core::FaultMechanism;

const VS30: f64 = 600.0;
const DM: f64 = 0.1;
const N: usize = 100;
const YEARS: usize = 400_000;
const SEED: u64 = 20_260_721;
const RP: [f64; 5] = [50.0, 100.0, 200.0, 500.0, 1000.0];

fn jf(x: f64) -> String {
    format!("{x}")
}

/// Grilla cuadrada de N activos de lado `extent_deg` (réplica de
/// `grid_portfolio` de la referencia).
fn grid_portfolio(extent_deg: f64) -> Vec<Asset> {
    let side = (N as f64).sqrt().ceil() as usize;
    let step = extent_deg / (side.saturating_sub(1).max(1)) as f64;
    let mut pts = Vec::new();
    'outer: for i in 0..side {
        for j in 0..side {
            if pts.len() == N {
                break 'outer;
            }
            let lon = -70.5 + step * (i as f64 - side as f64 / 2.0);
            let lat = -33.0 + step * (j as f64 - side as f64 / 2.0);
            pts.push(Asset::with_site(lon, lat, 100_000.0, Typology::Generic, VS30));
        }
    }
    pts
}

/// Cuantil empírico superior en p = 1 − exp(−1/T) (misma convención que
/// `report::aep_quantile` y `q()` de la referencia).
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

fn portfolio_json(name: &str, extent_deg: f64) -> String {
    let src = PointSource {
        lon: -71.0,
        lat: -33.0,
        depth: 20.0,
        gr: GutenbergRichter { a: 4.0, b: 1.0, m_min: 5.0, m_max: 7.5 },
    };
    let refs: [&dyn Source; 1] = [&src];
    let gmpe = Bssa14 { mech: FaultMechanism::StrikeSlip };
    let frags = FragilitySet::uniform(FragilityModel::demo());
    let assets = grid_portfolio(extent_deg);

    let jb = SpatialCorrelation::jayaram_baker(&assets);
    let id = SpatialCorrelation::independent(assets.len());
    let ylt_corr = year_loss_table(&gmpe, &refs, &frags, &assets, DM, YEARS, SEED, &jb);
    let ylt_indep = year_loss_table(&gmpe, &refs, &frags, &assets, DM, YEARS, SEED, &id);

    let max_corr: Vec<f64> = ylt_corr.iter().map(|&(_, m)| m).collect();
    let max_indep: Vec<f64> = ylt_indep.iter().map(|&(_, m)| m).collect();
    let aal: f64 = ylt_corr.iter().map(|&(a, _)| a).sum::<f64>() / YEARS as f64;

    // Extensión horizontal de la cartera (km), para la etiqueta.
    let span = assets
        .iter()
        .map(|a| {
            let lat_m = 0.5f64 * (a.lat + assets[0].lat).to_radians();
            let dx = (a.lon - assets[0].lon) * lat_m.cos() * 111.32;
            let dy = (a.lat - assets[0].lat) * 111.32;
            (dx * dx + dy * dy).sqrt()
        })
        .fold(0.0f64, f64::max);

    let sites: Vec<String> = assets
        .iter()
        .map(|a| format!("[{}, {}]", jf(a.lon), jf(a.lat)))
        .collect();
    let rows: Vec<String> = RP
        .iter()
        .map(|&t| {
            let qc = quantile_at_rp(max_corr.clone(), t);
            let qi = quantile_at_rp(max_indep.clone(), t);
            format!("{{\"rp\": {}, \"corr\": {}, \"indep\": {}}}", jf(t), jf(qc), jf(qi))
        })
        .collect();

    format!(
        "{{\"name\": \"{}\", \"span_km\": {}, \"n\": {}, \"aal\": {}, \"sites\": [{}], \"rp_table\": [{}]}}",
        name,
        jf(span),
        assets.len(),
        jf(aal),
        sites.join(", "),
        rows.join(", ")
    )
}

fn main() {
    let compact = portfolio_json("COMPACTA", 0.04);
    let disperse = portfolio_json("DISPERSA", 0.55);
    println!("{{");
    println!("  \"gmpe\": \"BooreEtAl2014 rake=0 (= Bssa14 StrikeSlip)\",");
    println!("  \"source\": {{\"lon\": -71.0, \"lat\": -33.0, \"depth_km\": 20.0, \"a\": 4.0, \"b\": 1.0, \"m_min\": 5.0, \"m_max\": 7.5}},");
    println!("  \"dm\": {}, \"vs30\": {}, \"years\": {}, \"seed\": {},", jf(DM), jf(VS30), YEARS, SEED);
    println!("  \"jb_range_km\": 8.5,");
    println!("  \"fragility\": {{\"states\": [[0.1, 0.6], [0.2, 0.6], [0.4, 0.6], [0.8, 0.6]], \"damage_ratios\": [0.0, 0.02, 0.1, 0.5, 1.0]}},");
    println!("  \"portfolios\": [\n    {compact},\n    {disperse}\n  ]");
    println!("}}");
}
