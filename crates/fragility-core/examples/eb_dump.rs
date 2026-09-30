//! Lado fragility de la validación event-based (ver
//! `validation/openquake_event_based_parity.py`).
//!
//! Emite, como JSON, la especificación de un caso CONTROLADO y la Event Loss
//! Table que fragility construye sobre él, para varios tamaños de cartera.
//!
//! El caso es una FUENTE PUNTUAL + una GMPE (BSSA14 strike-slip): así el
//! peligro es idéntico en ambos lados por construcción (no hay zonación de
//! Chile, ni brecha de peligro de asperity, ni variabilidad de ubicación de
//! ruptura — un punto tiene una sola ubicación). Lo único que queda por
//! validar es la aproximación de fragility en la ELT: cuadratura de
//! Gauss-Hermite del término inter-evento + promediado por ley de grandes
//! números del intra-evento. El Monte Carlo de Python muestrea ambos términos
//! sin aproximar, sobre la MISMA GMPE de hazardlib (BooreEtAl2014 = BSSA14 a
//! 1e-8), y debe converger a fragility a medida que crece la cartera.
//!
//! Se dumpea la ELT completa (no las curvas EP ya invertidas): Python invierte
//! la ELT de fragility y su propio Monte Carlo con EL MISMO código, aislando
//! la construcción de la ELT (lo que se valida) de la inversión EP (ya
//! testeada en `report.rs`).

use asperity_core::recurrence::GutenbergRichter;
use asperity_core::source::{PointSource, Source};
use fragility_core::ep::{event_loss_table, EventLossMode};
use fragility_core::{Asset, Exposure, FragilityModel, FragilitySet, Typology};
use tremor_core::gmpe::bssa14::Bssa14;
use tremor_core::FaultMechanism;

const VS30: f64 = 600.0;
const DM: f64 = 0.1;

fn jf(x: f64) -> String {
    format!("{x}")
}

fn main() {
    // Fuente puntual con G-R moderada: total_rate = 10^(a - b·m_min) = 0.1/año
    // (eventos frecuentes → el Monte Carlo converge sin años absurdos).
    let src = PointSource {
        lon: -71.0,
        lat: -33.0,
        depth: 20.0,
        gr: GutenbergRichter { a: 4.0, b: 1.0, m_min: 5.0, m_max: 7.5 },
    };
    let gmpe = Bssa14 { mech: FaultMechanism::StrikeSlip };
    let frag = FragilityModel::demo();
    let frags = FragilitySet::uniform(frag.clone());

    // Carteras de tamaño creciente sobre una grilla compacta ~50 km al este de
    // la fuente (mismo valor por activo). El intra-evento se trata
    // independiente por activo (modelo de fragility) → su varianza agregada se
    // promedia al crecer N: es justo lo que testea la convergencia.
    let sizes = [1usize, 10, 50, 200];
    let mut portfolios = Vec::new();
    for &n in &sizes {
        // grilla cuadrada aproximada centrada en (-70.5, -33.0).
        let side = (n as f64).sqrt().ceil() as usize;
        let mut assets = Vec::new();
        'outer: for i in 0..side {
            for j in 0..side {
                if assets.len() == n {
                    break 'outer;
                }
                let lon = -70.5 + 0.03 * (i as f64 - side as f64 / 2.0);
                let lat = -33.0 + 0.03 * (j as f64 - side as f64 / 2.0);
                assets.push(Asset::with_site(lon, lat, 100_000.0, Typology::Generic, VS30));
            }
        }
        let expo = Exposure::new(assets);

        // Distancia que fragility usa por activo (fuente puntual → un solo par).
        let mut sites_json = Vec::new();
        for a in &expo.assets {
            let mut dist = 0.0;
            src.for_each_distance(a.lon, a.lat, 6.0, &mut |_w, r| dist = r);
            sites_json.push(format!(
                "{{\"lon\": {}, \"lat\": {}, \"vs30\": {}, \"value\": {}, \"dist_km\": {}}}",
                jf(a.lon), jf(a.lat), jf(a.vs30), jf(a.value), jf(dist)
            ));
        }

        let src_refs: [&dyn Source; 1] = [&src];
        let elt_inter = event_loss_table(&gmpe, &src_refs, &frags, &expo, DM, EventLossMode::InterEvent);
        let elt_mean = event_loss_table(&gmpe, &src_refs, &frags, &expo, DM, EventLossMode::Mean);

        let elt_json = |elt: &fragility_core::EventLossTable| {
            elt.events.iter().map(|e| format!("[{}, {}]", jf(e.rate), jf(e.loss))).collect::<Vec<_>>().join(", ")
        };

        portfolios.push(format!(
            "{{\"n\": {}, \"total_value\": {}, \"sites\": [{}], \"aal_mean\": {}, \"aal_inter\": {}, \"elt_inter\": [{}], \"elt_mean\": [{}]}}",
            n,
            jf(expo.total_value()),
            sites_json.join(", "),
            jf(elt_mean.aal()),
            jf(elt_inter.aal()),
            elt_json(&elt_inter),
            elt_json(&elt_mean),
        ));
    }

    // Bines de magnitud (M, tasa) — la G-R que ambos lados comparten.
    let bins = src.gr().bin_rates(DM);
    let bins_json = bins.iter().map(|&(m, r)| format!("[{}, {}]", jf(m), jf(r))).collect::<Vec<_>>().join(", ");

    let states = frag.states.iter().map(|&(t, b)| format!("[{}, {}]", jf(t), jf(b))).collect::<Vec<_>>().join(", ");
    let drs = frag.damage_ratios.iter().map(|&x| jf(x)).collect::<Vec<_>>().join(", ");

    println!("{{");
    println!("  \"gmpe\": \"BooreEtAl2014 rake=0 (= Bssa14 StrikeSlip)\",");
    println!("  \"source\": {{\"lon\": {}, \"lat\": {}, \"depth_km\": {}, \"a\": {}, \"b\": {}, \"m_min\": {}, \"m_max\": {}}},",
        jf(src.lon), jf(src.lat), jf(src.depth), jf(src.gr.a), jf(src.gr.b), jf(src.gr.m_min), jf(src.gr.m_max));
    println!("  \"dm\": {},", jf(DM));
    println!("  \"fragility\": {{\"states\": [{}], \"damage_ratios\": [{}]}},", states, drs);
    println!("  \"mag_bins\": [{}],", bins_json);
    println!("  \"portfolios\": [\n    {}\n  ]", portfolios.join(",\n    "));
    println!("}}");
}
