//! Lado Rust de la sección H de `validation/README.md`: peligro de la
//! zonación de Chile de `asperity` en PGA y SA(0.3s), por componente, para
//! compararlo con OpenQuake hazardlib (`validation/openquake_sa03_hazard_parity.py`).
//!
//! Emite JSON con:
//! - `levels` (g): log 0.01–10 g, 31 niveles (10 por década) — llega a la
//!   cola que pesa en el AAL de las clases SA(0.3s) (ver F3);
//! - por sitio, IM y componente (`crustal`, `interface`, `intraslab`) la tasa
//!   anual de excedencia, armada con los mismos grupos de fuente y GMPE que
//!   `asperity_core::chile::chile_hazard_curve_batch` (y verificada contra
//!   ella: el total debe coincidir con esa función);
//! - por tipología GEM: su IM nativo y la ELR en los puntos medios y en el
//!   último nivel, para que Python integre el AAL EXACTAMENTE como
//!   `loss::aal_from_curve` sobre ambas curvas (asperity y OQ).

use asperity_core::chile;
use asperity_core::hazard::{hazard_curve, sum_curves};
use asperity_core::source::Source;
use fragility_core::exposure::Typology;
use fragility_core::fragility::FragilitySet;
use tremor_core::gmpe::bssa14::Bssa14;
use tremor_core::gmpe::montalva17::Montalva17;
use tremor_core::gmpe::{FaultMechanism, Im, SaPeriod};

const DM: f64 = 0.1;

/// (nombre, lon, lat, vs30). Santiago = sitio de la paridad PGA de asperity
/// (chequeo del harness); Valparaíso = sitio de F (piloto).
const SITES: [(&str, f64, f64, f64); 2] =
    [("santiago", -70.65, -33.45, 500.0), ("valparaiso", -71.62, -33.03, 600.0)];

fn jl(v: &[f64]) -> String {
    format!("[{}]", v.iter().map(|x| format!("{x:e}")).collect::<Vec<_>>().join(", "))
}

fn components(site: (f64, f64, f64), im: Im, levels: &[f64]) -> [Vec<f64>; 3] {
    let faults = chile::crustal_faults();
    let mechs = chile::crustal_mechanisms();
    let mut crustal = Vec::new();
    for mech in [FaultMechanism::StrikeSlip, FaultMechanism::Reverse, FaultMechanism::Normal] {
        let g: Vec<&dyn Source> =
            faults.iter().zip(&mechs).filter(|(_, &m)| m == mech).map(|(f, _)| f as &dyn Source).collect();
        if !g.is_empty() {
            crustal.push(hazard_curve(&Bssa14 { mech }, &g, site, im, levels, DM));
        }
    }
    let iz = chile::interface_zones();
    let irefs: Vec<&dyn Source> = iz.iter().map(|z| z as &dyn Source).collect();
    let interface = hazard_curve(&Montalva17::interface(), &irefs, site, im, levels, DM);
    let mut slab = Vec::new();
    for (z, d) in chile::intraslab_zones().iter().zip(chile::intraslab_depths_km()) {
        let r: [&dyn Source; 1] = [z as &dyn Source];
        slab.push(hazard_curve(&Montalva17::intraslab(d), &r, site, im, levels, DM));
    }
    [sum_curves(&crustal), interface, sum_curves(&slab)]
}

fn main() {
    let (lo, hi, n) = (0.01_f64, 10.0_f64, 31);
    let levels: Vec<f64> =
        (0..n).map(|i| (lo.ln() + (hi / lo).ln() * f64::from(i) / f64::from(n - 1)).exp()).collect();
    let ims = [("PGA", Im::Pga), ("SA(0.3)", Im::Sa(SaPeriod::T0_3))];

    let mut site_rows = Vec::new();
    for (name, lon, lat, vs30) in SITES {
        let site = (lon, lat, vs30);
        let mut im_rows = Vec::new();
        for (iname, im) in ims {
            let [c, i, s] = components(site, im, &levels);
            let total = sum_curves(&[c.clone(), i.clone(), s.clone()]);
            let reference = chile::chile_hazard_curve_batch(&[site], im, &levels, DM).pop().unwrap();
            let maxrel = total
                .iter()
                .zip(&reference)
                .map(|(a, b)| if *b > 0.0 { (a / b - 1.0).abs() } else { 0.0 })
                .fold(0.0, f64::max);
            assert!(maxrel < 1e-12, "{name} {iname}: componentes ≠ chile_hazard_curve_batch ({maxrel:e})");
            im_rows.push(format!(
                "\"{iname}\": {{\"crustal\": {}, \"interface\": {}, \"intraslab\": {}}}",
                jl(&c),
                jl(&i),
                jl(&s)
            ));
        }
        site_rows.push(format!(
            "    \"{name}\": {{\"lon\": {lon}, \"lat\": {lat}, \"vs30\": {vs30}, {}}}",
            im_rows.join(", ")
        ));
    }

    let frags = FragilitySet::gem_chile();
    let typs = [Typology::Rc, Typology::Masonry, Typology::Timber, Typology::Light, Typology::Adobe];
    let frag_rows: Vec<String> = typs
        .iter()
        .map(|&t| {
            let m = frags.model(t);
            let mids: Vec<f64> =
                levels.windows(2).map(|w| m.expected_loss_ratio(0.5 * (w[0] + w[1]))).collect();
            let imt = if m.im == Im::Pga { "PGA" } else { "SA(0.3)" };
            format!(
                "    \"{}\": {{\"im\": \"{imt}\", \"elr_mid\": {}, \"elr_last\": {:e}}}",
                t.slug(),
                jl(&mids),
                m.expected_loss_ratio(*levels.last().unwrap())
            )
        })
        .collect();

    println!("{{");
    println!("  \"dm\": {DM},");
    println!("  \"levels\": {},", jl(&levels));
    println!("  \"sites\": {{\n{}\n  }},", site_rows.join(",\n"));
    println!("  \"fragility\": {{\n{}\n  }}", frag_rows.join(",\n"));
    println!("}}");
}
