//! Convergencia del AAL respecto de la grilla de IM (límites inferior y
//! superior) — diagnóstico del bug de cola de `aal_from_curve` (2026-11-20).
//!
//! Uso: `cargo run --release --example aal_convergence -- exposure.csv`
//! (CSV de exposure-chile: lon,lat,value,typology,vs30,...).
//!
//! Calcula la curva de peligro de cada activo UNA vez en (a) la grilla vieja
//! del reporte (lineal 0.05–1.5 g) y (b) una grilla maestra log-espaciada
//! 0.005–20 g, y evalúa el AAL:
//! - "viejo": grilla vieja SIN término de cola (lo que daba el motor antes),
//! - grilla vieja CON término de cola (cota inferior),
//! - grilla maestra truncada a distintos límites superiores (con cola),
//! - grilla maestra con distintos límites inferiores.
//!
//! Desglosa por tipología. El AAL por ELT (modo Mean, sin grilla de IM) va
//! como referencia independiente.

use asperity_core::chile::chile_hazard_curve_batch;
use fragility_core::ep::{chile_event_loss_table, EventLossMode};
use fragility_core::exposure::{Asset, Exposure, Typology, NOMINAL_VS30};
use fragility_core::fragility::{FragilityModel, FragilitySet};
use std::collections::BTreeMap;

const DM: f64 = 0.1;

fn read(path: &str) -> Exposure {
    let text = std::fs::read_to_string(path).expect("csv");
    let mut v = Vec::new();
    for line in text.lines().skip(1) {
        let c: Vec<&str> = line.split(',').collect();
        if c.len() < 3 {
            continue;
        }
        let (Ok(lon), Ok(lat), Ok(val)) = (c[0].parse(), c[1].parse(), c[2].parse()) else {
            continue;
        };
        let typ = c.get(3).and_then(|s| Typology::from_slug(s)).unwrap_or_default();
        let vs30 = c
            .get(4)
            .and_then(|s| s.parse::<f64>().ok())
            .filter(|x| (100.0..=2500.0).contains(x))
            .unwrap_or(NOMINAL_VS30);
        v.push(Asset::with_site(lon, lat, val, typ, vs30));
    }
    Exposure::new(v)
}

/// Integral SIN cola (el kernel anterior al fix).
fn aal_no_tail(f: &FragilityModel, levels: &[f64], rates: &[f64]) -> f64 {
    (0..levels.len() - 1)
        .map(|i| {
            f.expected_loss_ratio(0.5 * (levels[i] + levels[i + 1]))
                * (rates[i] - rates[i + 1]).max(0.0)
        })
        .sum()
}

/// Curvas de peligro por activo, cada una en el IM de su tipología.
fn curves(frags: &FragilitySet, ex: &Exposure, levels: &[f64]) -> Vec<Vec<f64>> {
    let mut out = vec![Vec::new(); ex.assets.len()];
    let mut ims = Vec::new();
    for a in &ex.assets {
        let im = frags.model(a.typology).im;
        if !ims.contains(&im) {
            ims.push(im);
        }
    }
    for im in ims {
        let idx: Vec<usize> =
            (0..ex.assets.len()).filter(|&i| frags.model(ex.assets[i].typology).im == im).collect();
        let sites: Vec<_> =
            idx.iter().map(|&i| (ex.assets[i].lon, ex.assets[i].lat, ex.assets[i].vs30)).collect();
        let c = chile_hazard_curve_batch(&sites, im, levels, DM);
        for (k, &i) in idx.iter().enumerate() {
            out[i] = c[k].clone();
        }
    }
    out
}

fn logspace(lo: f64, hi: f64, n: usize) -> Vec<f64> {
    (0..n).map(|i| (lo.ln() + (hi / lo).ln() * i as f64 / (n - 1) as f64).exp()).collect()
}

/// AAL por tipología (y total) para una integral dada sobre un subconjunto de niveles.
fn by_typ(
    frags: &FragilitySet,
    ex: &Exposure,
    levels: &[f64],
    curves: &[Vec<f64>],
    keep: impl Fn(f64) -> bool,
    kernel: fn(&FragilityModel, &[f64], &[f64]) -> f64,
) -> BTreeMap<&'static str, f64> {
    let idx: Vec<usize> = (0..levels.len()).filter(|&i| keep(levels[i])).collect();
    let lv: Vec<f64> = idx.iter().map(|&i| levels[i]).collect();
    let mut m = BTreeMap::new();
    for (a, c) in ex.assets.iter().zip(curves) {
        let r: Vec<f64> = idx.iter().map(|&i| c[i]).collect();
        let x = a.value * kernel(frags.model(a.typology), &lv, &r);
        *m.entry(a.typology.slug()).or_insert(0.0) += x;
        *m.entry("TOTAL").or_insert(0.0) += x;
    }
    m
}

fn main() {
    let path = std::env::args().nth(1).expect("uso: aal_convergence exposure.csv");
    let ex = read(&path);
    let frags = FragilitySet::gem_chile();
    let tv = ex.total_value();
    let mut val: BTreeMap<&str, f64> = BTreeMap::new();
    for a in &ex.assets {
        *val.entry(a.typology.slug()).or_insert(0.0) += a.value;
    }
    println!("cartera {path}: {} activos, TV {tv:.0}", ex.assets.len());
    println!("valor por tipología: {val:?}");

    let old: Vec<f64> = (1..=30).map(|i| 0.05 * f64::from(i)).collect();
    let master = logspace(0.005, 20.0, 241);
    let c_old = curves(&frags, &ex, &old);
    let c_m = curves(&frags, &ex, &master);
    let elt = chile_event_loss_table(&frags, &ex, DM, EventLossMode::Mean);

    let show = |name: &str, m: &BTreeMap<&str, f64>| {
        let tot = m["TOTAL"];
        let r = |t: &str| m.get(t).copied().unwrap_or(0.0) / val.get(t).copied().unwrap_or(f64::NAN);
        println!(
            "{name:<34} AAL {tot:>12.1}  AAL/TV {:>8.5}%  adobe% {:>5.1}  adobe/rc {:>5.2}  | {}",
            100.0 * tot / tv,
            100.0 * m.get("adobe").copied().unwrap_or(0.0) / tot,
            r("adobe") / r("rc"),
            m.iter()
                .filter(|(k, _)| **k != "TOTAL")
                .map(|(k, v)| format!("{k}={v:.1}"))
                .collect::<Vec<_>>()
                .join(" ")
        );
    };
    show("viejo (0.05-1.5 lineal, sin cola)", &by_typ(&frags, &ex, &old, &c_old, |_| true, aal_no_tail));
    show(
        "0.05-1.5 lineal + cola",
        &by_typ(&frags, &ex, &old, &c_old, |_| true, fragility_core::loss::aal_from_curve),
    );
    for hi in [1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 20.0] {
        let m = by_typ(&frags, &ex, &master, &c_m, |l| l <= hi * 1.0001, fragility_core::loss::aal_from_curve);
        show(&format!("log 0.005-{hi} g + cola"), &m);
    }
    for hi in [1.5, 5.0, 10.0] {
        let m = by_typ(&frags, &ex, &master, &c_m, |l| l <= hi * 1.0001, aal_no_tail);
        show(&format!("log 0.005-{hi} g SIN cola"), &m);
    }
    for lo in [0.005, 0.01, 0.02, 0.05] {
        let m = by_typ(&frags, &ex, &master, &c_m, |l| l >= lo * 0.9999, fragility_core::loss::aal_from_curve);
        show(&format!("log {lo}-20 g + cola"), &m);
    }
    println!("AAL por ELT (Mean, sin grilla IM): {:.1} ({:.5}% TV)", elt.aal(), 100.0 * elt.aal() / tv);
}
