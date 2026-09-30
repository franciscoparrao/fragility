//! CLI de fragility.
//!
//! Modo escenario: `fragility <ev_lon> <ev_lat> <depth> <mag> <exposure.csv>`
//!   Pérdida por activo y total para un evento (BSSA14 vía tremor).
//! Modo probabilístico: `fragility ep <exposure.csv>`
//!   AAL + curvas OEP/AEP sobre la zonación sísmica real de Chile (vía
//!   asperity), desde la Event Loss Table.
//! Modo reporte (integración RiesgoView): `fragility report <exposure.csv>
//!   [<ev_lon> <ev_lat> <depth> <mag>] [--correlated]` — el reporte de cartera
//!   completo (AAL por activo + tabla EP + escenario opcional) como JSON
//!   estable (`"schema": "fragility-report/1"`), para consumo programático.
//!   Con `--correlated`, la tabla EP usa correlación espacial intra-evento
//!   (Jayaram-Baker) — cola más realista en carteras compactas.
//! exposure.csv: columnas `lon,lat,value` (con o sin encabezado).

use fragility_core::ep::EventLossMode;
use fragility_core::{ep, loss, report};
use fragility_core::{Asset, Exposure, FragilitySet, Typology, NOMINAL_VS30};
use std::env;
use std::fs;
use std::process::ExitCode;
use tremor_core::Event;

fn parse_exposure(text: &str) -> Exposure {
    let mut assets = Vec::new();
    for (i, line) in text.lines().enumerate() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = line.split(',').map(|s| s.trim()).collect();
        if cols.len() < 3 {
            continue;
        }
        let p: Option<Vec<f64>> = cols.iter().take(3).map(|c| c.parse::<f64>().ok()).collect();
        // Columnas opcionales del dataset exposure-chile: 4ta = tipología
        // (slug), 5ta = vs30 (m/s). Ilegibles o ausentes → Generic / nominal.
        let typology = cols.get(3).and_then(|c| Typology::from_slug(c)).unwrap_or_default();
        let vs30 = cols
            .get(4)
            .and_then(|c| c.parse::<f64>().ok())
            .filter(|v| (100.0..=2500.0).contains(v))
            .unwrap_or(NOMINAL_VS30);
        match p {
            Some(v) => assets.push(Asset::with_site(v[0], v[1], v[2], typology, vs30)),
            None => {
                if i != 0 {
                    eprintln!("aviso: fila {} ilegible, se omite", i + 1);
                }
            }
        }
    }
    Exposure::new(assets)
}

fn read_exposure(path: &str) -> Result<Exposure, ExitCode> {
    let text = match fs::read_to_string(path) {
        Ok(t) => t,
        Err(e) => {
            eprintln!("Error leyendo {path}: {e}");
            return Err(ExitCode::from(1));
        }
    };
    let exposure = parse_exposure(&text);
    if exposure.assets.is_empty() {
        eprintln!("Exposición vacía o ilegible.");
        return Err(ExitCode::from(1));
    }
    Ok(exposure)
}

/// Modo probabilístico: ELT sobre la zonación real de Chile → AAL + OEP/AEP.
fn run_ep(path: &str) -> ExitCode {
    let exposure = match read_exposure(path) {
        Ok(e) => e,
        Err(c) => return c,
    };
    let frags = FragilitySet::gem_chile();
    let dm = 0.1;
    let elt = ep::chile_event_loss_table(&frags, &exposure, dm, EventLossMode::InterEvent);
    let tv = exposure.total_value();

    println!("fragility — riesgo probabilístico (zonación real de Chile, fragilidad GEM por tipología)");
    println!("cartera: {} activos, valor expuesto {:.0}", exposure.assets.len(), tv);
    println!("ELT: {} eventos (fuente × bin M × 13 nodos η, dm={dm})", elt.events.len());
    println!("AAL (ELT): {:.1} ({:.4}% del valor expuesto)", elt.aal(), 100.0 * elt.aal() / tv);
    println!();

    // Umbrales como fracción del valor expuesto; AEP por Monte Carlo con seed fija.
    let fracs = [0.001, 0.005, 0.01, 0.02, 0.05, 0.10, 0.20];
    let thresholds: Vec<f64> = fracs.iter().map(|f| f * tv).collect();
    let rates = elt.exceedance_rates(&thresholds);
    let oep = elt.oep(&thresholds);
    let aep = elt.aep(&thresholds, 20_000, 42);
    println!(
        "{:>12} {:>10} {:>12} {:>10} {:>10}",
        "pérdida", "% TV", "T ret. (a)", "OEP", "AEP"
    );
    for i in 0..thresholds.len() {
        let tr = if rates[i] > 0.0 { format!("{:.0}", 1.0 / rates[i]) } else { "∞".to_string() };
        println!(
            "{:>12.0} {:>9.1}% {:>12} {:>10.5} {:>10.5}",
            thresholds[i],
            100.0 * fracs[i],
            tr,
            oep[i],
            aep[i]
        );
    }
    ExitCode::SUCCESS
}

/// Un `f64` como literal JSON (los no-finitos no existen en JSON → null).
fn jnum(x: f64) -> String {
    if x.is_finite() {
        format!("{x}")
    } else {
        "null".to_string()
    }
}

fn jopt(x: Option<f64>) -> String {
    x.map_or("null".to_string(), jnum)
}

/// Modo reporte: el contrato JSON de integración con RiesgoView. `correlated`
/// activa el modo [`EventLossMode::Correlated`] (correlación espacial
/// intra-evento Jayaram-Baker) para la tabla EP — cola más realista en
/// carteras compactas, a costa de un Monte Carlo por evento single-thread.
fn run_report(path: &str, event: Option<Event>, correlated: bool) -> ExitCode {
    let exposure = match read_exposure(path) {
        Ok(e) => e,
        Err(c) => return c,
    };
    let frags = FragilitySet::gem_chile();
    let elt_mode = if correlated { EventLossMode::Correlated } else { EventLossMode::InterEvent };
    let cfg = report::ReportConfig { elt_mode, ..report::ReportConfig::default() };
    let r = report::portfolio_report(&frags, &exposure, event.as_ref(), &cfg);

    let assets: Vec<String> = r
        .assets
        .iter()
        .map(|a| {
            format!(
                "    {{\"lon\": {}, \"lat\": {}, \"value\": {}, \"typology\": \"{}\", \"aal\": {}, \"scenario_loss\": {}}}",
                jnum(a.lon),
                jnum(a.lat),
                jnum(a.value),
                a.typology.slug(),
                jnum(a.aal),
                jopt(a.scenario_loss)
            )
        })
        .collect();
    let ep_rows: Vec<String> = r
        .ep
        .iter()
        .map(|p| {
            format!(
                "    {{\"return_years\": {}, \"oep_loss\": {}, \"aep_loss\": {}}}",
                jnum(p.return_years),
                jopt(p.oep_loss),
                jopt(p.aep_loss)
            )
        })
        .collect();
    let scenario = event.map_or("null".to_string(), |ev| {
        format!(
            "{{\"lon\": {}, \"lat\": {}, \"depth_km\": {}, \"mag\": {}, \"total_loss\": {}}}",
            jnum(ev.lon),
            jnum(ev.lat),
            jnum(ev.depth),
            jnum(ev.mag),
            jopt(r.scenario_total)
        )
    });

    println!("{{");
    println!("  \"schema\": \"fragility-report/1\",");
    println!("  \"disclaimer\": \"fragilidad GEM global (Martins & Silva 2021, CC BY-SA 4.0) mapeada a tipologias censales; valores de exposicion nominales; Vs30 del proxy topografico USGS cuando la columna esta presente\",");
    println!("  \"hazard\": \"zonación sísmica real de Chile (GEM SARA v1.0 vía asperity)\",");
    println!(
        "  \"elt_mode\": \"{}\",",
        if correlated { "correlated" } else { "inter_event" }
    );
    println!("  \"total_value\": {},", jnum(r.total_value));
    println!("  \"total_aal\": {},", jnum(r.total_aal));
    println!("  \"scenario\": {scenario},");
    println!("  \"assets\": [\n{}\n  ],", assets.join(",\n"));
    println!("  \"ep\": [\n{}\n  ],", ep_rows.join(",\n"));
    println!("  \"elt_events\": {}", r.elt_events);
    println!("}}");
    ExitCode::SUCCESS
}

fn main() -> ExitCode {
    let mut a: Vec<String> = env::args().collect();
    // Flag opcional (solo para `report`): correlación espacial intra-evento.
    let correlated = a.iter().any(|x| x == "--correlated");
    a.retain(|x| x != "--correlated");
    if a.len() == 3 && a[1] == "ep" {
        return run_ep(&a[2]);
    }
    if a[1..].first().map(String::as_str) == Some("report") {
        let event = match a.len() {
            3 => None,
            7 => {
                let nums: Option<Vec<f64>> = a[3..7].iter().map(|x| x.parse::<f64>().ok()).collect();
                match nums {
                    Some(v) => Some(Event::new(v[0], v[1], v[2], v[3])),
                    None => {
                        eprintln!("Error: ev_lon/ev_lat/depth/mag deben ser números.");
                        return ExitCode::from(2);
                    }
                }
            }
            _ => {
                eprintln!("Uso: fragility report <exposure.csv> [<ev_lon> <ev_lat> <depth> <mag>]");
                return ExitCode::from(2);
            }
        };
        return run_report(&a[2], event, correlated);
    }
    if a.len() < 6 {
        eprintln!("Uso: fragility <ev_lon> <ev_lat> <depth> <mag> <exposure.csv>");
        eprintln!("     fragility ep <exposure.csv>");
        eprintln!("     fragility report <exposure.csv> [<ev_lon> <ev_lat> <depth> <mag>] [--correlated]");
        return ExitCode::from(2);
    }
    let nums: Option<Vec<f64>> = a[1..5].iter().map(|x| x.parse::<f64>().ok()).collect();
    let ev = match nums {
        Some(v) => Event::new(v[0], v[1], v[2], v[3]),
        None => {
            eprintln!("Error: ev_lon/ev_lat/depth/mag deben ser números.");
            return ExitCode::from(2);
        }
    };
    let exposure = match read_exposure(&a[5]) {
        Ok(e) => e,
        Err(c) => return c,
    };

    let frags = FragilitySet::gem_chile();
    let (total, per) = loss::scenario_loss(&frags, &ev, &exposure);

    println!("fragility — pérdida de escenario (GMPE real BSSA14, fragilidad GEM por tipología (Martins & Silva 2021))");
    println!("evento: M{:.1} @ ({:.3}, {:.3}) prof {:.0} km", ev.mag, ev.lon, ev.lat, ev.depth);
    println!("{:>10} {:>10} {:>14} {:>14}", "lon", "lat", "valor", "perdida");
    for (asset, l) in exposure.assets.iter().zip(&per) {
        println!("{:>10.3} {:>10.3} {:>14.0} {:>14.0}", asset.lon, asset.lat, asset.value, l);
    }
    let tv = exposure.total_value();
    println!("TOTAL: pérdida {:.0} de {:.0} expuesto ({:.1}%)", total, tv, 100.0 * total / tv);
    ExitCode::SUCCESS
}
