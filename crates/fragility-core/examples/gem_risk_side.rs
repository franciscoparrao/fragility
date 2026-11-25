//! Lado fragility del benchmark de riesgo contra GEM / OpenQuake classical_risk
//! (ver `validation/openquake_gem_risk_parity.py`).
//!
//! Emite, como JSON, para una curva de peligro FIJA (zonación real de Chile en
//! un sitio representativo, vía asperity) y por tipología chilena, el AAL por
//! unidad de valor (`loss::aal_from_curve`) sobre la curva en AMBOS IM:
//!   - `aal_pga`  = sobre la curva de peligro en **PGA**,
//!   - `aal_sa03` = sobre la curva en **SA(0.3s)**.
//!
//! El motor ya elige el IM correcto por clase (`FragilityModel::im`); acá se
//! emiten los dos a propósito, para dejar el sesgo de IMT medido en F2.
//!
//! Dos usos:
//!  - **F1 (paridad classical_risk)**: Python alimenta la vulnerabilidad GEM
//!    PUBLICADA de la clase a `scientific.classical` sobre la MISMA curva PGA
//!    (`levels`/`rates_pga`) y compara su AAL con `aal_pga`. Como ambos lados
//!    usan la fragilidad calibrada de la clase sobre el MISMO eje numérico, la
//!    etiqueta de IMT se cancela y lo que se valida es la reparametrización
//!    (θ,β,dr) + la integral de riesgo contra el kernel de OpenQuake.
//!  - **F2 (sesgo de IMT)**: 5 de las 6 clases GEM están calibradas en
//!    SA(0.3s), no PGA (solo `MCF` es PGA). El motor de fragility es todo-PGA,
//!    así que para esas clases alimenta PGA a umbrales θ en SA(0.3s) —
//!    subestima la demanda. `aal_sa03 / aal_pga` cuantifica ese sesgo (el
//!    peligro SA(0.3s) es el correcto para esas clases).
//!
//! El peligro se toma en un solo sitio y se fija: aísla la capa de riesgo de
//! la brecha de peligro asperity↔OpenQuake (documentada en asperity/validation).

use asperity_core::chile::chile_hazard_curve_batch;
use fragility_core::loss::aal_from_curve;
use fragility_core::{FragilitySet, Typology};
use tremor_core::gmpe::{Im, SaPeriod};

const SITE: (f64, f64, f64) = (-71.62, -33.03, 600.0); // Valparaíso, roca
const DM: f64 = 0.1;

fn jf(x: f64) -> String {
    format!("{x}")
}

/// Clase GEM y su IMT nativo por tipología (el mapeo de `gem_chile()`).
fn gem_class(t: Typology) -> (&'static str, &'static str) {
    match t {
        Typology::Rc => ("CR_LWAL-DUM_H2", "SA(0.3s)"),
        Typology::Masonry => ("MCF_LWAL-DUL_H1", "PGA"),
        Typology::Timber => ("W_LFM-DUL_H1", "SA(0.3s)"),
        Typology::Light => ("W-WWD_LWAL-DNO_H1", "SA(0.3s)"),
        Typology::Adobe => ("MUR-ADO_LWAL-DNO_H1", "SA(0.3s)"),
        _ => ("", ""),
    }
}

fn main() {
    // Grilla de niveles de IM (g): la del reporte (log 0.01..10 g). Debe llegar
    // alto: `scientific.classical` de OQ deja la PoE constante sobre el último
    // nivel (trunca la cola) mientras `aal_from_curve` la cuenta; con techo en
    // 10 g la cola es despreciable y ambos lados miden la misma integral. (La
    // grilla vieja 0.05..2.0 g truncaba igual en ambos lados y escondía el bug
    // de cola corregido el 2026-11-20.)
    let levels = fragility_core::report::default_levels();

    // Curvas de peligro de la zonación real de Chile en el sitio, en PGA y en
    // SA(0.3s) — mismas fuentes, distinto IMT.
    let sites = [SITE];
    let rates_pga = chile_hazard_curve_batch(&sites, Im::Pga, &levels, DM)[0].clone();
    let rates_sa03 =
        chile_hazard_curve_batch(&sites, Im::Sa(SaPeriod::T0_3), &levels, DM)[0].clone();

    let frags = FragilitySet::gem_chile();
    // Tipologías con clase GEM distinta (Precarious ≡ Light; Generic ≡ Masonry).
    let typs = [Typology::Rc, Typology::Masonry, Typology::Timber, Typology::Light, Typology::Adobe];

    let rows: Vec<String> = typs
        .iter()
        .map(|&t| {
            let (class, imt) = gem_class(t);
            let model = frags.model(t);
            let aal_pga = aal_from_curve(model, &levels, &rates_pga);
            let aal_sa03 = aal_from_curve(model, &levels, &rates_sa03);
            format!(
                "    {{\"typology\": \"{}\", \"gem_class\": \"{}\", \"native_imt\": \"{}\", \"aal_pga\": {}, \"aal_sa03\": {}}}",
                t.slug(),
                class,
                imt,
                jf(aal_pga),
                jf(aal_sa03)
            )
        })
        .collect();

    let levels_json = levels.iter().map(|&x| jf(x)).collect::<Vec<_>>().join(", ");
    let rpga = rates_pga.iter().map(|&x| jf(x)).collect::<Vec<_>>().join(", ");
    let rsa = rates_sa03.iter().map(|&x| jf(x)).collect::<Vec<_>>().join(", ");

    println!("{{");
    println!("  \"site\": {{\"lon\": {}, \"lat\": {}, \"vs30\": {}}},", jf(SITE.0), jf(SITE.1), jf(SITE.2));
    println!("  \"dm\": {},", jf(DM));
    println!("  \"hazard\": \"zonación real de Chile (asperity), curva fija en el sitio\",");
    println!("  \"levels\": [{levels_json}],");
    println!("  \"rates_pga\": [{rpga}],");
    println!("  \"rates_sa03\": [{rsa}],");
    println!("  \"typologies\": [\n{}\n  ]", rows.join(",\n"));
    println!("}}");
}
