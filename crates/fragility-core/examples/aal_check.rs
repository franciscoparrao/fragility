use fragility_core::ep::EventLossMode;
use fragility_core::{ep, loss, Asset, Exposure, FragilityModel, FragilitySet};

fn main() {
    let frag = FragilitySet::uniform(FragilityModel::demo());
    let expo = Exposure::new(vec![
        Asset::new(-71.6, -33.0, 100_000.0),
        Asset::new(-71.7, -33.1, 250_000.0),
        Asset::new(-70.65, -33.45, 500_000.0),
    ]);
    let dm = 0.1;
    let levels: Vec<f64> = (1..=60).map(|i| 0.025 * i as f64).collect(); // 0.025..1.5 g fino
    let aal_hc = loss::aal(&frag, &expo, &levels, dm);
    let elt = ep::chile_event_loss_table(&frag, &expo, dm, EventLossMode::Mean);
    println!("AAL curva de peligro (60 niveles 0.025-1.5g): {:.1}", aal_hc);
    println!("AAL ELT ({} eventos):                        {:.1}", elt.events.len(), elt.aal());
    println!("ratio ELT/HC: {:.3}", elt.aal() / aal_hc);
}
