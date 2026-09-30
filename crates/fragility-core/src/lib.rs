//! # fragility-core
//!
//! Riesgo y pérdidas sísmicas. `core` sin I/O. Capstone de la sub-familia:
//! reusa `asperity-core` (peligro) y `tremor-core` (movimiento).
//!
//! Módulos:
//! - [`fragility`]: curvas de fragilidad lognormales + razón de pérdida esperada.
//! - [`exposure`]: activos expuestos.
//! - [`loss`]: pérdida de escenario (vía tremor) y AAL (vía asperity).
//! - [`ep`]: Event Loss Table sobre la zonación de Chile + curvas OEP/AEP.
//! - [`corr`]: correlación espacial intra-evento (Jayaram-Baker) — el modo
//!   `Correlated`, Monte Carlo por evento (Year Loss Table).
//! - [`report`]: reporte de riesgo de cartera (la salida para RiesgoView).
//! - [`parallel`]: paralelismo determinista por activo (solo `std`).

pub mod corr;
pub mod ep;
pub mod exposure;
pub mod fragility;
pub mod loss;
pub mod parallel;
pub mod report;

pub use corr::{
    chile_correlated_year_loss_table, correlated_year_loss_table, year_loss_table,
    SpatialCorrelation,
};
pub use ep::{chile_event_loss_table, event_loss_table, EventLoss, EventLossMode, EventLossTable};
pub use exposure::{Asset, Exposure, Typology, NOMINAL_VS30};
pub use fragility::{FragilityModel, FragilitySet};
pub use report::{portfolio_report, AssetRisk, EpPoint, PortfolioReport, ReportConfig};
