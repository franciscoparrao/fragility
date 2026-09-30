Restaura el contexto de fragility.

fragility es el #4 y último de la sub-familia sísmica: el capstone de riesgo/pérdidas. Reusa toda la cadena vía path-dep (el build compila tremor→asperity→fragility). Antes de escribir, lee `CLAUDE.md` (scope V1 congelado), `crates/fragility-core/src/loss.rs`, y corre `cargo test`.

**Estado real (actualizado 2026-07-17):** ya no hay placeholders en peligro/movimiento. `scenario_loss` usa BSSA14 real (`tremor::gmpe::bssa14::Bssa14`, vía `shakemap::median_field`) en vez de `GenericAttenuation`. `aal()` usa `asperity_core::chile::chile_hazard_curve_batch` (zonación sísmica real de Chile: 113 fallas corticales + 4 zonas interfase + 20 sub-zonas intraslab) en vez de una fuente puntual genérica — ya no recibe una fuente como parámetro. 4 tests pasan, clippy limpio, CLI probado end-to-end.

⚠ Lo que sigue siendo placeholder: las curvas de fragilidad (HAZUS genérico, no calibrado para tipologías chilenas) y la exposición (se pasa a mano vía CSV, no es el dataset real).

Plan (el paso 1 sigue siendo el bloqueante):

1. **Dataset de exposición real** — el bloqueante, COMPARTIDO con `firespread` (INE/MINVU/GHS-POP). Resolverlo desbloquea fragility y firespread a la vez. Define el esquema de exposición (activos con valor, tipología y Vs30 real, no el `NOMINAL_VS30` fijo de hoy).
2. Tipología constructiva por activo: mapea cada activo a su curva de fragilidad (hoy todos comparten `FragilityModel::demo()`).
3. Curvas de fragilidad calibradas (reemplaza el placeholder HAZUS) por tipología chilena.
4. Curvas de excedencia de pérdida (EP/OEP/AEP) además del AAL.
5. Valida AAL y escenario contra OpenQuake-risk / benchmarks GEM con un harness en `validation/` (no existe todavía).
6. Integra con RiesgoView (portafolio SaaS): la salida de riesgo para municipios/seguros.

⚠ **Advertencia de deriva de API:** asperity y tremor siguen evolucionando activamente — ya pasó una vez que un cambio de firma en `asperity::hazard::hazard_curve` rompió fragility sin que nadie lo notara hasta correr `cargo test`. Antes de tocar `loss.rs`, corre `cargo test` primero para detectar breaks tempranamente, y coordina con el estado real de esos dos motores antes de asumir sus APIs de memoria.

Estilo de la familia: core sin I/O, tests deterministas, validado vs estándar de oro. Al terminar, actualiza la bitácora del `CLAUDE.md` y guarda el contexto. Nombre provisional — no toca aún crates.io.
