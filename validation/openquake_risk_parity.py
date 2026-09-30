#!/usr/bin/env python3
"""Paridad de la capa de RIESGO de `fragility` contra OpenQuake risklib.

Qué se valida acá (y qué no):

- La capa de PELIGRO (zonación de Chile, integral de Cornell-McGuire) ya se
  valida en `asperity/validation/` contra hazardlib, y las GMPEs punto a punto
  en `tremor` (paridad 1e-8). Este harness NO repite eso.
- Lo que valida es la capa NUEVA de `fragility`: fragilidad lognormal →
  distribución de estados de daño → razón de pérdida esperada → pérdida de
  escenario y AAL, contra el cálculo nativo de `openquake.risklib.scientific`
  (FragilityFunctionContinuous + classical_damage) y `openquake.hazardlib`
  (BooreEtAl2014 para el movimiento del escenario).

Dos comparaciones:

A. **Escenario**: evento demo M7.0 → PGA mediana por activo con hazardlib
   BooreEtAl2014 (misma Rjb epicentral plana que `tremor::distance::rjb_point`
   — la definición de distancia es una decisión de modelado compartida, no un
   objeto de validación) → fragilidad continua de risklib (parametrizada para
   equivaler EXACTAMENTE a la lognormal (θ, β) de fragility, ver abajo) →
   pérdida esperada por activo. Se compara contra el pipeline de
   `loss::scenario_loss` con mecanismo **strike-slip** en ambos lados
   (`examples/oq_risk_side.rs`): el `Unspecified` del default de fragility no
   es alcanzable vía rake en OQ (mismo hallazgo que la paridad de GMPEs de
   tremor); su término e0/e1 es ínfimo para PGA y el test Rust lo cubre con
   una banda aparte sobre `scenario_loss` real.

B. **AAL desde curva fija**: una curva de peligro fija (hardcodeada, la de
   Santiago producida por asperity) → `scientific.classical_damage`
   (investigation_time=1) → fracciones anualizadas por estado de daño ×
   razones de daño = pérdida anual esperada por unidad de valor. Se compara
   contra `loss::aal_from_curve` sobre la MISMA curva. Esto aísla la capa de
   riesgo de la brecha de peligro asperity↔OpenQuake (documentada allá).

Equivalencia de parámetros de fragilidad: OQ `FragilityFunctionContinuous`
se parametriza con (media, desviación) de la lognormal EN UNIDADES DE IM (no
ln). Para nuestra (θ = mediana, β = sigma-ln):
    mean   = θ·exp(β²/2)
    stddev = mean·sqrt(exp(β²) − 1)
con lo que la CDF de OQ se reduce algebraicamente a Φ(ln(im/θ)/β) — la misma
curva, así que toda discrepancia restante es de implementación, no de modelo.

Uso:
    source ~/venvs/openquake/bin/activate   # ver README.md
    cargo build -p fragility-cli
    python3 validation/openquake_risk_parity.py
"""
import json
import math
import subprocess
import sys
from pathlib import Path

import numpy

from openquake.hazardlib.gsim.boore_2014 import BooreEtAl2014
from openquake.hazardlib.imt import PGA
from openquake.risklib import scientific

HERE = Path(__file__).resolve().parent
REPO = HERE.parent

# --- Modelo demo de fragility (FragilityModel::demo(), exposición demo del CLI)
STATES = [(0.10, 0.6), (0.20, 0.6), (0.40, 0.6), (0.80, 0.6)]  # (θ g, β)
DAMAGE_RATIOS = [0.0, 0.02, 0.10, 0.50, 1.0]  # None..Complete
NOMINAL_VS30 = 600.0
EVENT = (-71.6, -33.05, 20.0, 7.0)  # lon, lat, depth, mag — demo del CLI
ASSETS = [(-71.6, -33.0, 100_000.0), (-71.7, -33.1, 250_000.0), (-70.65, -33.45, 500_000.0)]

# Curva de peligro fija para la comparación B (PGA g → tasa anual de
# excedencia; forma realista tipo Santiago, los valores exactos no importan
# porque AMBOS lados integran la misma curva).
FIXED_LEVELS = [0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0]
FIXED_RATES = [0.135, 0.0563, 0.0169, 0.00713, 0.00194, 0.000634, 0.000252]


def epicentral_km(lon1, lat1, lon2, lat2):
    """La misma aproximación plana local que tremor::distance::epicentral_km."""
    latm = math.radians((lat1 + lat2) / 2)
    dx = math.radians(lon2 - lon1) * math.cos(latm) * 6371.0
    dy = math.radians(lat2 - lat1) * 6371.0
    return math.hypot(dx, dy)


def fragility_functions():
    """Las 4 curvas (θ, β) como FragilityFunctionContinuous de OQ (ver
    equivalencia de parámetros en el docstring del módulo)."""
    ffs = []
    for theta, beta in STATES:
        mean = theta * math.exp(beta**2 / 2)
        stddev = mean * math.sqrt(math.exp(beta**2) - 1)
        ffs.append(scientific.FragilityFunctionContinuous("LS", mean, stddev, 0.0, float("inf")))
    return ffs


def expected_loss_ratio(pga, ffs):
    """P(DS≥k) por curva OQ → combinación con razones de daño (la misma
    esperanza sobre estados que FragilityModel::expected_loss_ratio)."""
    pe = [float(ff(numpy.array([pga]))[0]) for ff in ffs]
    lr = (1.0 - pe[0]) * DAMAGE_RATIOS[0]
    for k in range(len(pe) - 1):
        lr += (pe[k] - pe[k + 1]) * DAMAGE_RATIOS[k + 1]
    lr += pe[-1] * DAMAGE_RATIOS[-1]
    return lr


def make_ctx(n, **fields):
    """Contexto recarray al estilo de tremor/validation/reference/gmpe_reference.py."""
    dtype = [(k, float) for k in fields]
    ctx = numpy.recarray(n, dtype=dtype)
    for k, v in fields.items():
        getattr(ctx, k)[:] = v
    return ctx


def scenario_reference():
    """PGA mediana BooreEtAl2014 (hazardlib) + fragilidad risklib por activo."""
    gsim = BooreEtAl2014()
    ffs = fragility_functions()
    ev_lon, ev_lat, _depth, mag = EVENT
    rjbs = [epicentral_km(ev_lon, ev_lat, lon, lat) for lon, lat, _v in ASSETS]
    n = len(ASSETS)
    # rake=0 (strike-slip): 'Unspecified' no es alcanzable vía rake en OQ.
    ctx = make_ctx(n, mag=mag, rake=0.0, rjb=rjbs,
                   vs30=NOMINAL_VS30, z1pt0=-999.0)
    mean = numpy.zeros((1, n))
    sig = numpy.zeros((1, n))
    tau = numpy.zeros((1, n))
    phi = numpy.zeros((1, n))
    gsim.compute(ctx, [PGA()], mean, sig, tau, phi)
    losses = []
    for j, (lon, lat, value) in enumerate(ASSETS):
        pga = float(numpy.exp(mean[0, j]))
        losses.append({"rjb_km": rjbs[j], "pga_g": pga,
                       "loss": value * expected_loss_ratio(pga, ffs)})
    return losses


def scenario_fragility():
    """Corre el lado fragility (`examples/oq_risk_side.rs`, mecanismo SS) y
    devuelve su JSON: pérdidas SS por activo, total Unspecified, AAL de la
    curva fija."""
    out = subprocess.run(
        ["cargo", "run", "--release", "-q", "-p", "fragility-core", "--example", "oq_risk_side"],
        capture_output=True, text=True, check=True, cwd=REPO,
    ).stdout
    return json.loads(out)


def classical_damage_reference():
    """AAL por unidad de valor vía scientific.classical_damage sobre la curva
    fija: fracciones anualizadas por estado × razones de daño."""
    ffs = fragility_functions()
    poes = [1.0 - math.exp(-r) for r in FIXED_RATES]  # tasa → poe(1 año)
    fractions = scientific.classical_damage(
        ffs, FIXED_LEVELS, poes,
        investigation_time=1.0, risk_investigation_time=1.0,
    )
    # fractions: len(estados)+1 (None + 4), promedio anual de fracción en cada estado.
    return float(sum(f * dr for f, dr in zip(fractions, DAMAGE_RATIOS)))


def main():
    print("=" * 72)
    print("A. Escenario (SS): fragility (median_field+fragilidad) vs hazardlib+risklib")
    print("=" * 72)
    ref = scenario_reference()
    frg = scenario_fragility()
    rows = []
    for (asset, r, pga_f, loss_f) in zip(ASSETS, ref, frg["pga_g_ss"], frg["scenario_losses_ss"]):
        ratio = loss_f / r["loss"] if r["loss"] else float("nan")
        rows.append({"asset": asset[:2], "rjb_km": round(r["rjb_km"], 2),
                     "pga_g_oq": round(r["pga_g"], 6), "pga_g_fragility": round(pga_f, 6),
                     "loss_oq": round(r["loss"], 2), "loss_fragility": round(loss_f, 2),
                     "ratio": round(ratio, 5)})
        print(f"  activo {asset[:2]}: Rjb={r['rjb_km']:.1f} km  "
              f"PGA OQ={r['pga_g']:.5f} vs frg={pga_f:.5f} g  "
              f"pérdida OQ={r['loss']:.1f} vs frg={loss_f:.1f}  ratio={ratio:.5f}")
    total_ss = sum(frg["scenario_losses_ss"])
    print(f"  total SS={total_ss:.1f}  vs scenario_loss real (Unspecified)="
          f"{frg['scenario_total_unspecified']:.1f} "
          f"(ratio U/SS={frg['scenario_total_unspecified'] / total_ss:.4f})")

    print()
    print("=" * 72)
    print("B. AAL desde curva fija: aal_from_curve vs scientific.classical_damage")
    print("=" * 72)
    aal_oq = classical_damage_reference()
    aal_frg = frg["aal_per_value_fixed_curve"]
    print(f"  AAL/valor OQ classical_damage: {aal_oq:.6e}")
    print(f"  AAL/valor fragility:           {aal_frg:.6e}")
    print(f"  ratio fragility/OQ:            {aal_frg / aal_oq:.4f}")

    result = {"scenario": rows,
              "scenario_total_unspecified": frg["scenario_total_unspecified"],
              "aal_per_value_oq_classical_damage": aal_oq,
              "aal_per_value_fragility": aal_frg,
              "fixed_levels": FIXED_LEVELS, "fixed_rates": FIXED_RATES}
    out = HERE / "openquake_risk_parity_result.json"
    out.write_text(json.dumps(result, indent=2))
    print(f"\nresultado → {out}")


if __name__ == "__main__":
    main()
