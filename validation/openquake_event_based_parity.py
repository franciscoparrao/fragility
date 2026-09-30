#!/usr/bin/env python3
"""Validación event-based de las curvas EP de `fragility` contra un Monte
Carlo de referencia sobre `openquake.hazardlib`.

Qué se valida y por qué así
---------------------------
La capa de riesgo de fragility (fragilidad → pérdida por evento) ya está
validada contra `openquake.risklib` en `openquake_risk_parity.py` (escenario a
1e-5, AAL a 0.96). Lo que ESE harness no toca es la maquinaria de curvas EP:
la Event Loss Table (ELT) con correlación espacial por desagregación de
Gauss-Hermite del término inter-evento + promediado por ley de grandes números
(LLN) del intra-evento (ver `ep.rs`, `EventLossMode::InterEvent`).

Diseño CONTROLADO (misma filosofía que el resto de la familia: aislar la capa,
no confundir con la brecha de peligro de `asperity`): una FUENTE PUNTUAL + una
GMPE (BSSA14 strike-slip = `BooreEtAl2014` rake=0, ya validada a 1e-8). Con un
punto, el peligro es idéntico en ambos lados por construcción y no hay
variabilidad de ubicación de ruptura. Así, la ÚNICA diferencia entre fragility
y el Monte Carlo es la aproximación de la ELT:

- **inter-evento (η)**: fragility usa cuadratura de Gauss-Hermite de 13 nodos;
  el MC lo muestrea. Error de cuadratura ínfimo (integrando suave).
- **intra-evento (ε_i)**: fragility toma la ESPERANZA por activo (LLN); el MC
  lo muestrea por activo, independiente (mismo modelo — sin correlación
  espacial, que fragility no modela; ver `ep.rs`). Convergen al crecer la
  cartera: por eso se prueba N = 1, 10, 50, 200.

El MC ES el algoritmo de `event_based_risk` (muestreo de rupturas Poisson +
campo de movimiento con split inter/intra + pérdida), implementado
transparente sobre la GMPE de hazardlib y con el modelo alineado EXACTO a
fragility. No se usa el motor `event_based_risk` completo a propósito: su
modelo de vulnerabilidad lleva incertidumbre secundaria (CoV de pérdida dado
el IM) que fragility no modela, y acoplarlo a un modelo de fuentes real
reintroduciría la brecha de peligro — ambos confundirían justo lo que se
quiere aislar. (Queda como posible extensión con el motor y CoV=0.)

fragility dumpea su ELT (no las curvas ya invertidas); Python invierte la ELT
de fragility y su propio MC con EL MISMO código, aislando la construcción de
la ELT (lo que se valida) de la inversión EP (ya testeada en `report.rs`).

Uso:
    cargo run --release -p fragility-core --example eb_dump > validation/data/eb_fragility.json
    ~/venvs/openquake/bin/python validation/openquake_event_based_parity.py
"""
import json
import math
from pathlib import Path

import numpy

from openquake.hazardlib.gsim.boore_2014 import BooreEtAl2014
from openquake.hazardlib.imt import PGA

HERE = Path(__file__).resolve().parent
DUMP = HERE / "data" / "eb_fragility.json"
YEARS = 400_000
SEED = 20260720
RETURN_PERIODS = [50, 100, 200, 500, 1000]


def make_ctx(n, **fields):
    ctx = numpy.recarray(n, dtype=[(k, float) for k in fields])
    for k, v in fields.items():
        getattr(ctx, k)[:] = v
    return ctx


def gmpe_table(mags, dists, vs30):
    """(ln_median, tau, phi) de BooreEtAl2014 para cada (bin de magnitud, sitio).
    Devuelve arrays de forma (n_bins, n_sites)."""
    gsim = BooreEtAl2014()
    nb, ns = len(mags), len(dists)
    mag_col = numpy.repeat(mags, ns)
    rjb_col = numpy.tile(dists, nb)
    ctx = make_ctx(nb * ns, mag=mag_col, rake=0.0, rjb=rjb_col, vs30=vs30, z1pt0=-999.0)
    mean = numpy.zeros((1, nb * ns))
    sig = numpy.zeros((1, nb * ns))
    tau = numpy.zeros((1, nb * ns))
    phi = numpy.zeros((1, nb * ns))
    gsim.compute(ctx, [PGA()], mean, sig, tau, phi)
    shp = (nb, ns)
    return mean[0].reshape(shp), tau[0].reshape(shp), phi[0].reshape(shp)


def normal_cdf(z):
    from scipy.special import ndtr
    return ndtr(z)


def expected_loss_ratio(pga, states, damage_ratios):
    """E[LR | IM=pga], vectorizado. Réplica exacta de
    FragilityModel::expected_loss_ratio (IM determinista dado)."""
    pga = numpy.asarray(pga)
    pe = [numpy.where(pga > 0, normal_cdf(numpy.log(numpy.maximum(pga, 1e-300) / th) / b), 0.0)
          for th, b in states]
    lr = (1.0 - pe[0]) * damage_ratios[0]
    for k in range(len(pe) - 1):
        lr += (pe[k] - pe[k + 1]) * damage_ratios[k + 1]
    lr += pe[-1] * damage_ratios[-1]
    return lr


def montecarlo_ep(mag_bins, sites, states, damage_ratios, rng):
    """Monte Carlo event-based: muestrea rupturas (Poisson por bin), η común y
    ε_i independiente por sitio, y agrega la pérdida de cartera. Devuelve
    (AAL, annual_agg, annual_max)."""
    mags = numpy.array([m for m, _ in mag_bins])
    rates = numpy.array([r for _, r in mag_bins])
    dists = numpy.array([s["dist_km"] for s in sites])
    values = numpy.array([s["value"] for s in sites])
    vs30 = sites[0]["vs30"]
    ln_med, tau, phi = gmpe_table(mags, dists, vs30)  # (n_bins, n_sites)
    ns = len(sites)

    annual_agg = numpy.zeros(YEARS)
    annual_max = numpy.zeros(YEARS)
    total = 0.0
    for j, rate in enumerate(rates):
        n_ev = rng.poisson(rate * YEARS)
        if n_ev == 0:
            continue
        years = rng.integers(0, YEARS, size=n_ev)
        eta = rng.standard_normal((n_ev, 1))              # inter-evento, común a la cartera
        eps = rng.standard_normal((n_ev, ns))             # intra-evento, indep. por sitio
        pga = numpy.exp(ln_med[j] + eta * tau[j] + eps * phi[j])  # (n_ev, n_sites)
        ev_loss = (values * expected_loss_ratio(pga, states, damage_ratios)).sum(axis=1)
        total += ev_loss.sum()
        numpy.add.at(annual_agg, years, ev_loss)
        numpy.maximum.at(annual_max, years, ev_loss)
    return total / YEARS, annual_agg, annual_max


def loss_at_rt_from_samples(annual_desc, t):
    """Cuantil empírico superior en p = 1 − exp(−1/T)."""
    n = len(annual_desc)
    p = 1.0 - math.exp(-1.0 / t)
    pos = p * n - 0.5
    if pos <= 0:
        return None
    i = int(math.floor(pos))
    if i + 1 >= n:
        return annual_desc[-1]
    frac = pos - i
    return annual_desc[i] * (1 - frac) + annual_desc[i + 1] * frac


def oep_loss_at_rt_from_elt(elt, t):
    """OEP analítica desde la ELT: pérdida cuya tasa de excedencia es 1/T
    (interpolación log-log entre eventos consecutivos)."""
    target = 1.0 / t
    ev = sorted(((loss, rate) for rate, loss in elt if loss > 0), key=lambda x: -x[0])
    acc, cum = 0.0, []
    for loss, rate in ev:
        acc += rate
        cum.append((loss, acc))
    if not cum or target < cum[0][1]:
        return None
    for k in range(len(cum)):
        if cum[k][1] >= target:
            if k == 0:
                return cum[0][0]
            l0, r0 = cum[k - 1]
            l1, r1 = cum[k]
            if r0 <= 0 or l0 <= 0 or l1 <= 0 or r0 == r1:
                return l1
            f = (math.log(target) - math.log(r0)) / (math.log(r1) - math.log(r0))
            return math.exp(math.log(l0) + f * (math.log(l1) - math.log(l0)))
    return None


def aep_loss_at_rt_from_elt(elt, t, rng):
    """AEP desde la ELT por Monte Carlo compuesto de Poisson (mismo método que
    EventLossTable::simulate_annual)."""
    losses = numpy.array([loss for _, loss in elt])
    rates = numpy.array([rate for rate, _ in elt])
    lam = rates.sum()
    cum = numpy.cumsum(rates)
    counts = rng.poisson(lam, size=YEARS)
    agg = numpy.zeros(YEARS)
    for y in range(YEARS):
        k = counts[y]
        if k:
            u = rng.random(k) * lam
            idx = numpy.searchsorted(cum, u, side="right").clip(max=len(losses) - 1)
            agg[y] = losses[idx].sum()
    return numpy.sort(agg)[::-1]


def main():
    spec = json.loads(DUMP.read_text())
    states = spec["fragility"]["states"]
    drs = spec["fragility"]["damage_ratios"]
    mag_bins = spec["mag_bins"]

    print("=" * 78)
    print("Validación event-based: fragility ELT vs Monte Carlo (hazardlib BooreEtAl2014)")
    print(f"Fuente puntual, {YEARS:,} años simulados. AAL en unidad de valor de reposición.")
    print("=" * 78)

    for pf in spec["portfolios"]:
        n = pf["n"]
        rng = numpy.random.default_rng(SEED + n)
        aal_mc, agg_mc, max_mc = montecarlo_ep(mag_bins, pf["sites"], states, drs, rng)
        agg_mc_s = numpy.sort(agg_mc)[::-1]
        max_mc_s = numpy.sort(max_mc)[::-1]

        aal_frag = pf["aal_inter"]
        print(f"\n### Cartera N={n}  (valor expuesto {pf['total_value']:,.0f})")
        print(f"AAL  fragility {aal_frag:10.2f}   MC {aal_mc:10.2f}   ratio {aal_frag / aal_mc:.4f}")

        # OEP: fragility analítica (inter y mean) vs MC empírico (annual max).
        print(f"{'T':>6}  {'OEP frag-inter':>15} {'OEP frag-mean':>14} {'OEP MC':>12}   {'inter/MC':>9}")
        rng_aep = numpy.random.default_rng(SEED + 1000 + n)
        for t in RETURN_PERIODS:
            o_inter = oep_loss_at_rt_from_elt(pf["elt_inter"], t)
            o_mean = oep_loss_at_rt_from_elt(pf["elt_mean"], t)
            o_mc = loss_at_rt_from_samples(max_mc_s, t)
            ratio = (o_inter / o_mc) if (o_inter and o_mc) else float("nan")
            fmt = lambda x: f"{x:15.1f}" if x else f"{'—':>15}"
            print(f"{t:>6}  {fmt(o_inter)} {(f'{o_mean:14.1f}' if o_mean else f'{chr(8212):>14}')} "
                  f"{(f'{o_mc:12.1f}' if o_mc else f'{chr(8212):>12}')}   {ratio:9.3f}")

        # AEP: fragility (MC compuesto sobre su ELT) vs MC de referencia (annual agg).
        aep_inter = aep_loss_at_rt_from_elt(pf["elt_inter"], None, rng_aep)
        print(f"{'T':>6}  {'AEP frag-inter':>15} {'AEP MC':>12}   {'inter/MC':>9}")
        for t in RETURN_PERIODS:
            a_inter = loss_at_rt_from_samples(aep_inter, t)
            a_mc = loss_at_rt_from_samples(agg_mc_s, t)
            ratio = (a_inter / a_mc) if (a_inter and a_mc) else float("nan")
            print(f"{t:>6}  {(f'{a_inter:15.1f}' if a_inter else f'{chr(8212):>15}')} "
                  f"{(f'{a_mc:12.1f}' if a_mc else f'{chr(8212):>12}')}   {ratio:9.3f}")


if __name__ == "__main__":
    main()
