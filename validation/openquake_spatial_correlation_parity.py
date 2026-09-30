#!/usr/bin/env python3
"""PARIDAD de la correlación espacial intra-evento (Jayaram-Baker): el modo
nativo `EventLossMode::Correlated` de fragility (`crates/fragility-core/src/corr.rs`)
contra un Monte Carlo de referencia en Python/scipy sobre LOS MISMOS sitios.

Es la promoción de `measure_spatial_correlation.py` (que MIDIÓ el efecto antes
de construir el modo) a una validación: ahora que `Correlated` existe en Rust,
se verifica que reproduce la referencia.

Diseño (idéntico a la medición y a la validación event-based): fuente PUNTUAL +
BSSA14 strike-slip → el peligro es idéntico por construcción; lo único que se
compara es la aproximación de correlación. Ambos lados computan la cola de
pérdida de ocurrencia (cuantil del máximo evento anual) en DOS modos sobre la
misma cartera:
  - corr  = correlación de Jayaram-Baker (ρ(h)=exp(−3h/b), b=8.5 km para PGA),
  - indep = correlación identidad (intra independiente, el control).

La métrica de paridad es la RAZÓN corr/indep de cada lado: el contraste cancela
diferencias de modelo/discretización (fragilidad, GMPE, inversión EP) y aísla
el efecto de correlación, que es lo que `corr.rs` implementa. Se toleran ~pocos
% de ruido de Monte Carlo (dos RNG distintos, no hay paridad bit a bit posible).

Uso:
  cargo run --release --example corr_dump > /tmp/corr_dump.json
  ~/venvs/openquake/bin/python validation/openquake_spatial_correlation_parity.py /tmp/corr_dump.json
"""
import json
import math
import sys

import numpy
from scipy.linalg import cholesky
from scipy.special import ndtr

from openquake.hazardlib.gsim.boore_2014 import BooreEtAl2014
from openquake.hazardlib.imt import PGA


def mag_bins(src, dm):
    a, b, mmin, mmax = src["a"], src["b"], src["m_min"], src["m_max"]
    nu = 10 ** (a - b * mmin)
    beta = b * math.log(10)
    denom = 1 - math.exp(-beta * (mmax - mmin))
    n = int((mmax - mmin) / dm)
    out = []
    for i in range(n):
        lo = mmin + i * dm
        hi = min(lo + dm, mmax)
        mc = 0.5 * (lo + hi)
        p = (math.exp(-beta * (lo - mmin)) - math.exp(-beta * (hi - mmin))) / denom
        out.append((mc, nu * p))
    return out


def dist_km(p, q):
    latm = math.radians((p[1] + q[1]) / 2)
    dx = (q[0] - p[0]) * math.cos(latm) * 111.32
    dy = (q[1] - p[1]) * 111.32
    return math.hypot(dx, dy)


def hypo_km(src, site):
    latm = math.radians((src["lat"] + site[1]) / 2)
    dx = math.radians(site[0] - src["lon"]) * math.cos(latm) * 6371.0
    dy = math.radians(site[1] - src["lat"]) * 6371.0
    re = math.hypot(dx, dy)
    return math.hypot(re, src["depth_km"])


def gmpe_table(mags, dists, vs30):
    gsim = BooreEtAl2014()
    nb, ns = len(mags), len(dists)
    ctx = numpy.recarray(nb * ns, dtype=[(k, float) for k in ("mag", "rake", "rjb", "vs30", "z1pt0")])
    ctx.mag[:] = numpy.repeat(mags, ns)
    ctx.rake[:] = 0.0
    ctx.rjb[:] = numpy.tile(dists, nb)
    ctx.vs30[:] = vs30
    ctx.z1pt0[:] = -999.0
    mean = numpy.zeros((1, nb * ns)); sig = numpy.zeros((1, nb * ns))
    tau = numpy.zeros((1, nb * ns)); phi = numpy.zeros((1, nb * ns))
    gsim.compute(ctx, [PGA()], mean, sig, tau, phi)
    shp = (nb, ns)
    return mean[0].reshape(shp), tau[0].reshape(shp), phi[0].reshape(shp)


def make_elr(states, dr):
    def elr(pga):
        pe = [numpy.where(pga > 0, ndtr(numpy.log(numpy.maximum(pga, 1e-300) / th) / b), 0.0) for th, b in states]
        lr = (1 - pe[0]) * dr[0]
        for k in range(len(pe) - 1):
            lr += (pe[k] - pe[k + 1]) * dr[k + 1]
        lr += pe[-1] * dr[-1]
        return lr
    return elr


def montecarlo(bins, ln_med, tau, phi, chol, elr, value, years, rng):
    ns = ln_med.shape[1]
    mx = numpy.zeros(years)
    for j, (m, rate) in enumerate(bins):
        k = rng.poisson(rate * years)
        if k == 0:
            continue
        yr = rng.integers(0, years, size=k)
        eta = rng.standard_normal((k, 1))
        z = rng.standard_normal((k, ns))
        eps = z if chol is None else z @ chol.T
        pga = numpy.exp(ln_med[j] + eta * tau[j] + eps * phi[j])
        loss = (value * elr(pga)).sum(axis=1)
        numpy.maximum.at(mx, yr, loss)
    return numpy.sort(mx)[::-1]


def q(desc, t):
    n = len(desc)
    p = 1 - math.exp(-1 / t)
    pos = p * n - 0.5
    if pos <= 0:
        return desc[0]
    i = int(pos)
    return desc[-1] if i + 1 >= n else desc[i] * (1 - (pos - i)) + desc[i + 1] * (pos - i)


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else "/tmp/corr_dump.json"
    d = json.load(open(path))
    src = d["source"]
    dm, vs30, years, seed = d["dm"], d["vs30"], d["years"], d["seed"]
    b_jb = d["jb_range_km"]
    states = [tuple(s) for s in d["fragility"]["states"]]
    dr = d["fragility"]["damage_ratios"]
    value = 100_000.0
    elr = make_elr(states, dr)
    bins = mag_bins(src, dm)

    print("=" * 78)
    print("Paridad de correlación espacial intra-evento (Jayaram-Baker)")
    print("Rust fragility::corr (Correlated)  vs  Python/scipy Monte Carlo de referencia")
    print("Métrica: razón cola corr/indep en cada lado (cancela modelo/discretización)")
    print("=" * 78)

    for p in d["portfolios"]:
        sites = [tuple(s) for s in p["sites"]]
        dists = numpy.array([hypo_km(src, s) for s in sites])
        ln_med, tau, phi = gmpe_table(numpy.array([m for m, _ in bins]), dists, vs30)
        n = len(sites)
        R = numpy.array([[math.exp(-3 * dist_km(sites[i], sites[j]) / b_jb) for j in range(n)] for i in range(n)])
        chol = cholesky(R + 1e-10 * numpy.eye(n), lower=True)

        rng = numpy.random.default_rng(seed)
        mx_indep = montecarlo(bins, ln_med, tau, phi, None, elr, value, years, rng)
        rng = numpy.random.default_rng(seed)
        mx_corr = montecarlo(bins, ln_med, tau, phi, chol, elr, value, years, rng)

        print(f"\n### {p['name']}  span~{p['span_km']:.0f} km  N={n}  (rango JB = {b_jb} km)")
        print(f"{'T':>6} {'Rust corr/ind':>13} {'Py corr/ind':>12} {'Rust/Py':>9}")
        worst = 0.0
        for row in p["rp_table"]:
            t = row["rp"]
            rust = row["corr"] / row["indep"]
            oc, oi = q(mx_corr, t), q(mx_indep, t)
            py = oc / oi if oi else float("nan")
            cross = rust / py if py else float("nan")
            worst = max(worst, abs(cross - 1.0))
            print(f"{t:>6.0f} {rust:>13.3f} {py:>12.3f} {cross:>9.3f}")
        print(f"  |Rust/Py − 1| máx = {worst:.3f}")


if __name__ == "__main__":
    main()
