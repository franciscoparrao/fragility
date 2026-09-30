#!/usr/bin/env python3
"""MEDICIÓN (no validación): ¿cuánto engorda la cola de pérdida de cartera la
correlación espacial intra-evento (Jayaram-Baker) que `fragility` NO modela?

fragility asume el término intra-evento INDEPENDIENTE por activo y lo promedia
(LLN) — documentado en `ep.rs`. La validación event-based (sección D del
README) confirmó que eso converge al event-based CUANDO el intra es
independiente. Pero el intra real está espacialmente correlacionado: activos
cercanos se sacuden juntos DENTRO de un evento, lo que reduce la
diversificación y engorda la cola. Este script mide ese efecto ANTES de
decidir si vale la pena implementar una tercera `EventLossMode` (que rompería
la forma cerrada de la ELT — cambio arquitectónico grande).

Diseño: fuente puntual + BSSA14 (mismo que la validación event-based), dos
carteras de igual N y valor pero distinta EXTENSIÓN:
  - COMPACTA  (~4 km): dentro del rango JB de PGA (b≈8.5 km) → intra muy
    correlacionado.
  - DISPERSA (~60 km): mucho mayor que b → intra casi independiente (donde la
    suposición actual de fragility es válida).

Para cada cartera se computan las curvas EP con:
  A. analítica fragility (intra independiente, forma cerrada — el modelo ACTUAL)
  B. Monte Carlo intra INDEPENDIENTE (debe coincidir con A — control)
  C. Monte Carlo intra CORRELACIONADO Jayaram-Baker (la "verdad" que falta)

El gap C vs A es el tamaño del efecto no modelado. Rango de correlación desde
la MISMA fórmula que usa tremor (`jayaram_baker_range_km`, PGA no-clusterizado).

Uso: ~/venvs/openquake/bin/python validation/measure_spatial_correlation.py
"""
import math

import numpy
from scipy.linalg import cholesky
from scipy.special import ndtr

from openquake.hazardlib.gsim.boore_2014 import BooreEtAl2014
from openquake.hazardlib.imt import PGA

YEARS = 400_000
SEED = 20260721
RP = [50, 100, 200, 500, 1000]

# Fuente puntual + G-R (idéntica a examples/eb_dump.rs).
SRC = dict(lon=-71.0, lat=-33.0, depth=20.0, a=4.0, b=1.0, m_min=5.0, m_max=7.5)
DM = 0.1
VS30 = 600.0
# Fragilidad demo (FragilityModel::demo()).
STATES = [(0.10, 0.6), (0.20, 0.6), (0.40, 0.6), (0.80, 0.6)]
DR = [0.0, 0.02, 0.10, 0.50, 1.0]
VALUE = 100_000.0
N = 100

# Rango de correlación JB para PGA no-clusterizado — MISMA fórmula que
# tremor::shakemap::jayaram_baker_range_km(0.0, false) = 8.5 + 17.2*0 = 8.5 km.
JB_RANGE_KM = 8.5


def mag_bins():
    a, b, mmin, mmax = SRC["a"], SRC["b"], SRC["m_min"], SRC["m_max"]
    nu = 10 ** (a - b * mmin)
    beta = b * math.log(10)
    denom = 1 - math.exp(-beta * (mmax - mmin))
    n = int((mmax - mmin) / DM)
    out = []
    for i in range(n):
        lo = mmin + i * DM
        hi = min(lo + DM, mmax)
        mc = 0.5 * (lo + hi)
        p = (math.exp(-beta * (lo - mmin)) - math.exp(-beta * (hi - mmin))) / denom
        out.append((mc, nu * p))
    return out


def grid_portfolio(extent_deg):
    """N activos en una grilla cuadrada de lado `extent_deg`, centrada al este
    de la fuente."""
    side = int(math.ceil(math.sqrt(N)))
    pts = []
    step = extent_deg / max(side - 1, 1)
    for i in range(side):
        for j in range(side):
            if len(pts) == N:
                break
            lon = -70.5 + step * (i - side / 2)
            lat = -33.0 + step * (j - side / 2)
            pts.append((lon, lat))
    return pts[:N]


def dist_km(p, q):
    # 111.32 km/GRADO ya incluye la conversión a radianes — la diferencia de
    # lon/lat va en GRADOS (no en radianes) al multiplicar por 111.32.
    latm = math.radians((p[1] + q[1]) / 2)
    dx = (q[0] - p[0]) * math.cos(latm) * 111.32
    dy = (q[1] - p[1]) * 111.32
    return math.hypot(dx, dy)


def hypo_km(site):
    latm = math.radians((SRC["lat"] + site[1]) / 2)
    dx = math.radians(site[0] - SRC["lon"]) * math.cos(latm) * 6371.0
    dy = math.radians(site[1] - SRC["lat"]) * 6371.0
    re = math.hypot(dx, dy)
    return math.hypot(re, SRC["depth"])


def gmpe_table(mags, dists):
    gsim = BooreEtAl2014()
    nb, ns = len(mags), len(dists)
    ctx = numpy.recarray(nb * ns, dtype=[(k, float) for k in ("mag", "rake", "rjb", "vs30", "z1pt0")])
    ctx.mag[:] = numpy.repeat(mags, ns)
    ctx.rake[:] = 0.0
    ctx.rjb[:] = numpy.tile(dists, nb)
    ctx.vs30[:] = VS30
    ctx.z1pt0[:] = -999.0
    mean = numpy.zeros((1, nb * ns)); sig = numpy.zeros((1, nb * ns))
    tau = numpy.zeros((1, nb * ns)); phi = numpy.zeros((1, nb * ns))
    gsim.compute(ctx, [PGA()], mean, sig, tau, phi)
    shp = (nb, ns)
    return mean[0].reshape(shp), tau[0].reshape(shp), phi[0].reshape(shp)


def elr(pga):
    pe = [numpy.where(pga > 0, ndtr(numpy.log(numpy.maximum(pga, 1e-300) / th) / b), 0.0) for th, b in STATES]
    lr = (1 - pe[0]) * DR[0]
    for k in range(len(pe) - 1):
        lr += (pe[k] - pe[k + 1]) * DR[k + 1]
    lr += pe[-1] * DR[-1]
    return lr


# --- Gauss-Hermite 13 nodos (mismos que fragility) para la analítica.
GH = numpy.polynomial.hermite_e.hermegauss(13)
GHz, GHw = GH[0], GH[1] / GH[1].sum()


def elr_lognormal(ln_med, sigma):
    """E[LR] con IM lognormal de mediana exp(ln_med) y dispersión sigma — forma
    cerrada, réplica de FragilityModel::expected_loss_ratio_lognormal."""
    pe = [ndtr((ln_med - math.log(th)) / math.sqrt(b * b + sigma * sigma)) for th, b in STATES]
    lr = (1 - pe[0]) * DR[0]
    for k in range(len(pe) - 1):
        lr += (pe[k] - pe[k + 1]) * DR[k + 1]
    lr += pe[-1] * DR[-1]
    return lr


def analytic_elt(bins, ln_med, tau, phi):
    """ELT analítica de fragility (InterEvent): por bin, 13 sub-eventos (nodos
    η); pérdida = Σ_activos value·E_ε[LR | η_k] (intra INDEPENDIENTE, LLN)."""
    events = []
    for j, (m, rate) in enumerate(bins):
        for z, w in zip(GHz, GHw):
            loss = 0.0
            for i in range(ln_med.shape[1]):
                loss += VALUE * elr_lognormal(ln_med[j, i] + z * tau[j, i], phi[j, i])
            events.append((rate * w, loss))
    return events


def montecarlo(bins, ln_med, tau, phi, chol, rng):
    """MC event-based. `chol`=None → intra independiente; si no, ε = chol·z
    (correlación Jayaram-Baker). Devuelve (annual_agg desc, annual_max desc)."""
    ns = ln_med.shape[1]
    agg = numpy.zeros(YEARS); mx = numpy.zeros(YEARS)
    for j, (m, rate) in enumerate(bins):
        k = rng.poisson(rate * YEARS)
        if k == 0:
            continue
        yr = rng.integers(0, YEARS, size=k)
        eta = rng.standard_normal((k, 1))
        z = rng.standard_normal((k, ns))
        eps = z if chol is None else z @ chol.T
        pga = numpy.exp(ln_med[j] + eta * tau[j] + eps * phi[j])
        loss = (VALUE * elr(pga)).sum(axis=1)
        numpy.add.at(agg, yr, loss)
        numpy.maximum.at(mx, yr, loss)
    return numpy.sort(agg)[::-1], numpy.sort(mx)[::-1]


def q(desc, t):
    n = len(desc)
    p = 1 - math.exp(-1 / t)
    pos = p * n - 0.5
    if pos <= 0:
        return None
    i = int(pos)
    return desc[-1] if i + 1 >= n else desc[i] * (1 - (pos - i)) + desc[i + 1] * (pos - i)


def oep_from_elt(elt, t):
    ev = sorted(((l, r) for r, l in elt if l > 0), key=lambda x: -x[0])
    acc, cum = 0.0, []
    for l, r in ev:
        acc += r; cum.append((l, acc))
    tgt = 1 / t
    if not cum or tgt < cum[0][1]:
        return None
    for k in range(len(cum)):
        if cum[k][1] >= tgt:
            if k == 0:
                return cum[0][0]
            l0, r0 = cum[k - 1]; l1, r1 = cum[k]
            if r0 <= 0 or l0 <= 0 or l1 <= 0 or r0 == r1:
                return l1
            f = (math.log(tgt) - math.log(r0)) / (math.log(r1) - math.log(r0))
            return math.exp(math.log(l0) + f * (math.log(l1) - math.log(l0)))
    return None


def run(name, extent_deg):
    sites = grid_portfolio(extent_deg)
    dists = numpy.array([hypo_km(s) for s in sites])
    span = max(dist_km(sites[0], s) for s in sites)
    bins = mag_bins()
    ln_med, tau, phi = gmpe_table(numpy.array([m for m, _ in bins]), dists)

    # matriz de correlación JB + Cholesky (una vez).
    n = len(sites)
    R = numpy.array([[math.exp(-3 * dist_km(sites[i], sites[j]) / JB_RANGE_KM) for j in range(n)] for i in range(n)])
    chol = cholesky(R + 1e-10 * numpy.eye(n), lower=True)

    elt = analytic_elt(bins, ln_med, tau, phi)
    aal = sum(r * l for r, l in elt)
    rng = numpy.random.default_rng(SEED)
    _, mx_indep = montecarlo(bins, ln_med, tau, phi, None, rng)
    rng = numpy.random.default_rng(SEED)
    _, mx_corr = montecarlo(bins, ln_med, tau, phi, chol, rng)

    print(f"\n### Cartera {name}: extensión ~{span:.0f} km  (rango JB PGA = {JB_RANGE_KM} km), N={n}")
    print(f"AAL analítica {aal:,.1f}")
    print(f"{'T':>6}  {'OEP analítica':>13}  {'MC indep':>11}  {'MC corr JB':>11}   {'corr/analít':>11}")
    for t in RP:
        oa = oep_from_elt(elt, t)
        oi = q(mx_indep, t)
        oc = q(mx_corr, t)
        ratio = oc / oa if (oa and oc) else float("nan")
        print(f"{t:>6}  {oa:13,.0f}  {oi:11,.0f}  {oc:11,.0f}   {ratio:11.2f}")


def main():
    print("=" * 74)
    print("Efecto de la correlación espacial intra-evento (Jayaram-Baker) en la cola")
    print("A: analítica fragility (intra indep) | B: MC indep (control) | C: MC corr JB")
    print("=" * 74)
    run("COMPACTA", 0.04)   # ~4 km, dentro del rango JB
    run("DISPERSA", 0.55)   # ~60 km, mucho mayor que el rango JB


if __name__ == "__main__":
    main()
