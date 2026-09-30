#!/usr/bin/env python3
"""Ajusta (θ, β) lognormales y razones de daño desde el modelo GEM global.

Fuente: Martins L. & Silva V. (2021) "Development of a fragility and
vulnerability model for global seismic risk analyses", Bulletin of Earthquake
Engineering 19:6719-6745 — datos del repositorio oficial de los autores
(github.com/lmartins88/global_fragility_vulnerability, CC BY-SA 4.0; copia
local de las 6 clases usadas en `validation/data/gem_fragility/`). Es el
modelo de fragilidad del riesgo global de GEM, sucesor del modelo SARA
(Villar-Vega et al. 2017) para Sudamérica — la misma familia que la zonación
sísmica de `asperity`.

Qué hace:
1. Por clase y estado de daño: regresión probit (ln PGA vs Φ⁻¹(P)) sobre la
   curva discreta P(DS≥k | PGA) → (θ mediana en g, β sigma-ln). Reporta el
   error máximo del ajuste (las curvas GEM son casi-lognormales: <2-3%).
2. Razones de daño por clase: mínimos cuadrados de
   LR(pga) = Σ_k dr_k·P(DS=k | pga) usando la curva de vulnerabilidad
   OFICIAL de la misma clase (mismo repo) — así las dr son exactamente las
   implícitas en el modelo GEM, no un supuesto nuestro.
3. Verificación end-to-end: reconstruye la vulnerabilidad con (θ, β, dr)
   ajustados y reporta el error contra la curva oficial.
4. Emite el bloque Rust para `FragilitySet::gem_chile()`.

Solo stdlib. Uso: python3 validation/reference/fit_gem_fragility.py
"""
import csv
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data" / "gem_fragility"

# Tipología fragility → clase GEM (taxonomía GEM Building Taxonomy v3):
# la elección por tipología chilena está documentada en fragility.rs.
CLASSES = {
    "rc": "CR_LWAL-DUM_H2",
    "masonry": "MCF_LWAL-DUL_H1",
    "timber": "W_LFM-DUL_H1",
    "light": "W-WWD_LWAL-DNO_H1",
    "adobe": "MUR-ADO_LWAL-DNO_H1",
    # precarious: la taxonomía GEM no tiene clase "materiales de desecho";
    # W-WWD (ultra-liviana tipo quincha) es la más cercana físicamente a
    # lata/cartón/mediagua. Se evaluó MUR_LWAL-DNO_H1 (albañilería no
    # reforzada) pero resulta MENOS frágil que adobe (θ_slight 0.40 vs 0.25 g)
    # — habría invertido el ordenamiento de vulnerabilidad. El stock precario
    # es 0.2%% de las viviendas (0.02%% del valor): sin efecto de cartera.
    "precarious": "W-WWD_LWAL-DNO_H1",
}
STATES = ["Slight_damage", "Moderate_damage", "Extensive_damage", "Complete_damage"]


def probit(p):
    """Φ⁻¹(p) — inversa de la normal estándar (Acklam/Beasley-Springer)."""
    if not 0.0 < p < 1.0:
        raise ValueError(p)
    # Aproximación racional de Acklam (error < 1.15e-9).
    a = [-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
         1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00]
    b = [-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
         6.680131188771972e+01, -1.328068155288572e+01]
    c = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
         -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00]
    d = [7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00,
         3.754408661907416e+00]
    plow, phigh = 0.02425, 1 - 0.02425
    if p < plow:
        q = math.sqrt(-2 * math.log(p))
        return (((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) / ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1)
    if p > phigh:
        q = math.sqrt(-2 * math.log(1 - p))
        return -(((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) / ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1)
    q = p - 0.5
    r = q * q
    return (((((a[0]*r+a[1])*r+a[2])*r+a[3])*r+a[4])*r+a[5])*q / (((((b[0]*r+b[1])*r+b[2])*r+b[3])*r+b[4])*r+1)


def normal_cdf(z):
    return 0.5 * (1.0 + math.erf(z / math.sqrt(2.0)))


def read_csv(path):
    with open(path) as f:
        rows = list(csv.reader(f))
    header, data = rows[0], [[float(x) for x in r] for r in rows[1:]]
    return header, data


def fit_lognormal(pgas, probs):
    """Regresión lineal de Φ⁻¹(P) vs ln(pga): pendiente=1/β, intercepto=-lnθ/β."""
    xs, ys = [], []
    for pga, p in zip(pgas, probs):
        if 1e-4 < p < 1 - 1e-4:
            xs.append(math.log(pga))
            ys.append(probit(p))
    n = len(xs)
    assert n >= 5, f"muy pocos puntos utilizables ({n})"
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    slope = sxy / sxx
    inter = my - slope * mx
    beta = 1.0 / slope
    theta = math.exp(-inter * beta)
    # Error máximo del ajuste sobre TODOS los puntos.
    err = max(
        abs(normal_cdf((math.log(pga / theta)) / beta) - p)
        for pga, p in zip(pgas, probs)
    )
    return theta, beta, err


def lstsq_damage_ratios(pgas, pe_cols, lr):
    """Mínimos cuadrados: LR = Σ dr_k · P(DS=k) con P(DS=k)=Pk−Pk+1 (k=1..3),
    P(DS=4)=P4. dr_none=0 fijo. Sistema 4x4 normal equations, stdlib."""
    # matriz X: columnas = prob de ESTAR en cada estado 1..4
    X = []
    for i in range(len(pgas)):
        p = [pe_cols[k][i] for k in range(4)]
        X.append([p[0] - p[1], p[1] - p[2], p[2] - p[3], p[3]])
    # normal equations XtX dr = Xt lr
    XtX = [[sum(X[i][a] * X[i][b] for i in range(len(X))) for b in range(4)] for a in range(4)]
    Xty = [sum(X[i][a] * lr[i] for i in range(len(X))) for a in range(4)]
    # eliminación gaussiana
    M = [row[:] + [Xty[a]] for a, row in enumerate(XtX)]
    for col in range(4):
        piv = max(range(col, 4), key=lambda r: abs(M[r][col]))
        M[col], M[piv] = M[piv], M[col]
        for r in range(4):
            if r != col and M[col][col] != 0:
                f = M[r][col] / M[col][col]
                M[r] = [M[r][j] - f * M[col][j] for j in range(5)]
    dr = [M[k][4] / M[k][k] for k in range(4)]
    return dr


def main():
    print(f"{'tipología':11} {'clase GEM':22} {'estado':10} {'θ (g)':>8} {'β':>6} {'err_max':>8}")
    rust = []
    for typ, cls in CLASSES.items():
        fh, fdata = read_csv(DATA / f"frag_{cls}.csv")
        assert fh[1:] == STATES, fh
        pgas = [r[0] for r in fdata]
        pe_cols = [[r[k + 1] for r in fdata] for k in range(4)]

        params = []
        for k, state in enumerate(STATES):
            theta, beta, err = fit_lognormal(pgas, pe_cols[k])
            params.append((theta, beta))
            print(f"{typ:11} {cls:22} {state.split('_')[0]:10} {theta:8.4f} {beta:6.3f} {err:8.4f}")

        # razones de daño implícitas en la vulnerabilidad oficial de la clase
        vh, vdata = read_csv(DATA / f"vuln_{cls}.csv")
        lr = [r[1] for r in vdata]
        assert len(lr) == len(pgas)
        dr = lstsq_damage_ratios(pgas, pe_cols, lr)

        # verificación end-to-end: (θ,β,dr) ajustados vs vulnerabilidad oficial
        errs = []
        for i, pga in enumerate(pgas):
            pe = [normal_cdf(math.log(pga / t) / b) for t, b in params]
            rec = (pe[0] - pe[1]) * dr[0] + (pe[1] - pe[2]) * dr[1] + (pe[2] - pe[3]) * dr[2] + pe[3] * dr[3]
            errs.append(abs(rec - lr[i]))
        print(f"{'':11} dr = {[round(x, 4) for x in dr]}  err vuln: max={max(errs):.4f} medio={sum(errs)/len(errs):.4f}")

        ths = ", ".join(f"({t:.4f}, {b:.3f})" for t, b in params)
        drs = ", ".join(f"{max(0.0, min(1.0, x)):.4f}" for x in dr)
        rust.append(
            f'        // {cls} (fit {typ}): err_frag<{max(fit_lognormal(pgas, pe_cols[k])[2] for k in range(4)):.3f}\n'
            f"        set.set(Typology::{typ.capitalize().replace('Rc', 'Rc')}, FragilityModel {{\n"
            f"            states: vec![{ths}],\n"
            f"            damage_ratios: vec![0.0, {drs}],\n"
            f"        }});"
        )

    print("\n// --- bloque Rust para FragilitySet::gem_chile() ---")
    for r in rust:
        print(r)


if __name__ == "__main__":
    main()
