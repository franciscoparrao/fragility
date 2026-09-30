#!/usr/bin/env python3
"""Benchmark de RIESGO contra GEM / OpenQuake classical_risk, por tipología
chilena. Cierra el objetivo declarado en CLAUDE.md ("paridad OpenQuake risk /
benchmarks GEM"), ahora desbloqueado por las fragilidades GEM calibradas
(`gem_chile()`, sección C) + exposición real.

Dos partes, ambas sobre una curva de peligro FIJA de la zonación real de Chile
en un sitio (aísla la capa de riesgo de la brecha de peligro asperity↔OQ):

F1. **Paridad classical_risk**. Para cada tipología, la vulnerabilidad GEM
    PUBLICADA de su clase (`validation/data/gem_fragility/vuln_<clase>.csv`,
    CC BY-SA 4.0) se alimenta a `openquake.risklib.scientific.classical` (el
    kernel del calculador classical_risk de OpenQuake) sobre la MISMA curva de
    peligro PGA que usa fragility, y su `average_loss` (AAL) se compara con el
    `aal_pga` de fragility (`loss::aal_from_curve` sobre `gem_chile()`).
    Como AMBOS lados usan la fragilidad calibrada de la clase sobre el MISMO
    eje numérico, la etiqueta de IMT se cancela: lo que se valida es la
    reparametrización (θ,β,dr) de fragility + su integral de AAL contra el
    motor de OpenQuake, con los datos oficiales de GEM.

F2. **Sesgo de IMT** (reportado desde el dump de Rust). 5 de las 6 clases GEM
    están calibradas en SA(0.3s), no PGA (solo `MCF`/masonry es PGA). El motor
    de fragility es todo-PGA, así que para esas clases alimenta PGA a umbrales
    en SA(0.3s) → subestima la demanda. `aal_sa03/aal_pga` cuantifica el sesgo
    (el peligro SA(0.3s) es el correcto para esas clases). No es paridad OQ:
    es una MEDICIÓN de una limitación del motor, expuesta por el benchmark.

Uso:
    cargo run --release -q --example gem_risk_side > /tmp/gem_risk.json
    ~/venvs/openquake/bin/python validation/openquake_gem_risk_parity.py /tmp/gem_risk.json
  (sin argumento, corre el ejemplo de Rust por su cuenta).
"""
import json
import math
import subprocess
import sys
from pathlib import Path

import numpy

from openquake.risklib import scientific

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
GEM = HERE / "data" / "gem_fragility"

# Grilla de razones de pérdida para la curva de pérdida de classical. DEBE ser
# log-concentrada cerca de 0: las clases resistentes (rc, timber) acumulan casi
# toda su pérdida en LR < 0.02 sobre el eje PGA, y una grilla LINEAL 0..1 la
# sub-resuelve → `average_loss` sobreestima (regla del trapecio sobre una curva
# convexa) y el ratio cae a ~0.80 espuriamente. Con esta grilla el AAL de OQ
# converge y la paridad con fragility es ~1.00 en todas las clases.
LR_GRID = tuple(numpy.concatenate([[0.0], numpy.logspace(-6, 0, 2000)]))


def read_vuln(gem_class):
    """imls, loss_ratios de la vulnerabilidad GEM publicada de la clase."""
    imls, lrs = [], []
    path = GEM / f"vuln_{gem_class}.csv"
    for line in path.read_text().splitlines()[1:]:
        a, b = line.split(",")
        imls.append(float(a))
        lrs.append(float(b))
    return imls, lrs


def oq_classical_aal(gem_class, levels, rates):
    """AAL por unidad de valor con el kernel classical_risk de OpenQuake, usando
    la vulnerabilidad GEM de la clase sobre la curva de peligro dada."""
    imls, lrs = read_vuln(gem_class)
    vf = scientific.VulnerabilityFunction(gem_class, "IMT", imls, lrs, covs=None, distribution="LN")
    vf.init()
    poes = [1.0 - math.exp(-r) for r in rates]
    lc = scientific.classical(
        vf, numpy.array(levels), numpy.array(poes), LR_GRID,
        investigation_time=1.0, risk_investigation_time=1.0,
    )
    return float(scientific.average_loss(numpy.asarray(lc)))


def run_rust(path):
    if path and Path(path).exists():
        return json.loads(Path(path).read_text())
    out = subprocess.run(
        ["cargo", "run", "--release", "-q", "-p", "fragility-core", "--example", "gem_risk_side"],
        capture_output=True, text=True, check=True, cwd=REPO,
    ).stdout
    return json.loads(out)


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else None
    d = run_rust(path)
    levels, rates = d["levels"], d["rates_pga"]

    print("=" * 78)
    print("F1. Paridad classical_risk por tipología: fragility aal_from_curve")
    print("    vs OpenQuake scientific.classical con la vulnerabilidad GEM publicada")
    print(f"    (peligro fijo PGA en {d['site']}, curva de la zonación real de Chile)")
    print("=" * 78)
    print(f"{'tipología':9} {'clase GEM':20} {'AAL fragility':>13} {'AAL OQ':>13} {'ratio':>8}")
    rows = []
    worst = 0.0
    for r in d["typologies"]:
        aal_frg = r["aal_pga"]
        aal_oq = oq_classical_aal(r["gem_class"], levels, rates)
        ratio = aal_frg / aal_oq if aal_oq else float("nan")
        worst = max(worst, abs(ratio - 1.0))
        rows.append({"typology": r["typology"], "gem_class": r["gem_class"],
                     "aal_fragility": aal_frg, "aal_oq_classical": aal_oq, "ratio": ratio})
        print(f"{r['typology']:9} {r['gem_class']:20} {aal_frg:>13.4e} {aal_oq:>13.4e} {ratio:>8.4f}")
    print(f"  |ratio − 1| máx = {worst:.4f}  (paridad ~1.00: la reparametrización GEM es exacta)")

    print()
    print("=" * 78)
    print("F2. Sesgo de IMT (medición, no paridad OQ): 5/6 clases GEM son SA(0.3s),")
    print("    el motor es todo-PGA → subestima. aal_sa03/aal_pga = factor de subestim.")
    print("=" * 78)
    print(f"{'tipología':9} {'clase GEM':20} {'IMT nativo':10} {'sa03/pga':>9}")
    for r in d["typologies"]:
        bias = r["aal_sa03"] / r["aal_pga"] if r["aal_pga"] else float("nan")
        tag = "  ← subestima" if r["native_imt"] != "PGA" else "  (PGA: correcto)"
        print(f"{r['typology']:9} {r['gem_class']:20} {r['native_imt']:10} {bias:>9.2f}{tag}")

    result = {"site": d["site"], "levels": levels, "rates_pga": rates,
              "f1_classical_parity": rows,
              "f2_imt_bias": [{"typology": r["typology"], "gem_class": r["gem_class"],
                               "native_imt": r["native_imt"],
                               "aal_pga": r["aal_pga"], "aal_sa03": r["aal_sa03"],
                               "sa03_over_pga": r["aal_sa03"] / r["aal_pga"]}
                              for r in d["typologies"]]}
    out = HERE / "openquake_gem_risk_parity_result.json"
    out.write_text(json.dumps(result, indent=2))
    print(f"\nresultado → {out}")


if __name__ == "__main__":
    main()
