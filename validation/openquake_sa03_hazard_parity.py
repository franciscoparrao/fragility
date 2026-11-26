#!/usr/bin/env python3
"""Sección H de validation/README.md: peligro SA(0.3s) de asperity vs
OpenQuake hazardlib, y su efecto en el AAL de fragility.

Por qué: tras el fix de cola (F3) el AAL de las clases SA(0.3s) depende de la
cola alta de la curva SA(0.3s) de asperity, que nunca se había comparado
contra OpenQuake (asperity validó solo PGA, en Santiago).

Diseño (el mismo de asperity/validation/openquake_parity.py, ampliado):
- MISMAS fuentes: asperity/validation/data/ssm_chile.xml (subconjunto Chile
  del GEM SARA v1.0 que usa asperity_core::chile), mismas GMPEs (BSSA14 /
  Montalva17 SInter / SSlab), truncation_level=99 (asperity no trunca).
- Por componente (corteza / interfase / intraslab), en PGA y SA(0.3), para
  Santiago (vs30 500; reproduce la paridad PGA de asperity = chequeo del
  harness) y Valparaíso (vs30 600; sitio de F y del piloto).
- Grilla log 0.01-10 g, 31 niveles (la que dumpea examples/hazard_sa_dump.rs).
- AAL por unidad de valor por tipología GEM integrado EXACTAMENTE como
  loss::aal_from_curve (ELR en puntos medios + término de cola, dumpeadas por
  Rust) sobre la curva de asperity y sobre la de OQ, en el IM nativo de cada
  clase. Así la brecha de peligro se traduce a la cifra que importa.

Uso (venv ~/venvs/openquake; intraslab ~5+ min, lanzar con `correr`):
    cargo run --release -p fragility-core --example hazard_sa_dump > rust.json
    ~/venvs/openquake/bin/python validation/openquake_sa03_hazard_parity.py rust.json
"""
import json
import math
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
SSM_CHILE = HERE.parent.parent / "asperity" / "validation" / "data" / "ssm_chile.xml"
COMPONENTS = [
    ("crustal", "Active Shallow Crust"),
    ("interface", "Subduction Interface"),
    ("intraslab", "Subduction IntraSlab"),
]
IMTS = ["PGA", "SA(0.3)"]


def rate(poe):
    return [-math.log(1.0 - p) if p < 1.0 else float("inf") for p in poe]


def oq_curves(levels, sites):
    from openquake.hazardlib import nrml, sourceconverter
    from openquake.hazardlib.calc.hazard_curve import calc_hazard_curves
    from openquake.hazardlib.geo import Point
    from openquake.hazardlib.gsim.boore_2014 import BooreEtAl2014
    from openquake.hazardlib.gsim.montalva_2017 import (
        MontalvaEtAl2017SInter, MontalvaEtAl2017SSlab)
    from openquake.hazardlib.site import Site, SiteCollection

    conv = sourceconverter.SourceConverter(
        investigation_time=1.0, rupture_mesh_spacing=10.0,
        complex_fault_mesh_spacing=20.0, width_of_mfd_bin=0.1)
    t0 = time.time()
    groups = {g.trt: g for g in nrml.to_python(str(SSM_CHILE), conv)}
    print(f"[oq] ssm_chile.xml en {time.time()-t0:.0f}s: "
          + ", ".join(f"{k}={len(v)}" for k, v in groups.items()), flush=True)
    gsims = {"Active Shallow Crust": BooreEtAl2014(),
             "Subduction Interface": MontalvaEtAl2017SInter(),
             "Subduction IntraSlab": MontalvaEtAl2017SSlab()}
    names = list(sites)
    sitecol = SiteCollection([Site(Point(sites[n]["lon"], sites[n]["lat"]), vs30=sites[n]["vs30"])
                              for n in names])
    imtls = {imt: levels for imt in IMTS}
    out = {n: {imt: {} for imt in IMTS} for n in names}
    for comp, trt in COMPONENTS:
        t0 = time.time()
        pm = calc_hazard_curves([groups[trt]], sitecol, imtls, {trt: gsims[trt]},
                                truncation_level=99.0)
        print(f"[oq] {comp}: {time.time()-t0:.0f}s", flush=True)
        for k, n in enumerate(names):
            for imt in IMTS:
                out[n][imt][comp] = rate(list(pm[imt][k]))
    return out


def total(d):
    return [sum(v) for v in zip(*(d[c] for c, _ in COMPONENTS))]


def aal(frag, rates):
    """Idéntico a loss::aal_from_curve (ELR ya evaluada por Rust)."""
    s = sum(e * max(rates[i] - rates[i + 1], 0.0) for i, e in enumerate(frag["elr_mid"]))
    return s + frag["elr_last"] * max(rates[-1], 0.0)


def level_at(levels, curve, T):
    """Nivel con tasa 1/T, interpolación log-log."""
    y = 1.0 / T
    for i in range(len(levels) - 1):
        a, b = curve[i], curve[i + 1]
        if a >= y >= b and a > 0 and b > 0:
            f = (math.log(y) - math.log(a)) / (math.log(b) - math.log(a))
            return math.exp(math.log(levels[i]) + f * (math.log(levels[i + 1]) - math.log(levels[i])))
    return None


def main():
    rust = json.loads(Path(sys.argv[1]).read_text())
    levels = rust["levels"]
    oq = oq_curves(levels, rust["sites"])
    show = [i for i, l in enumerate(levels) if any(abs(l / x - 1) < 0.02 for x in
            (0.05, 0.1, 0.2, 0.5, 1.0, 1.585, 2.512, 3.981, 6.31))]
    result = {"levels": levels, "sites": {}}
    for site, sd in rust["sites"].items():
        result["sites"][site] = {}
        for imt in IMTS:
            asp = {c: sd[imt][c] for c, _ in COMPONENTS}
            o = oq[site][imt]
            asp["total"], o["total"] = total(asp), total(o)
            print(f"\n=== {site} (vs30 {sd['vs30']}) — {imt}: OQ/asperity por componente ===")
            print(f"{'g':>7} " + " ".join(f"{c:>10}" for c in ["crustal", "interface", "intraslab", "total"])
                  + f" {'λ asp tot':>10} {'λ OQ tot':>10}")
            for i in show:
                rs = [o[c][i] / asp[c][i] if asp[c][i] > 0 else float("nan")
                      for c in ["crustal", "interface", "intraslab", "total"]]
                print(f"{levels[i]:>7.3f} " + " ".join(f"{r:>10.3f}" for r in rs)
                      + f" {asp['total'][i]:>10.3e} {o['total'][i]:>10.3e}")
            rp = {}
            for T in (475, 2475):
                a, b = level_at(levels, asp["total"], T), level_at(levels, o["total"], T)
                rp[T] = (a, b)
                print(f"  T={T}: asperity {a:.3f} g, OQ {b:.3f} g, Δ {100*(a/b-1):+.1f}%")
            result["sites"][site][imt] = {"asperity": asp, "openquake": o,
                                          "return_level_g": {str(k): v for k, v in rp.items()}}
        print(f"\n=== {site}: AAL por unidad de valor (IM nativo de la clase, kernel aal_from_curve) ===")
        print(f"{'tipología':10} {'IM':8} {'AAL asperity':>13} {'AAL OQ':>13} {'asp/OQ':>8}")
        rows = []
        for t, fr in rust["fragility"].items():
            a = aal(fr, result["sites"][site][fr["im"]]["asperity"]["total"])
            b = aal(fr, result["sites"][site][fr["im"]]["openquake"]["total"])
            rows.append({"typology": t, "im": fr["im"], "aal_asperity": a, "aal_openquake": b, "ratio": a / b})
            print(f"{t:10} {fr['im']:8} {a:>13.4e} {b:>13.4e} {a/b:>8.3f}")
        result["sites"][site]["aal"] = rows
    out = HERE / "openquake_sa03_hazard_parity_result.json"
    out.write_text(json.dumps(result, indent=1))
    print(f"\nresultado → {out}")


if __name__ == "__main__":
    main()
