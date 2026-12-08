"""Fast spectral bin microphysics (ptype = 60;  src/mp_fsbm.F,
src/module_mp_fast_sbm.F, WRF FSBM-2).

  python test_fsbm.py <test> ...      (or "all")

The default supercell (run/namelist.input:  60 x 60 x 40, dx = 2 km),
short runs.

  off      ptype = 5 (Morrison) and 27 (NSSL):  identical to the code
           before the port ($BASE/build_serial/run/cm1.exe)
  run      ptype = 60, 30 min:  runs;  hydrometeors, rain, extremes
  water    total water (vapor + condensate + surface rain) conserved
           (no surface fluxes, periodic lateral boundaries)
  np       ptype = 60 on 1 and 4 processors:  identical
  rst      ptype = 60 restarted at 10 min (binary and netCDF):  identical
  graupel  sbm_hail = 0 (graupel):  runs
"""
import os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rt import run, compare, ROOT, RUNS, RUN

SER = os.path.join(ROOT, "build_serial/run/cm1.exe")
MPI = os.path.join(ROOT, "build_mpi/run/cm1.exe")
BASE = os.environ.get("BASE", "")
S = dict(ptype=60, timax=1800.0, tapfrq=600.0, output_format=2, statfrq=60.0)


def nml(tag, extra):
    """namelist with an &sbm_params group"""
    p = os.path.join(RUNS, "namelist.fsbm_%s" % tag)
    os.makedirs(RUNS, exist_ok=True)
    text = open(os.path.join(RUN, "namelist.input")).read()
    text += "\n &sbm_params\n" + "".join(" %s = %s,\n" % kv for kv in extra.items()) + " /\n"
    open(p, "w").write(text)
    return p


def go(name, s, np_=1, restart_from=None, sbm=None):
    exe = MPI if np_ > 1 else SER
    if np_ > 1:
        os.environ["OMPI_MCA_rmaps_base_oversubscribe"] = "1"
    return run(name, exe, s, np=np_, restart_from=restart_from,
               namelist=nml(name, sbm) if sbm else None, timeout=4 * 3600)


def fields(name, k):
    import netCDF4
    return netCDF4.Dataset(os.path.join(RUNS, name, "cm1out_t%06d.nc" % k))


def summary(name, k):
    d = fields(name, k)
    out = []
    for v in ("qc", "qr", "qi", "qs", "qg"):
        a = np.asarray(d[v][0])
        out.append("%s max %.2e" % (v, a.max()))
    w = np.asarray(d["w"][0])
    rain = np.asarray(d["rain"][0]) if "rain" in d.variables else np.zeros(1)
    print("  t=%5.0f s:  %s;  w %.1f..%.1f m/s;  rain max %.2f cm;  NaN %s" % (
        float(d["time"][0]), ", ".join(out), w.min(), w.max(), rain.max(),
        any(np.isnan(np.asarray(d[v][0])).any() for v in ("qc", "qr", "w", "th"))))


def t_off():
    exe0 = os.path.join(BASE, "build_serial/run/cm1.exe")
    for p in (5, 27):
        s = dict(ptype=p, timax=900.0, tapfrq=900.0, output_format=2)
        run("fsbm_off%d" % p, SER, s)
        run("fsbm_off%d_base" % p, exe0, s)
        w = compare("fsbm_off%d" % p, "fsbm_off%d_base" % p, "cm1out_t000002.nc")
        print("  ptype = %d vs before:  %s" % (p, "IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))


def t_run():
    go("fsbm_run", S)
    for k in (2, 3, 4):
        summary("fsbm_run", k)


def t_water(ptype=60, name="fsbm_water"):
    # periodic domain, no surface fluxes:  vapor + condensate (bulk sums)
    # + accumulated rain is constant (rigid walls with the supercell's mean
    # wind give 35% supersaturation at the walls on the first step)
    s = dict(S, ptype=ptype, wbc=1, ebc=1, sbc=1, nbc=1, isfcflx=0, sfcmodel=0,
             output_rho=1, timax=1800.0, tapfrq=300.0)
    go(name, s)
    # weighted by the base-state density (CM1 advects rho0*q), taken from a
    # corner column at t = 0 (horizontally uniform, far from the bubble)
    rho = np.asarray(fields(name, 1)["rho"][0])[:, 0:1, 0:1]
    tot = []
    for k in range(1, 8):
        d = fields(name, k)
        q = sum(np.asarray(d[v][0]) for v in ("qv", "qc", "qr", "qi", "qs", "qg", "qhl") if v in d.variables)
        zf = np.asarray(d["zf"][:]) * 1000.0
        dz = np.diff(zf)[:, None, None]
        dx = 2000.0
        rain = np.asarray(d["rain"][0]) * 10.0            # cm -> kg/m2
        mass = (rho * q * dz).sum() * dx * dx + rain.sum() * dx * dx
        tot.append(mass)
    tot = np.array(tot)
    print("  ptype %d total water (kg):  " % ptype + "  ".join("%.6e" % m for m in tot) +
          "   relative change %.2e" % ((tot.max() - tot.min()) / tot[0]))


def t_np():
    s = dict(S, timax=600.0, tapfrq=300.0)
    go("fsbm_np1", s)
    go("fsbm_np4", s, np_=4)
    w = max(compare("fsbm_np1", "fsbm_np4", "cm1out_t%06d.nc" % k, quiet=True) for k in (2, 3))
    print("  1 vs 4 processors:  %s" % ("IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))


def t_rst():
    for fmt in (1, 2):
        s = dict(S, timax=1200.0, tapfrq=600.0, rstfrq=600.0, restart_format=fmt)
        go("fsbm_full%d" % fmt, s)
        go("fsbm_rst%d" % fmt, dict(s, irst=1, rstnum=1, restart_reset_frqtim=False),
           restart_from="fsbm_full%d" % fmt)
        w = compare("fsbm_full%d" % fmt, "fsbm_rst%d" % fmt, "cm1out_t000003.nc")
        print("  restart (restart_format=%d):  %s" % (fmt, "IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))


def t_graupel():
    go("fsbm_graupel", dict(S, timax=1200.0), sbm=dict(sbm_hail=0))
    summary("fsbm_graupel", 3)


def t_water5():
    # the same with Morrison (ptype = 5), for reference
    t_water(5, "fsbm_water5")


tests = dict(off=t_off, run=t_run, water=t_water, water5=t_water5, np=t_np, rst=t_rst, graupel=t_graupel)

if __name__ == "__main__":
    names = sys.argv[1:] or ["all"]
    if names == ["all"]:
        names = list(tests)
    for n in names:
        print("==== %s" % n)
        tests[n]()
