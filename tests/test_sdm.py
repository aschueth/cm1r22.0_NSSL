"""Super-droplet method (ptype = 70;  src/mp_sdm.F, SCALE-SDM 0.2.5-2.2.2).

  python test_sdm.py <test> ...      (or "all")

A 2-D cumulus (x-z, dx = dz = 125 m, periodic in x) in the sounding of
Shima et al. (2020) / Khain et al. (2004) (data_sdm/input_sounding),
started by CM1's updraft nudging (iinit = 12).

  off      ptype = 5 (Morrison) and 27 (NSSL):  identical to the code
           before SDM ($BASE/build_serial/run/cm1.exe)
  run      ptype = 70:  runs;  hydrometeors, rain, extremes
  water    total water (vapor + super-droplets + surface rain)
           conserved (no surface fluxes)
  np       ptype = 70, small 3-D box (CM1's MPI needs ny >= 3), 1 and 4
           processors:  identical
  rst      ptype = 70 restarted (binary and netCDF):  identical
  warm     sdm_cold = .false.:  runs, no ice
  stretch  vertically stretched grid (50 m at the ground to 200 m):  runs,
           total water, 1 vs 4 processors, restarts
  schemes  the same case with NSSL 3-moment (ptype = 27) and FSBM-2 (60),
           for comparison
  khain    the 2-D cumulonimbus of Shima et al. (2020) / SCALE-SDM's test
           case (low-level heating, &heat_params), for comparison with
           SCALE-SDM
"""
import os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rt import run, compare, ROOT, RUNS, RUN

HERE = os.path.dirname(os.path.abspath(__file__))
SER = os.path.join(ROOT, "build_serial/run/cm1.exe")
MPI = os.path.join(ROOT, "build_mpi/run/cm1.exe")
BASE = os.environ.get("BASE", "")
SND = os.path.join(HERE, "data_sdm", "input_sounding")

# 2-D, 24 km x 8 km, 125 m
S2 = dict(ptype=70, nx=192, ny=1, nz=64, dx=125.0, dy=125.0, dz=125.0, ztop=8000.0, zd=6500.0,
          dtl=0.5, timax=900.0, tapfrq=300.0, statfrq=60.0, output_format=2, isnd=7,
          imove=0, wbc=1, ebc=1, sbc=1, nbc=1, sfcmodel=0, isfcflx=0, iinit=12)
SDM = dict(sdm_inisdnc=8.0, sdm_sdnmlvol=1953125.0)
# low-level heating of Khain et al. (2004), for the 60 km wide domain
# (x from -30 to 30 km):  &heat_params
KHAIN_HEAT = dict(heat_amp="2.7777778e-3", heat_xc=-25000.0, heat_rad=5000.0, heat_hshape=2,
                  heat_vshape=2, heat_zc=500.0, heat_depth=500.0, heat_t3=1200.0, heat_t4=1200.0)


def nml(tag, extra, heat=None):
    """namelist with an &sdm_params group (and &heat_params)"""
    p = os.path.join(RUNS, "namelist.sdm_%s" % tag)
    os.makedirs(RUNS, exist_ok=True)
    text = open(os.path.join(RUN, "namelist.input")).read()
    text += "\n &sdm_params\n" + "".join(" %s = %s,\n" % kv for kv in extra.items()) + " /\n"
    if heat:
        text += "\n &heat_params\n" + "".join(" %s = %s,\n" % kv for kv in heat.items()) + " /\n"
    open(p, "w").write(text)
    return p


def go(name, s, np_=1, restart_from=None, sdm=None, heat=None):
    exe = MPI if np_ > 1 else SER
    if np_ > 1:
        os.environ["OMPI_MCA_rmaps_base_oversubscribe"] = "1"
    return run(name, exe, s, np=np_, restart_from=restart_from,
               namelist=nml(name, dict(SDM, **(sdm or {})), heat), timeout=6 * 3600,
               copy_files=[SND])


def fields(name, k):
    import netCDF4
    return netCDF4.Dataset(os.path.join(RUNS, name, "cm1out_t%06d.nc" % k))


def summary(name, k):
    d = fields(name, k)
    out = []
    for v in ("qc", "qr", "qi", "qs", "qg"):
        a = np.asarray(d[v][0])
        out.append("%s %.2e" % (v, a.max()))
    w = np.asarray(d["w"][0])
    rain = np.asarray(d["rain"][0]) if "rain" in d.variables else np.zeros(1)
    print("  t=%5.0f s:  max %s;  w %.1f..%.1f m/s;  rain max %.3f cm;  NaN %s" % (
        float(d["time"][0]), ", ".join(out), w.min(), w.max(), rain.max(),
        any(np.isnan(np.asarray(d[v][0])).any() for v in ("qc", "qr", "w", "th"))))


def t_run():
    go("sdm_run", S2)
    for k in (2, 3, 4):
        summary("sdm_run", k)


def t_np():
    # small 3-D box (6 km x 6 km x 8 km), periodic:  2 x 2 processors
    s = dict(S2, nx=48, ny=48, timax=480.0, tapfrq=240.0)
    go("sdm_np3d1", s)
    go("sdm_np3d4", s, np_=4)
    w = max(compare("sdm_np3d1", "sdm_np3d4", "cm1out_t%06d.nc" % k, quiet=True) for k in (2, 3))
    print("  3-D, 1 vs 2 x 2 processors:  %s" % ("IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))


def t_rst():
    for fmt in (1, 2):
        s = dict(S2, timax=600.0, tapfrq=300.0, rstfrq=300.0, restart_format=fmt)
        go("sdm_full%d" % fmt, s)
        go("sdm_rst%d" % fmt, dict(s, irst=1, rstnum=1, restart_reset_frqtim=False),
           restart_from="sdm_full%d" % fmt)
        w = compare("sdm_full%d" % fmt, "sdm_rst%d" % fmt, "cm1out_t000003.nc")
        print("  restart (restart_format=%d):  %s" % (fmt, "IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))


def t_water(ptype=70, name="sdm_water", extra=None):
    # periodic, no surface fluxes, no upper damping of moisture:  vapor +
    # condensate + accumulated rain, weighted by the base-state density
    s = dict(S2, ptype=ptype, output_rho=1, timax=1800.0, tapfrq=300.0, **(extra or {}))
    go(name, s)
    rho = np.asarray(fields(name, 1)["rho"][0])[:, 0:1, 0:1]
    tot = []
    for k in range(1, 8):
        d = fields(name, k)
        q = sum(np.asarray(d[v][0], "f8") for v in ("qv", "qc", "qr", "qi", "qs", "qg", "qhl")
                if v in d.variables)
        zf = np.asarray(d["zf"][:]) * 1000.0
        dz = np.diff(zf)[:, None, None]
        dx = S2["dx"]
        rain = np.asarray(d["rain"][0], "f8") * 10.0            # cm -> kg/m2
        tot.append((rho * q * dz).sum() * dx * dx + rain.sum() * dx * dx)
    tot = np.array(tot)
    print("  ptype %d total water (kg):  " % ptype + "  ".join("%.6e" % m for m in tot) +
          "   relative change %.2e" % ((tot.max() - tot.min()) / tot[0]))


def t_water5():
    t_water(5, "sdm_water5")


def t_schemes():
    # the same case with other microphysics, for comparison (Morrison is
    # sdm_water5):  NSSL 3-moment (ptype = 27, nssl_3moment) and FSBM-2
    # (ptype = 60)
    t_water(27, "sdm_cmp_nssl3", dict(nssl_3moment=True))
    t_water(60, "sdm_cmp_fsbm")


def t_warm():
    go("sdm_warm", S2, sdm=dict(sdm_cold=".false."))
    for k in (2, 3, 4):
        summary("sdm_warm", k)


def t_off():
    exe0 = os.path.join(BASE, "build_serial/run/cm1.exe")
    for p in (5, 27):
        s = dict(S2, ptype=p, timax=600.0, tapfrq=600.0)
        run("sdm_off%d" % p, SER, s, copy_files=[SND])
        run("sdm_off%d_base" % p, exe0, s, copy_files=[SND])
        w = compare("sdm_off%d" % p, "sdm_off%d_base" % p, "cm1out_t000002.nc")
        print("  ptype = %d vs before:  %s" % (p, "IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))


def t_khain():
    # the 2-D cumulonimbus of Shima et al. (2020, sect. 5), as in SCALE-SDM's
    # test case:  60 km x 16 km, 125 m, low-level heating (Khain et al.
    # 2004:  10 K/h for 20 min, 10 km wide, 5 km from the west edge;
    # &heat_params), no turbulence scheme, w sponge above 15 km (tau = 10 s),
    # 90 min
    s = dict(S2, nx=480, nz=128, ztop=16000.0, zd=15000.0, rdalpha=0.1, dtl=0.4,
             timax=5400.0, tapfrq=60.0, statfrq=60.0, iinit=0, cm1setup=0, sgsmodel=0)
    go("sdm_khain", s, sdm=dict(sdm_fctr2multi=3.0, sdm_zupper=15500.0), heat=KHAIN_HEAT)


def t_stretch():
    # vertically stretched grid:  50 m at the ground, stretched to 200 m at
    # 4 km, 200 m above (52 levels to 8 km).  Runs, total water, 1 vs 4
    # processors (3-D box), restarts (both formats)
    zs = dict(nz=52, stretch_z=1, str_bot=0.0, str_top=4000.0, dz_bot=50.0, dz_top=200.0)
    t_water(70, "sdm_str_water", zs)
    for k in (2, 3, 4):
        summary("sdm_str_water", k)
    s = dict(S2, nx=48, ny=48, timax=480.0, tapfrq=240.0, **zs)
    go("sdm_str_np1", s)
    go("sdm_str_np4", s, np_=4)
    w = max(compare("sdm_str_np1", "sdm_str_np4", "cm1out_t%06d.nc" % k, quiet=True) for k in (2, 3))
    print("  stretched, 3-D, 1 vs 2 x 2 processors:  %s" % ("IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))
    for fmt in (1, 2):
        s = dict(S2, timax=600.0, tapfrq=300.0, rstfrq=300.0, restart_format=fmt, **zs)
        go("sdm_str_full%d" % fmt, s)
        go("sdm_str_rst%d" % fmt, dict(s, irst=1, rstnum=1, restart_reset_frqtim=False),
           restart_from="sdm_str_full%d" % fmt)
        w = compare("sdm_str_full%d" % fmt, "sdm_str_rst%d" % fmt, "cm1out_t000003.nc")
        print("  stretched, restart (restart_format=%d):  %s" % (fmt, "IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))


TESTS = dict(off=t_off, run=t_run, water=t_water, water5=t_water5, np=t_np, rst=t_rst,
             warm=t_warm, khain=t_khain, stretch=t_stretch, schemes=t_schemes)

if __name__ == "__main__":
    names = sys.argv[1:] or ["run"]
    if names == ["all"]:
        names = list(TESTS)
    for n in names:
        print("== %s" % n)
        TESTS[n]()
