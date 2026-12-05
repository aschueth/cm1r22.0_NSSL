"""Thin-boundary-layer model (TLM), src/tlm.F, &tlm_params.

  python test_tlm.py <test> ...      (or "all")
  BASE=<dir with cm1_serial.exe>  for the "off" test

  off      default supercell namelist plus &tlm_params with dotlm = .false.:
           identical to the executable in $BASE
  loglaw   horizontally uniform 10 m/s flow over flat ground (periodic):
           the TLM stays horizontally uniform;  its momentum budget closes
           (du/dt from outputs 1 s apart = d(nu*du/dz)/dz), and the flux
           at the ground is ust**2, for tlm_nu = 1 and 2;  tlm_bbc = 2
           runs
  pg       the TLM pressure-gradient forcing equals the model's own
           ub_pgrad/vb_pgrad budget term at the lowest level
  ekman    uniform geostrophic flow with Coriolis (lspgrad = 1):  the
           TLM wind turns toward low pressure near the ground
  rst      tornado box (tornado.F forcing) with the TLM:  restart at 300 s
           reproduces the run (binary and netCDF restart files);  a run
           restarted from a file without the TLM starts the TLM
  np       tornado box with the TLM on 2 and 4 processors:  identical;
           the periodic column (TLM on, 1200 s) on 1 (serial), 2 and 4
           processors:  identical, and stays horizontally uniform.  (This
           needs the build.sh flags that keep libmvec out:  with it, CM1
           itself differs with the processor count.)
  sc       WK supercell (bbc = 3, sfcmodel = 1, imove = 1) with and
           without the TLM;  restart (both formats);  2 vs 4 processors,
           TLM off and on:  identical
  sc_am    the supercell with automove = 1 (the TLM wind follows the
           domain-motion changes):  top level = model wind;  restart
"""
import os, sys, glob
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rt import run, compare, ROOT, RUNS, RUN
import test_tornado as TT

SER = os.path.join(ROOT, "build_serial/run/cm1.exe")
MPI = os.path.join(ROOT, "build_mpi/run/cm1.exe")
BASE = os.environ.get("BASE", "")
KARMAN = 0.4

TLM_OFF = dict(dotlm=False, nktlm=20, kcm1tlm=1, tlm_bbc=3, tlm_nu=2, tlm_kref=0, tlm_output=1)
TLM = dict(TLM_OFF, dotlm=True)

# horizontally uniform column (periodic), 10 m/s, neutral
COL = dict(nx=12, ny=12, nz=20, dx=200.0, dy=200.0, dz=50.0, dtl=1.0, timax=600.0,
           tapfrq=300.0, rstfrq=-300.0, statfrq=60.0, imoist=0, iinit=0, irandp=0, isnd=1, iwnd=6,
           imove=0, umove=0.0, vmove=0.0, wbc=1, ebc=1, sbc=1, nbc=1, bbc=3, sfcmodel=1,
           initsfc=1, xland0=1.0, lu0=7, cm1setup=1, output_format=2, output_sfcparams=1,
           irdamp=0, icor=0, lspgrad=0)
# supercell:  the default namelist (WK, imove=1) with a semi-slip surface
SC = dict(bbc=3, sfcmodel=1, output_format=2, output_sfcparams=1, timax=1800.0, tapfrq=900.0,
          rstfrq=900.0, statfrq=60.0)


def namelist(tor=False):
    """run/namelist.input plus &tlm_params (and &torsim_params)"""
    p = os.path.join(RUNS, "namelist.tlm" + (".tor" if tor else ""))
    os.makedirs(RUNS, exist_ok=True)
    text = open(os.path.join(RUN, "namelist.input")).read()
    if tor and "&torsim_params" not in text:
        text += "\n &torsim_params\n" + "".join(" %s = %s,\n" % (k, v) for k, v in TT.TOR_OFF.items()) + " /\n"
    if "&tlm_params" not in text:
        text += "\n &tlm_params\n" + "".join(" %s = %s,\n" % (k, (".false." if v is False else v))
                                              for k, v in TLM_OFF.items()) + " /\n"
    open(p, "w").write(text)
    return p


def nc(path):
    import netCDF4
    return netCDF4.Dataset(path)


def last(name):
    return nc(sorted(glob.glob(os.path.join(RUNS, name, "cm1out_t*.nc")))[-1])


def a(ds, v):
    return np.asarray(ds[v][0], "f8")


def t_off():
    s = dict(output_format=2, timax=900.0, tapfrq=450.0)
    run("tlm_off", SER, dict(s, **TLM_OFF), namelist=namelist())
    run("tlm_off_base", os.path.join(BASE, "cm1_serial.exe"), s)
    for f in ("cm1out_t000001.nc", "cm1out_t000003.nc"):
        w = compare("tlm_off", "tlm_off_base", f)
        print("  dotlm off vs base:  %s" % ("IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))


def budget(name, name1):
    """TLM momentum budget for a horizontally uniform column:  du/dt from
    outputs 1 s apart (run name at t=600 s, name1 at t=601 s) against the
    flux divergence d(nu*du/dz)/dz, and the surface flux against ust**2"""
    d0 = nc(os.path.join(RUNS, name, "cm1out_t000003.nc"))
    d1 = last(name1)
    nk = 20
    dz = float(d0["zh"][0]) * 1000.0 / (nk - 0.5)
    out = []
    for d in (d0, d1):
        u = a(d, "utlm")[:nk, 0, 0]
        nu = a(d, "nuttlm")[:nk]
        nuc = 0.5 * (nu[:, 0, 0] + nu[:, 0, -1])      # u(i=1) is between scalar points i=ni (periodic) and 1
        tau = np.empty(nk)                              # flux at w levels 1..nk (tau[0]:  surface)
        tau[0] = float(a(d, "usttlm")[0, 0]) ** 2
        tau[1:] = nuc[1:] * (u[1:] - u[:-1]) / dz
        out.append((u, tau))
    (u0, t0), (u1, t1) = out
    dudt = u1 - u0                                      # 1 s apart
    tau = 0.5 * (t0 + t1)
    div = (tau[1:] - tau[:-1]) / dz                     # at u levels 1..nk-1
    spread = max(np.ptp(a(d1, "utlm")[k]) for k in range(nk))
    return dudt[:-1], div, tau, spread, u1


def t_loglaw():
    for tag, kw in (("nu2", {}), ("nu1", dict(tlm_nu=1))):
        name = "tlm_col_" + tag
        run(name, SER, dict(COL, **dict(TLM, **kw)), namelist=namelist())
        run(name + "b", SER, dict(COL, timax=601.0, tapfrq=601.0, **dict(TLM, **kw)), namelist=namelist())
        dudt, div, tau, spread, u = budget(name, name + "b")
        err = np.abs(dudt - div).max() / np.abs(div).max()
        print("  %s:  du/dt          (1e-4 m/s2) k=1,4,..:  %s" % (tag, " ".join("%7.2f" % x for x in 1e4 * dudt[::3])))
        print("  %s:  d(nu du/dz)/dz (1e-4 m/s2) k=1,4,..:  %s" % (tag, " ".join("%7.2f" % x for x in 1e4 * div[::3])))
        print("  %s:  momentum budget:  max |du/dt - flux divergence| / max |flux divergence| = %.3f  %s" %
              (tag, err, "(closes)" if err < 0.05 else "(DOES NOT CLOSE)"))
        print("  %s:  flux at the ground = ust**2:  %.4f, at w level 2:  %.4f (%.2f%%);  horizontal spread %.1e" %
              (tag, tau[0], tau[1], 100 * (tau[1] / tau[0] - 1), spread))
        print("  %s:  utlm(k) = %s" % (tag, " ".join("%.2f" % x for x in u[::3])))
    run("tlm_col_bbc2", SER, dict(COL, **dict(TLM, tlm_bbc=2, tlm_nu=1)), namelist=namelist())
    d = last("tlm_col_bbc2")
    u = a(d, "utlm")[:20, 0, 0]
    print("  no slip (tlm_bbc=2, tlm_nu=1):  finite %s, utlm(k) = %s" %
          (bool(np.isfinite(u).all()), " ".join("%.2f" % x for x in u[::3])))


def t_pg():
    s = dict(TT.BOX, **dict(TT.TOR_ON, output_ubudget=1, output_vbudget=1))
    run("tlm_pg", SER, dict(s, **TLM), namelist=namelist(tor=True))
    for f in ("cm1out_t000002.nc", "cm1out_t000003.nc"):
        d = nc(os.path.join(RUNS, "tlm_pg", f))
        ub = a(d, "ub_pgrad")[0]           # (j, i+1) at u points
        vb = a(d, "vb_pgrad")[0]
        ut = a(d, "upgtlm")
        vt = a(d, "vpgtlm")
        eu = np.abs(ut - 0.5 * (ub[:, :-1] + ub[:, 1:])).max()
        ev = np.abs(vt - 0.5 * (vb[:-1, :] + vb[1:, :])).max()
        print("  %s:  max |pg_tlm - pgrad budget| = %.2e (x), %.2e (y);  max |pgrad| = %.2e" %
              (f, eu, ev, np.abs(ub).max()))


def t_ekman():
    s = dict(COL, **dict(TLM, icor=1, fcor=0.005, lspgrad=1, timax=1800.0, tapfrq=900.0))
    run("tlm_ekman", SER, s, namelist=namelist())
    d = last("tlm_ekman")
    u = a(d, "utlm")[:20, 0, 0]
    v = a(d, "vtlm")[:20, 0, 0]
    ang = np.degrees(np.arctan2(v, u))
    print("  geostrophic u = 10 m/s, f = 0.005:  model level 1 (u,v) = (%.2f, %.2f)" %
          (a(d, "u")[0, 0, 0], a(d, "v")[0, 0, 0]))
    print("  TLM wind direction (deg from x, positive toward low pressure) at k = 1,4,..,20:  %s" %
          " ".join("%.1f" % x for x in ang[::3]))
    print("  turning increases toward the ground:  %s" % (ang[0] > ang[-1] > -1.0 and ang[0] > 0))


def t_rst():
    s = dict(TT.BOX, **TT.TOR_ON)
    for fmt in (1, 2):
        run("tlm_full%d" % fmt, SER, dict(s, restart_format=fmt, **TLM), namelist=namelist(tor=True))
        run("tlm_rst%d" % fmt, SER, dict(s, restart_format=fmt, irst=1, rstnum=1, restart_reset_frqtim=False, **TLM),
            restart_from="tlm_full%d" % fmt, namelist=namelist(tor=True))
        w = compare("tlm_full%d" % fmt, "tlm_rst%d" % fmt, "cm1out_t000003.nc")
        print("  restart (restart_format=%d):  %s" % (fmt, "IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))
    # a restart file written without the TLM:  the TLM starts from the model wind
    run("tlm_nofile", SER, dict(s, restart_format=2, **TLM_OFF), namelist=namelist(tor=True))
    d = run("tlm_late", SER, dict(s, restart_format=2, irst=1, rstnum=1, restart_reset_frqtim=False, **TLM),
            restart_from="tlm_nofile", namelist=namelist(tor=True))
    log = open(os.path.join(d, "log.txt")).read()
    print("  restart from a file without the TLM:  %s" %
          ("TLM started from the model wind" if "TLM wind set to the model wind" in log else "??"))


def t_np():
    os.environ["OMPI_MCA_rmaps_base_oversubscribe"] = "1"
    s = dict(TT.BOX, **dict(TT.TOR_ON, **TLM))
    run("tlm_np2", MPI, s, np=2, namelist=namelist(tor=True))
    run("tlm_np4", MPI, s, np=4, namelist=namelist(tor=True))
    w = compare("tlm_np2", "tlm_np4", "cm1out_t000003.nc")
    print("  2 vs 4 processors:  %s" % ("IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))
    # periodic column, 1 (serial), 2 and 4 processors
    s = dict(COL, timax=1200.0, **TLM)
    run("tlm_colnp1", SER, s, namelist=namelist())
    for n in (2, 4):
        run("tlm_colnp%d" % n, MPI, s, np=n, namelist=namelist())
    for n in (2, 4):
        w = compare("tlm_colnp1", "tlm_colnp%d" % n, "cm1out_t000005.nc")
        print("  periodic column, serial vs %d processors:  %s" % (n, "IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))
    d = last("tlm_colnp4")
    spread = max(float(np.ptp(a(d, v)[k])) for v in ("u", "prs", "utlm") for k in range(20))
    print("  periodic column on 4 processors at 1200 s:  max horizontal spread (u, prs, utlm) = %.1e" % spread)


def top_check(name):
    """TLM top level against the model wind at level 1 (u points, interior)"""
    d = last(name)
    ut = a(d, "utlm")[19]
    u1 = a(d, "u")[0]
    return np.abs(ut - u1).max()


def sc_summary(name):
    d = last(name)
    w = a(d, "w")
    s10 = np.hypot(a(d, "u10"), a(d, "v10")) if "u10" in d.variables else None
    out = "max w %.1f m/s" % w.max()
    if "usttlm" in d.variables:
        ut = a(d, "utlm")
        out += ";  TLM:  finite %s, max ust %.2f, |utlm| max %.1f, top - u(k=1) %.1e" % (
            bool(np.isfinite(ut[:20]).all()), a(d, "usttlm").max(), np.abs(ut[:20]).max(), top_check(name))
    return out


def t_sc():
    run("tlm_sc_off", SER, dict(SC, **TLM_OFF), namelist=namelist())
    run("tlm_sc", SER, dict(SC, **TLM), namelist=namelist())
    print("  without TLM:  " + sc_summary("tlm_sc_off"))
    print("  with TLM:     " + sc_summary("tlm_sc"))
    for fmt in (1, 2):
        s = dict(SC, restart_format=fmt, **TLM)
        run("tlm_sc_full%d" % fmt, SER, s, namelist=namelist())
        run("tlm_sc_rst%d" % fmt, SER, dict(s, irst=1, rstnum=1, restart_reset_frqtim=False),
            restart_from="tlm_sc_full%d" % fmt, namelist=namelist())
        w = compare("tlm_sc_full%d" % fmt, "tlm_sc_rst%d" % fmt, "cm1out_t000003.nc")
        print("  supercell restart (restart_format=%d):  %s" % (fmt, "IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))
    os.environ["OMPI_MCA_rmaps_base_oversubscribe"] = "1"
    for tag, t in (("off", TLM_OFF), ("on", TLM)):
        run("tlm_sc_%s_np2" % tag, MPI, dict(SC, **t), np=2, namelist=namelist())
        run("tlm_sc_%s_np4" % tag, MPI, dict(SC, **t), np=4, namelist=namelist())
        w = compare("tlm_sc_%s_np2" % tag, "tlm_sc_%s_np4" % tag, "cm1out_t000003.nc")
        print("  supercell, TLM %-3s, 2 vs 4 processors:  %s" % (tag, "IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))


def t_sc_am():
    s = dict(SC, automove=1, restart_format=2, **TLM)
    run("tlm_am_full", SER, s, namelist=namelist())
    print("  automove=1:  " + sc_summary("tlm_am_full"))
    run("tlm_am_rst", SER, dict(s, irst=1, rstnum=1, restart_reset_frqtim=False),
        restart_from="tlm_am_full", namelist=namelist())
    w = compare("tlm_am_full", "tlm_am_rst", "cm1out_t000003.nc")
    print("  automove=1 restart:  %s" % ("IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))


tests = dict(off=t_off, loglaw=t_loglaw, pg=t_pg, ekman=t_ekman, rst=t_rst, np=t_np, sc=t_sc, sc_am=t_sc_am)

if __name__ == "__main__":
    names = sys.argv[1:] or ["all"]
    if names == ["all"]:
        names = list(tests)
    for n in names:
        print("==== " + n, flush=True)
        tests[n]()
