"""Building damage (ib_init = 7, ib_damage = 1, 2;  src/ib7.F).

  python test_ib7_damage.py <test> ...      (or "all")

Nine houses (3 x 3, 15 x 15 m, 3 m walls with a 5 m gable roof, 30 m
apart) on a 2.5 m grid, moving with the ground at -U = -10 m/s through
air at rest (imove = 1, open x boundaries;  the ground-relative wind is
the 10 m/s of the default sounding), so the winds around them are known
without a tornado.  The thresholds are lowered (ib_dmg_vthr;  the
fragility medians are those of Roueche et al. 2015 divided by 4) so that
the houses go through the damage states in a short run.

  off     ib_damage = 0:  identical to the code before the damage option
          ($BASE/build_serial/run/cm1.exe), stationary and moving building
          of tests/test_ib7.py (5 s)
  thr     thresholds, 3-s average:  damage log, final DODs, solid fraction
  frag    fragility curves (Roueche et al. 2015, medians / 4)
  np      thr on 1 and 4 processors:  identical output and damage log
  rst     thr restarted at 2 s (the 3-s history spans the restart):  identical
          (restart_format 1 and 2)
  walls   ib_dod7_walls = 1, 2, 3:  which walls remain at DOD 7
  tstart  thr with ib_dmg_tstart = 5 s:  no damage before 5 s
  spin    a run without damage restarted at 2 s with damage from 4 s
          (no cm1rst_*_ib7.dat:  the damage starts fresh), 1 and 4
          processors:  identical
  add     a run without buildings (do_ib = .false.) restarted at 2 s with
          the houses (and damage from 4 s), restart_format 1 and 2, 1 and 4
          processors:  runs, identical, the velocity inside the houses is
          the ground's
"""
import os, sys, filecmp
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rt import run, compare, ROOT, RUNS, RUN
import test_ib7 as T

SER = os.path.join(ROOT, "build_serial/run/cm1.exe")
MPI = os.path.join(ROOT, "build_mpi/run/cm1.exe")
BASE = os.environ.get("BASE", "")

U, DX = 10.0, 2.5
NX, NY, NZ = 160, 80, 24
BOX = dict(T.BOX, nx=NX, ny=NY, nz=NZ, dx=DX, dy=DX, dz=DX, dtl=0.1, timax=10.0, tapfrq=1.0,
           rstfrq=-1.0, statfrq=1.0, wbc=2, ebc=2, zd=45.0, imove=1, umove=U)
DMG = dict(ib_damage=1, ib_dmg_wind=2, ib_dmg_tavg=3.0, ib_dmg_vthr="10.1, 10.35, 10.6",
           ib_dod7_walls=1)
# thresholds for the settled flow (after the start-up winds of the first ~3 s)
LATE = "9.5, 9.8, 10.1"


def namelist(tag, d):
    p = os.path.join(RUNS, "namelist.ib7d_%s" % tag)
    os.makedirs(RUNS, exist_ok=True)
    text = open(os.path.join(RUN, "namelist.input")).read()
    text += "\n &tlm_params\n" + "".join(" %s = %s,\n" % (k, (".false." if v is False else v))
                                         for k, v in T.TLM_OFF.items()) + " /\n"
    text += "\n &building_params\n ib_buildings_file = 'buildings_houses.dat',\n ib_smooth = 2,\n" + \
            "".join(" %s = %s,\n" % kv for kv in d.items()) + " /\n"
    T.write_if_changed(p, text)
    return p


def houses():
    p = os.path.join(RUNS, "buildings_houses.dat")
    lines = ["# id xc yc zbase hx hy hz he ridge"]
    n = 0
    for x in (120.0, 150.0, 180.0):
        for y in (-30.0, 0.0, 30.0):
            n += 1
            lines.append(" %d %.1f %.1f 0.0 7.5 7.5 5.0 3.0 0" % (n, x, y))
    T.write_if_changed(p, "\n".join(lines) + "\n")
    return p


def go(name, d, s=None, np_=1, restart_from=None, tag=None):
    s = dict(BOX, **(s or {}))
    exe = MPI if np_ > 1 else SER
    if np_ > 1:
        os.environ["OMPI_MCA_rmaps_base_oversubscribe"] = "1"
    return run(name, exe, s, np=np_, namelist=namelist(tag or name, d), files=[houses()],
               restart_from=restart_from, timeout=3600)


def log(name):
    p = os.path.join(RUNS, name, "ib7_damage.txt")
    rows = [l.split() for l in open(p) if not l.startswith("#") and l.strip()]
    return rows


def final_dod(name):
    d = {}
    for r in log(name):
        d[int(r[1])] = int(r[3])
    return [d.get(n, 0) for n in range(1, 10)]


def report(name):
    rows = log(name)
    print("  %s:  %d changes;  final DOD of houses 1-9:  %s" % (name, len(rows), final_dod(name)))
    for r in rows[:12]:
        print("    t=%7s  house %2s  DOD %s -> %s  wind %6s  max %6s  dir %6s  removed %s" % tuple(r))
    if len(rows) > 12:
        print("    ...")


def t_off():
    exe0 = os.path.join(BASE, "build_serial/run/cm1.exe")
    s = dict(T.BOX, timax=5.0, tapfrq=5.0, rstfrq=-1.0)
    for tag, extra in (("A", {}), ("B", T.MOVE)):
        T.go("ib7d_off_%s" % tag, dict(s, **extra), exe=SER, np_=1)
        run("ib7d_off_%s_base" % tag, exe0, dict(s, **extra), namelist=T.namelist(), files=[T.bfile()])
        for f in ("cm1out_t000001.nc", "cm1out_t000002.nc"):
            w = compare("ib7d_off_%s" % tag, "ib7d_off_%s_base" % tag, f)
            print("  %s damage off vs before:  %s  %s" % (tag, f, "IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))


def t_thr():
    go("ib7d_thr", DMG)
    report("ib7d_thr")


def t_frag():
    med = ", ".join("%.3f" % (np.exp(x) * 0.44704 / 4.0) for x in (4.32, 4.47, 4.58, 4.72, 4.81, 4.81, 5.01, 5.12, 5.25))
    go("ib7d_frag", dict(DMG, ib_damage=2, ib_dmg_seed=7, ib_frag_med=med))
    report("ib7d_frag")


def t_np():
    go("ib7d_np1", DMG, tag="np")
    go("ib7d_np4", DMG, np_=4, tag="np")
    w = max(compare("ib7d_np1", "ib7d_np4", "cm1out_t%06d.nc" % k, quiet=True) for k in (6, 11))
    same = filecmp.cmp(*(os.path.join(RUNS, n, "ib7_damage.txt") for n in ("ib7d_np1", "ib7d_np4")), shallow=False)
    print("  1 vs 4 processors:  output %s, damage log %s" % ("IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w,
                                                              "IDENTICAL" if same else "DIFFERENT"))


def t_rst():
    for fmt in (1, 2):
        s = dict(restart_format=fmt, rstfrq=2.0)     # restart at 2 s:  the 3-s window spans it
        go("ib7d_full%d" % fmt, DMG, s=s, tag="rst")
        go("ib7d_rst%d" % fmt, DMG, s=dict(s, irst=1, rstnum=1, restart_reset_frqtim=False),
           restart_from="ib7d_full%d" % fmt, tag="rst")
        w = compare("ib7d_full%d" % fmt, "ib7d_rst%d" % fmt, "cm1out_t000011.nc")
        a = [r for r in log("ib7d_full%d" % fmt) if float(r[0]) > 2.0]     # (the restart's log starts at 2 s)
        b = [r for r in log("ib7d_rst%d" % fmt)]
        print("  restart (restart_format=%d):  output %s, damage log %s" % (
            fmt, "IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w, "IDENTICAL" if a == b else "DIFFERENT"))


def t_walls():
    for m in (1, 2, 3):
        go("ib7d_walls%d" % m, dict(DMG, ib_dod7_walls=m))
        rows = [r for r in log("ib7d_walls%d" % m) if int(r[3]) in (7, 8)]
        print("  ib_dod7_walls = %d:  removed at DOD 7:  %s" % (m, sorted(set(r[7] for r in rows))))


def t_tstart():
    go("ib7d_tstart", dict(DMG, ib_dmg_tstart=5.0, ib_dmg_vthr=LATE))
    report("ib7d_tstart")
    t = [float(r[0]) for r in log("ib7d_tstart")]
    print("  first damage at %s s (ib_dmg_tstart = 5):  %s" % (min(t) if t else None,
                                                             "ok" if t and min(t) >= 5.0 - 1e-6 else "WRONG"))


def t_spin():
    go("ib7d_spin", dict(DMG, ib_damage=0), s=dict(rstfrq=2.0), tag="spin0")
    for np_ in (1, 4):
        go("ib7d_spin_r%d" % np_, dict(DMG, ib_dmg_tstart=4.0, ib_dmg_vthr=LATE),
           s=dict(rstfrq=2.0, irst=1, rstnum=1, restart_reset_frqtim=False),
           np_=np_, restart_from="ib7d_spin", tag="spin1")
        report("ib7d_spin_r%d" % np_)
    w = compare("ib7d_spin_r1", "ib7d_spin_r4", "cm1out_t000011.nc", quiet=True)
    same = log("ib7d_spin_r1") == log("ib7d_spin_r4")
    t = [float(r[0]) for r in log("ib7d_spin_r1")]
    print("  restart of a run without damage:  first damage at %s s (from 4 s:  %s);  1 vs 4 processors:  "
          "output %s, damage log %s" % (min(t) if t else None, "ok" if t and min(t) >= 4.0 - 1e-6 else "WRONG",
                                        "IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w,
                                        "IDENTICAL" if same else "DIFFERENT"))


def t_add():
    import netCDF4
    for fmt in (1, 2):
        go("ib7d_add%d" % fmt, dict(DMG, ib_damage=0), s=dict(do_ib=False, rstfrq=2.0, restart_format=fmt), tag="add0")
        for np_ in (1, 4):
            name = "ib7d_add%d_r%d" % (fmt, np_)
            go(name, dict(DMG, ib_dmg_tstart=4.0, ib_dmg_vthr=LATE),
               s=dict(rstfrq=2.0, restart_format=fmt, irst=1, rstnum=1, restart_reset_frqtim=False),
               np_=np_, restart_from="ib7d_add%d" % fmt, tag="add1")
        # (the restart adds output variables (bndy), so CM1 starts a new
        # series of output files:  cm1out_t000001.02.nc = 3 s, ...)
        last = "cm1out_t000008.02.nc"
        w = compare("ib7d_add%d_r1" % fmt, "ib7d_add%d_r4" % fmt, last, quiet=True)
        same = log("ib7d_add%d_r1" % fmt) == log("ib7d_add%d_r4" % fmt)
        out = []
        for f in ("cm1out_t000001.02.nc", last):
            d = netCDF4.Dataset(os.path.join(RUNS, "ib7d_add%d_r1" % fmt, f))
            u = np.asarray(d["u"][0]); w3 = np.asarray(d["w"][0]); b = np.asarray(d["bndy"][0])
            uc = 0.5 * (u[:, :, 1:] + u[:, :, :-1]) + U          # ground-relative
            solid = b >= 0.999
            out.append("t=%.0f s:  max|w| %.2f m/s, max ground-relative |u| inside houses %.2e m/s, NaN %s" % (
                float(d["time"][0]), np.abs(w3).max(), np.abs(uc[solid]).max() if solid.any() else 0.0,
                bool(np.isnan(u).any())))
        print("  restart_format=%d:  1 vs 4 processors:  output %s, damage log %s;  %d damage changes" % (
            fmt, "IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w, "IDENTICAL" if same else "DIFFERENT",
            len(log("ib7d_add%d_r1" % fmt))))
        for o in out:
            print("    " + o)


tests = dict(add=t_add, off=t_off, thr=t_thr, frag=t_frag, np=t_np, rst=t_rst, walls=t_walls, tstart=t_tstart, spin=t_spin)

if __name__ == "__main__":
    names = sys.argv[1:] or ["all"]
    if names == ["all"]:
        names = list(tests)
    for n in names:
        print("==== %s" % n)
        tests[n]()
