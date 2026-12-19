"""Ground-relative swaths of a moving domain (swath.F):  whole-cell shifts
of the n = 2 copies, an archive of the track that has left the domain, and
the whole track in cm1out_swath.nc.

  python test_swath.py [base_exe_serial] <test> ...

  same     everything except the ground-relative copies (rain2, sws2, ...)
           is identical to the code before swath.F (BASE exe, if given)
  track    a supercell on a 40 x 40 km domain moving 90 km at (12.5, 3) m/s:
           the track file holds all the rain (sum equal to the sum of the
           domain-relative rain, to rounding) and the extremes equal those of
           the domain-relative swaths exactly;  the domain part of the track
           equals rain2, sws2, ... exactly;  the old scheme for comparison
  rst      restarted at 3600 s (binary and netcdf restart files):  the
           track file and the output are identical to the full run
  np       on 4 processors:  identical to serial
  reverse  netcdf restart at 3600 s with umove,vmove reversed, so the domain
           returns over the track it left (the archived values come back in):
           still no rain lost and the extremes kept
  stretch  stretch_x = 1:  the old advection (movesfc) is still used
"""
import os, sys
import numpy as np

from rt import run, compare, RUNS, ROOT

EXE = os.path.join(ROOT, "build_serial", "run", "cm1.exe")
EXE_MPI = os.path.join(ROOT, "build_mpi", "run", "cm1.exe")
BASE = None

NX = 40
DX = 2000.0
S = dict(nx=NX, ny=NX, dx=DX, dy=DX, timax=7200.0, tapfrq=1800.0, rstfrq=3600.0,
         output_format=2, restart_format=1, imove=1, umove=12.5, vmove=3.0)
MAXV = ("sws", "svs", "srs", "sgs", "sus", "shs")
SWV = ("rain", "hail") + MAXV + ("sps",)
LAST = "cm1out_t000005.nc"


def nc(path):
    import netCDF4
    return netCDF4.Dataset(path)


def arr(d, f, v):
    x = nc(os.path.join(RUNS, d, f))[v][:]
    x = np.asarray(x, "f8")
    return x[0] if x.ndim == 3 else x


def check_track(d, label):
    """No rain lost; extremes kept; the domain part equals the n=2 copies."""
    ok = True
    tf = os.path.join(RUNS, d, "cm1out_swath.nc")
    t = nc(tf)
    print("  %s:  track %d x %d cells, time %.0f s" % (label, t.dimensions["xh"].size,
                                                       t.dimensions["yh"].size, t.time))
    for v in SWV:
        if v not in t.variables:
            continue
        g = np.asarray(t[v][:], "f8")
        a = arr(d, LAST, v)          # domain-relative (n = 1)
        if v in ("rain", "hail"):
            rel = abs(g.sum() - a.sum()) / max(a.sum(), 1e-30)
            good = rel < 1e-5
            print("    %-5s total:  track %.6g   domain-relative %.6g   rel diff %.2g  %s"
                  % (v, g.sum(), a.sum(), rel, "ok" if good else "LOST"))
        elif v == "sps":
            good = g.min() == a.min()
            print("    %-5s min:    track %.7g   domain-relative %.7g  %s"
                  % (v, g.min(), a.min(), "ok" if good else "DIFFERS"))
        else:
            good = g.max() == a.max()
            print("    %-5s max:    track %.7g   domain-relative %.7g  %s"
                  % (v, g.max(), a.max(), "ok" if good else "DIFFERS"))
        ok &= good
    # the domain part of the track:  equal to rain2, sws2, ...
    x1, x2, y1, y2 = [float(q) for q in t.getncattr("domain_x1_x2_y1_y2")]
    xg = np.asarray(t["xh"][:], "f8")
    yg = np.asarray(t["yh"][:], "f8")
    i1 = int(np.argmin(abs(xg - x1)))
    j1 = int(np.argmin(abs(yg - y1)))
    worst = 0.0
    for v in SWV:
        if v not in t.variables:
            continue
        g = np.asarray(t[v][:], "f8")[j1:j1 + NX, i1:i1 + NX]
        worst = max(worst, float(np.max(abs(g - arr(d, LAST, v + "2")))))
    # the domain's position:  x of the output grid + the domain's motion
    o = nc(os.path.join(RUNS, d, LAST))
    xh = np.asarray(o["xh"][:], "f8")
    yh = np.asarray(o["yh"][:], "f8")
    um = float(np.asarray(o["umove"][:]).ravel()[0]) if "umove" in o.variables else None
    print("    domain part of the track vs rain2, sws2, ...:  max diff %g  %s"
          % (worst, "ok" if worst == 0 else "DIFFERS"))
    ok &= worst == 0
    print("    domain at x = %.3f .. %.3f km, y = %.3f .. %.3f km  (t = 0 grid:  x %.3f .. %.3f)"
          % (x1, x2, y1, y2, xh[0], xh[-1]))
    return ok


def t_same():
    if BASE is None:
        print("  same:  no base exe given, skipped")
        return True
    run("sw_old", BASE, S)
    run("sw_new", EXE, S)
    skip = ("time",) + tuple(v + "2" for v in SWV)
    ok = True
    for n in range(1, 6):
        ok &= compare("sw_old", "sw_new", "cm1out_t%06d.nc" % n, skip=skip) == 0.0
    return ok


def t_track():
    if not os.path.exists(os.path.join(RUNS, "sw_new", "cm1out_swath.nc")):
        run("sw_new", EXE, S)
    ok = check_track("sw_new", "new")
    # the old scheme:  what the ground-relative copies kept
    if os.path.exists(os.path.join(RUNS, "sw_old", LAST)):
        print("  old scheme (movesfc):")
        for v in ("rain",):
            a = arr("sw_old", LAST, v)
            b = arr("sw_old", LAST, v + "2")
            print("    %-5s domain-relative total %.6g,  ground-relative (in the domain) %.6g  (%.0f%% kept)"
                  % (v, a.sum(), b.sum(), 100 * b.sum() / max(a.sum(), 1e-30)))
        for v in MAXV:
            a = arr("sw_old", LAST, v)
            b = arr("sw_old", LAST, v + "2")
            print("    %-5s max:  domain-relative %.5g,  ground-relative %.5g" % (v, a.max(), b.max()))
    return ok


def t_rst():
    ok = True
    for fmt in (1, 2):
        s = dict(S, restart_format=fmt)
        full = "sw_full%d" % fmt
        rst = "sw_rst%d" % fmt
        run(full, EXE, s)
        run(rst, EXE, dict(s, irst=1, rstnum=1), restart_from=full)
        ok &= compare(full, rst, "cm1out_swath.nc", skip=()) == 0.0
        ok &= compare(full, rst, LAST) == 0.0
    return ok


def t_np():
    if not os.path.exists(os.path.join(RUNS, "sw_new", "cm1out_swath.nc")):
        run("sw_new", EXE, S)
    run("sw_np4", EXE_MPI, S, np=4)
    ok = compare("sw_new", "sw_np4", "cm1out_swath.nc", skip=()) == 0.0
    ok &= compare("sw_new", "sw_np4", LAST) == 0.0
    # restart on 4 processors from the serial run's restart file
    run("sw_np4rst", EXE_MPI, dict(S, irst=1, rstnum=1), np=4, restart_from="sw_new")
    ok &= compare("sw_new", "sw_np4rst", "cm1out_swath.nc", skip=()) == 0.0
    return ok


def t_reverse():
    import netCDF4, shutil, glob
    s = dict(S, restart_format=2)
    run("sw_rev0", EXE, dict(s, timax=3600.0))
    d = os.path.join(RUNS, "sw_rev0")
    f = sorted(glob.glob(os.path.join(d, "cm1rst_000001.nc")))[0]
    with netCDF4.Dataset(f, "a") as r:
        r["umove"][:] = -np.asarray(r["umove"][:])
        r["vmove"][:] = -2.0 * np.asarray(r["vmove"][:])
    run("sw_rev1", EXE, dict(s, irst=1, rstnum=1), restart_from="sw_rev0")
    for l in open(os.path.join(RUNS, "sw_rev1", "log.txt")):
        if "swaths:" in l or "archive" in l:
            print("   " + l.rstrip())
    return check_track("sw_rev1", "reversed")


def t_stretch():
    s = dict(S, nx=60, stretch_x=1, timax=600.0, tapfrq=300.0, rstfrq=-1.0)
    d = run("sw_stretch", EXE, s)
    txt = open(os.path.join(d, "log.txt")).read()
    ok = "whole-cell shifts" not in txt and not os.path.exists(os.path.join(d, "cm1out_swath.nc"))
    print("  stretch:  old advection used, no track file:  %s" % ("ok" if ok else "NO"))
    return ok


TESTS = dict(same=t_same, track=t_track, rst=t_rst, np=t_np, reverse=t_reverse, stretch=t_stretch)

if __name__ == "__main__":
    args = sys.argv[1:]
    if args and os.path.isfile(args[0]):
        BASE = os.path.abspath(args.pop(0))
    names = args or list(TESTS)
    res = {}
    for n in names:
        print("== " + n)
        res[n] = TESTS[n]()
    print()
    for n in names:
        print("%-8s %s" % (n, "PASS" if res[n] else "FAIL"))
