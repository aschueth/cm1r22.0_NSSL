"""Tornado-vortex ("Fiedler chamber") options, src/tornado.F, &torsim_params.

  python test_tornado.py <test> ...      (or "all")
  BASE=<dir with cm1_serial.exe>  for the "off" test

  off      all options off (the group present, tor_sim = 0):  identical to
           the executable in $BASE
  on       16 km box, every option on (updraft forcing, random boundary
           theta, roughness step, land-use box):  checks the surface fields,
           the boundary values and the position of the updraft
  rst      the "on" run restarted at 300 s reproduces the full run
  np       the "on" run on 2 and 4 processors:  identical (the random
           numbers do not depend on the decomposition)
  recy     circular eddy recycling (tor_recycle.F), injection ring 5-6 km,
           capture ring 2-3 km:  perturbations in the injection ring
           correlate with those at the matching capture points (and not
           without recycling)
  recyrst  the recycling run restarted at 300 s (cm1rst_*_tazav.dat)
  recynp   the recycling run, dry and moist, on 2 and 4 processors
  randcirc random ring perturbations:  one step changes only the ring, by
           at most randcirc_mag;  restart and 2 vs 4 processors identical
  ib       ib_init = 6 (building.dat, ib_module.F) with the file written
           from r22's ib_init = 5 cube:  identical to ib_init = 5, serial
           and on 4 processors
"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rt import run, compare, ROOT, RUNS, RUN

SER = os.path.join(ROOT, "build_serial/run/cm1.exe")
MPI = os.path.join(ROOT, "build_mpi/run/cm1.exe")
BASE = os.environ.get("BASE", "")

TOR_OFF = dict(tor_sim=0, rndm_bndry_prt=0, znt_het=0,
               zctor=8000.0, bhradtor=3000.0, bvradtor=7000.0, force=0.359,
               bndry_prt_mag=0.25, xl=3000.0, xr=4000.0, ybot=0.0,
               ytop=1000.0, z01=0.01, z02=0.1, znt_xhet=2500.0, luin=18, luout=3,
               recycle_circ=0, recycle_tscale_fac=10.0, recycle_spinup=1800.0, recycle_prt_mag=0.25,
               recycle_wmean=0, azav_sample_dt=1.0, azav_window=300.0, randcirc=0, randcirc_mag=0.25)
TOR_ON = dict(TOR_OFF, tor_sim=1, rndm_bndry_prt=1, znt_het=1,
              xl=4000.0, xr=9000.0, ybot=3000.0, ytop=6000.0,
              znt_xhet=5000.0)
BOX = dict(nx=32, ny=32, nz=30, dx=500.0, dy=500.0, dz=500.0, dtl=3.0, timax=600.0,
           tapfrq=300.0, rstfrq=300.0, statfrq=60.0, imoist=0, iinit=0, isnd=1, iwnd=0, imove=0,
           irdamp=1, zd=12000.0, bbc=3, sfcmodel=1, initsfc=5, xland0=1.0, lu0=7,
           output_sfcparams=1, output_sfcdiags=1, output_format=2, restart_format=2)


def namelist():
    """run/namelist.input plus a &torsim_params group"""
    p = os.path.join(RUNS, "namelist.tornado")
    os.makedirs(RUNS, exist_ok=True)
    text = open(os.path.join(RUN, "namelist.input")).read()
    if "&torsim_params" not in text:
        text += "\n &torsim_params\n" + "".join(" %s = %s,\n" % (k, v) for k, v in TOR_OFF.items()) + " /\n"
    open(p, "w").write(text)
    return p


def nc(path):
    import netCDF4
    return netCDF4.Dataset(path)


def t_off():
    s = dict(BOX, initsfc=1, **TOR_OFF)
    run("tor_off", SER, s, namelist=namelist())
    run("tor_off_base", os.path.join(BASE, "cm1_serial.exe"), s, namelist=namelist())
    for f in ("cm1out_t000001.nc", "cm1out_t000003.nc"):
        w = compare("tor_off", "tor_off_base", f)
        print("  options off vs base:  %s" % ("IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))


def t_on():
    run("tor_on", SER, dict(BOX, **TOR_ON), namelist=namelist())
    A = nc(os.path.join(RUNS, "tor_on", "cm1out_t000003.nc"))
    xh = np.asarray(A["xh"][:], "f8") * 1000.0
    yh = np.asarray(A["yh"][:], "f8") * 1000.0
    X, Y = np.meshgrid(xh, yh)
    lu = np.asarray(A["lu"][0])
    inbox = (X >= 4000.0) & (X <= 9000.0) & (Y >= 3000.0) & (Y <= 6000.0)
    print("  land use:  %s  (%d cells in the box)" %
          ("box == luin, outside == luout" if np.all(lu[inbox] == 18) and np.all(lu[~inbox] == 3)
           else "WRONG", inbox.sum()))
    znt = np.asarray(A["znt"][0])
    ok = np.allclose(znt[X < 5000.0], 0.01) and np.allclose(znt[X >= 5000.0], 0.1)
    print("  roughness:  %s" % ("z01 west of znt_xhet, z02 east" if ok else "WRONG"))
    th = np.asarray(A["th"][0], "f8")
    thi = th[:, 1:-1, 1:-1]
    for name, edge in (("west", th[:, :, 0]), ("east", th[:, :, -1]), ("south", th[:, 0, :]), ("north", th[:, -1, :])):
        print("  %-5s boundary theta - base state:  range %.3f .. %.3f" % (name, *np.percentile(edge - thi.mean(axis=(1, 2))[:, None], [0, 100])))
    # updraft:  w-weighted centroid at 4 and 8 km (no environmental wind)
    for d in ("tor_on",):
        for f, t in (("cm1out_t000002.nc", 300), ("cm1out_t000003.nc", 600)):
            W = np.asarray(nc(os.path.join(RUNS, d, f))["w"][0], "f8")
            out = []
            for k in (8, 16):
                w = np.clip(W[k], 0.0, None)
                out.append("z=%2d km: x %5.2f y %5.2f km (w max %4.1f)" % (k // 2, (w * X).sum() / w.sum() / 1000,
                                                                          (w * Y).sum() / w.sum() / 1000, W[k].max()))
            print("  %-9s t=%3d  updraft centroid  %s" % (d, t, "   ".join(out)))
    print("  (forcing center:  x = y = 0)")


def t_rst():
    s = dict(BOX, **TOR_ON)
    run("tor_full", SER, s, namelist=namelist())
    run("tor_rst", SER, dict(s, irst=1, rstnum=1, restart_reset_frqtim=False),
        restart_from="tor_full", namelist=namelist())
    w = compare("tor_full", "tor_rst", "cm1out_t000003.nc")
    print("  restart:  %s" % ("IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))


def t_np():
    os.environ["OMPI_MCA_rmaps_base_oversubscribe"] = "1"
    s = dict(BOX, **TOR_ON)
    run("tor_np2", MPI, s, np=2, namelist=namelist())
    run("tor_np4", MPI, s, np=4, namelist=namelist())
    w = compare("tor_np2", "tor_np4", "cm1out_t000003.nc")
    print("  2 vs 4 processors:  %s" % ("IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))


RECY = dict(recycle_circ=1, recycle_spinup=120.0, recycle_inj_loc_m=5000.0, recycle_cap_loc_m=2000.0,
            recycle_width_dx=2.0, recycle_depth_m=3000.0)


def recy_settings(**kw):
    return dict(BOX, **dict(TOR_ON, **dict(RECY, **kw)))


def ring_corr(d, f="cm1out_t000003.nc", var="th", ks=(0, 1, 2)):
    """correlation of departures from the azimuthal mean:  injection points
    vs their capture points"""
    A = nc(os.path.join(RUNS, d, f))
    xh = np.asarray(A["xh"][:], "f8") * 1000.0
    yh = np.asarray(A["yh"][:], "f8") * 1000.0
    xc, yc = 0.5 * (xh[0] + xh[-1]), 0.5 * (yh[0] + yh[-1])
    X, Y = np.meshgrid(xh - xc, yh - yc)
    R = np.hypot(X, Y)
    rb = np.rint(R / 500.0).astype(int)
    F = np.asarray(A[var][0], "f8")
    out = []
    for k in ks:
        f2 = F[k]
        mean = np.array([f2[rb == b].mean() if (rb == b).any() else 0.0 for b in range(rb.max() + 1)])
        p = f2 - mean[rb]
        inj = (R >= 5000.0) & (R <= 6000.0)
        a, b = [], []
        for j, i in zip(*np.nonzero(inj)):
            rc = R[j, i] - 3000.0
            ci = np.argmin(np.abs(xh - xc - rc * X[j, i] / R[j, i]))
            cj = np.argmin(np.abs(yh - yc - rc * Y[j, i] / R[j, i]))
            a.append(p[j, i])
            b.append(p[cj, ci])
        out.append(np.corrcoef(a, b)[0, 1])
    return out


def t_recy():
    # quiet atmosphere with random theta everywhere at t=0 (irandp = 1):
    # only recycling can make the injection ring copy the capture ring
    q = recy_settings(tor_sim=0, rndm_bndry_prt=0, recycle_spinup=0.0, irandp=1)
    run("recy", SER, q, namelist=namelist())
    run("recy_none", SER, dict(q, recycle_circ=0), namelist=namelist())
    for l in open(os.path.join(RUNS, "recy", "log.txt")):
        if l.strip().startswith(("injection ring", "capture ring", "levels 1..krc", "variables nv", "radial bins",
                                 "sample every", "circular eddy")):
            print("   " + l.rstrip())
    for d in ("recy", "recy_none"):
        for f, t in (("cm1out_t000002.nc", 300), ("cm1out_t000003.nc", 600)):
            c = ring_corr(d, f=f, var="th", ks=(0, 2, 4, 6, 8))
            print("  %-9s t=%3d  th departures, injection vs capture point, k=1,3,5,7,9:  corr %s"
                  % (d, t, "  ".join("%5.2f" % x for x in c)))
    print("  (levels 1-6 are below recycle_depth_m = 3000 m;  the taper is 0 from 3000 m)")


def t_recyrst():
    s = recy_settings()
    run("recy_full", SER, s, namelist=namelist())
    run("recy_rst", SER, dict(s, irst=1, rstnum=1, restart_reset_frqtim=False),
        restart_from="recy_full", namelist=namelist())
    print("  tazav files:  %s" % sorted(os.path.basename(f) for f in
                                        __import__("glob").glob(os.path.join(RUNS, "recy_full", "*tazav*"))))
    w = compare("recy_full", "recy_rst", "cm1out_t000003.nc")
    print("  restart:  %s" % ("IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))


def t_recynp():
    os.environ["OMPI_MCA_rmaps_base_oversubscribe"] = "1"
    for tag, kw in (("dry", {}), ("moist", dict(imoist=1, isnd=5))):
        s = recy_settings(**kw)
        run("recy_%s_np2" % tag, MPI, s, np=2, namelist=namelist())
        run("recy_%s_np4" % tag, MPI, s, np=4, namelist=namelist())
        w = compare("recy_%s_np2" % tag, "recy_%s_np4" % tag, "cm1out_t000003.nc")
        print("  %s, 2 vs 4 processors:  %s" % (tag, "IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))


def t_randcirc():
    os.environ["OMPI_MCA_rmaps_base_oversubscribe"] = "1"
    one = dict(recy_settings(recycle_circ=0, tor_sim=0, rndm_bndry_prt=0), timax=3.0, tapfrq=3.0)
    run("rc_off1", SER, one, namelist=namelist())
    run("rc_on1", SER, dict(one, randcirc=15), namelist=namelist())
    A = nc(os.path.join(RUNS, "rc_on1", "cm1out_t000002.nc"))
    B = nc(os.path.join(RUNS, "rc_off1", "cm1out_t000002.nc"))
    xh = np.asarray(A["xh"][:], "f8") * 1000.0
    yh = np.asarray(A["yh"][:], "f8") * 1000.0
    xc, yc = 0.5 * (xh[0] + xh[-1]), 0.5 * (yh[0] + yh[-1])
    R = np.hypot(*np.meshgrid(xh - xc, yh - yc))
    d = np.asarray(A["th"][0], "f8") - np.asarray(B["th"][0], "f8")
    ring = (R >= 5000.0) & (R <= 6000.0)
    print("  one step, th:  max|diff| in the ring %.3f (<= 0.25 + dynamics), outside the ring %.3g;  levels changed: %s"
          % (np.abs(d[:, ring]).max(), np.abs(d[:, ~ring]).max(), np.nonzero(np.abs(d).max(axis=(1, 2)) > 0)[0].tolist()))
    s = recy_settings(recycle_circ=0, randcirc=15)
    run("rc_full", SER, s, namelist=namelist())
    run("rc_rst", SER, dict(s, irst=1, rstnum=1, restart_reset_frqtim=False), restart_from="rc_full",
        namelist=namelist())
    w = compare("rc_full", "rc_rst", "cm1out_t000003.nc")
    print("  restart:  %s" % ("IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))
    run("rc_np2", MPI, s, np=2, namelist=namelist())
    run("rc_np4", MPI, s, np=4, namelist=namelist())
    w = compare("rc_np2", "rc_np4", "cm1out_t000003.nc")
    print("  2 vs 4 processors:  %s" % ("IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))


def t_ib():
    os.environ["OMPI_MCA_rmaps_base_oversubscribe"] = "1"
    s = dict(BOX, initsfc=1, do_ib=True, ib_init=5, psolver=2, timax=300.0, **TOR_OFF)
    d = run("ib_cube", SER, s, namelist=namelist())
    A = nc(os.path.join(d, "cm1out_t000001.nc"))
    xh = np.asarray(A["xh"][:], "f8") * 1000.0
    yh = np.asarray(A["yh"][:], "f8") * 1000.0
    xc, yc = 0.5 * (xh[0] + xh[-1]), 0.5 * (yh[0] + yh[-1])
    # the ib_init = 5 cube (ib_module.F):  500 m within 250 m of the center
    z = np.where((np.abs(xh[None, :] - xc) <= 250.0) & (np.abs(yh[:, None] - yc) <= 250.0), 500.0, 0.0)
    bfile = os.path.join(RUNS, "building.dat")
    np.savetxt(bfile, z, fmt="%.1f")
    run("ib_file", SER, dict(s, ib_init=6), namelist=namelist(), files=[bfile])
    run("ib_file_np4", MPI, dict(s, ib_init=6), np=4, namelist=namelist(), files=[bfile])
    run("ib_cube_np4", MPI, s, np=4, namelist=namelist())
    print("  building.dat:  %d cells of %d are buildings" % ((z > 0).sum(), z.size))
    for a, b in (("ib_cube", "ib_file"), ("ib_cube_np4", "ib_file_np4")):
        w = compare(a, b, "cm1out_t000002.nc")
        print("  %s vs %s:  %s" % (a, b, "IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))
    # orientation:  an off-center rectangle (rows j = 20..21, columns i = 4..9)
    z = np.zeros((len(yh), len(xh)))
    z[20:22, 4:10] = 1000.0
    np.savetxt(bfile, z, fmt="%.1f")
    s2 = dict(s, ib_init=6, wbc=1, ebc=1, sbc=1, nbc=1, iwnd=2)
    # (serial vs a 2x2 decomposition is not bit-reproducible in stock CM1)
    run("ib_rect_np2", MPI, s2, np=2, namelist=namelist(), files=[bfile])
    run("ib_rect_np4", MPI, s2, np=4, namelist=namelist(), files=[bfile])
    w = compare("ib_rect_np2", "ib_rect_np4", "cm1out_t000002.nc")
    print("  rectangle, 2 vs 4 processors:  %s" % ("IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))
    S = nc(os.path.join(RUNS, "ib_rect_np2", "cm1out_t000002.nc"))
    sp = np.hypot(0.5 * (np.asarray(S["u"][0, 0, :, 1:]) + np.asarray(S["u"][0, 0, :, :-1])),
                  0.5 * (np.asarray(S["v"][0, 0, 1:, :]) + np.asarray(S["v"][0, 0, :-1, :])))
    print("  lowest-level wind speed:  inside the rectangle max %.3g m/s;  at the transposed cells min %.3g m/s"
          % (sp[21, 5:9].max(), sp[5:9, 21].min()))


if __name__ == "__main__":
    tests = dict(off=t_off, on=t_on, rst=t_rst, np=t_np, recy=t_recy, recyrst=t_recyrst,
                 recynp=t_recynp, randcirc=t_randcirc, ib=t_ib)
    names = sys.argv[1:]
    if names == ["all"]:
        names = list(tests)
    for n in names:
        print("==== %s" % n)
        tests[n]()
