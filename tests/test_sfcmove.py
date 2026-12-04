"""Surface fields on moving domains (whole-cell shifts, nest.F sfc_shift)
and the parent's surface in cm1nest.nc (nest_sfc).

  python test_sfcmove.py <test> ...

  ext      HRRR-driven domain moving at (24, -14) m/s, MYNN surface layer
           (sfcmodel = 6):  after 900 s its surface fields must equal those of
           a larger fixed domain at the same ground points (shifted copies of
           the initial fields, and the uncovered cells from cm1ext.nc)
  rst      the moving run restarted at 450 s reproduces the full run
  np       the moving run on 4 processors:  surface fields identical to serial
  nest     HRRR -> 3 km parent (writes cm1nest.nc with its surface) -> 1 km
           nest moving over the ground:  initial surface from the parent
           (nest_sfc = 1), uncovered cells from the parent's surface
"""
import glob, os, sys
import numpy as np

from rt import run, compare, RUNS
import test_ext as TE

SER = TE.EXE
MPI = TE.EXE_MPI
FILES = TE.hrrr("20240524_18z", [28, 29, 30])
STATIC = ("xland", "lu", "mavail")


def nc(path):
    import netCDF4
    return netCDF4.Dataset(path)


def settings(nx, timax=900.0, tap=900.0):
    s = TE.base(nx, 1000.0, 30, 500.0, 5.0, timax, tap)
    s.update(cm1setup=2, ipbl=4, sfcmodel=6, radopt=0, horizturb=1, l_inf=0.0)
    s["ext_files"] = ",".join("'%s'" % os.path.basename(f) for f in FILES)
    return s


K = 25                       # extra cells on each side of the big fixed domain
UM, VM = 24.0, -14.0         # 21.6 and -12.6 cells in 900 s  ->  shifts 22, -13
SX, SY = 22, -13
MOVE = dict(imove=1, umove=UM, vmove=VM)


def field(d, f, v):
    return np.asarray(nc(os.path.join(RUNS, d, f))[v][0], "f8")


def t_ext():
    run("sfc_big", SER, settings(40 + 2 * K), files=FILES, timeout=7200)
    d = run("sfc_mov", SER, dict(settings(40), **MOVE), files=FILES, timeout=7200)
    for l in open(os.path.join(d, "log.txt")):
        if "sfc_shift" in l or "surface fields" in l:
            print("   " + l.rstrip())
    f = "cm1out_t000002.nc"
    ok = True
    for v in STATIC + ("tsk",):
        a = field("sfc_mov", f, v)
        b = field("sfc_big", f, v)[K + SY:K + SY + 40, K + SX:K + SX + 40]
        # cells that were in the moving domain at t=0, and the uncovered ones
        old = np.zeros(a.shape, bool)
        old[max(0, -SY):40 - max(0, SY), max(0, -SX):40 - max(0, SX)] = True
        # (the moving domain's cells j,i are its t=0 cells j+SY, i+SX)
        da = np.abs(a - b)
        print("  %-9s old cells:  max|moving - fixed| = %-10.3g  uncovered:  max %-10.3g  n(diff>0) %d of %d"
              % (v, da[old].max(), da[~old].max(), (da[~old] > 0).sum(), (~old).sum()))
        if v in STATIC and da[old].max() != 0.0:
            ok = False
    # tsk at t=0 is the reference for the static check of the shift itself
    a = field("sfc_mov", "cm1out_t000001.nc", "tsk")
    b = field("sfc_big", "cm1out_t000001.nc", "tsk")[K:K + 40, K:K + 40]
    print("  t=0 tsk moving vs big domain (same cells):  max|diff| = %g" % np.abs(a - b).max())
    print("  ext:  %s" % ("static fields of the old cells IDENTICAL" if ok else "FAILED"))


def t_rst():
    s = dict(settings(40), rstfrq=450.0, restart_format=2, restart_reset_frqtim=".false.", **MOVE)
    run("sfc_rst_full", SER, s, files=FILES, timeout=7200)
    run("sfc_rst_rst", SER, dict(s, irst=1, rstnum=1), restart_from="sfc_rst_full", files=FILES, timeout=7200)
    w = compare("sfc_rst_full", "sfc_rst_rst", "cm1out_t000002.nc")
    print("  restart:  %s" % ("IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))


def t_np():
    os.environ["OMPI_MCA_rmaps_base_oversubscribe"] = "1"
    s = dict(settings(40), **MOVE)
    if not os.path.exists(os.path.join(RUNS, "sfc_mov", "cm1out_t000002.nc")):
        run("sfc_mov", SER, s, files=FILES, timeout=7200)
    run("sfc_mov_np4", MPI, s, np=4, files=FILES, timeout=7200)
    for v in STATIC + ("tsk",):
        a = field("sfc_mov", "cm1out_t000002.nc", v)
        b = field("sfc_mov_np4", "cm1out_t000002.nc", v)
        print("  %-9s serial vs 4 processors:  max|diff| = %g" % (v, np.abs(a - b).max()))


def t_nest():
    # parent:  HRRR at 3 km, fixed, writes cm1nest.nc every 60 s over a 40 km box
    p = TE.base(40, 3000.0, 30, 500.0, 10.0, 1200.0, 600.0)
    p.update(cm1setup=2, ipbl=4, sfcmodel=6, radopt=0, horizturb=1, l_inf=0.0,
             nest_write=1, nest_wstart=0.0, nest_wfrq=60.0)
    p["ext_files"] = ",".join("'%s'" % os.path.basename(f) for f in FILES)
    # the parent's coordinates:  from its first output
    d = os.path.join(RUNS, "sfc_parent")
    probe = os.path.join(RUNS, "sfc_parent", "cm1out_t000001.nc")
    if not os.path.exists(probe):
        run("sfc_parent", SER, dict(p, timax=10.0, nest_write=0), files=FILES, timeout=7200)
    P = nc(probe)
    xh = np.asarray(P["xh"][:], "f8") * 1000.0
    yh = np.asarray(P["yh"][:], "f8") * 1000.0
    xc, yc = 0.5 * (xh[0] + xh[-1]), 0.5 * (yh[0] + yh[-1])
    p.update(nest_wx1=xc - 30000.0, nest_wx2=xc + 30000.0, nest_wy1=yc - 30000.0, nest_wy2=yc + 30000.0)
    run("sfc_parent", SER, p, files=FILES, timeout=7200)
    pf = os.path.join(RUNS, "sfc_parent", "cm1nest.nc")
    # nest:  1 km, 30 km box, moving over the ground at (12, 8) m/s
    n = dict(TE.base(30, 1000.0, 30, 500.0, 5.0, 900.0, 900.0))
    n.update(cm1setup=2, ipbl=4, sfcmodel=6, radopt=0, horizturb=1, l_inf=0.0, ext_read=0,
             nest_read=1, nest_x0=xc - 15000.0, nest_y0=yc - 15000.0, nest_t0=0.0,
             imove=1, umove=12.0, vmove=8.0)
    # the nest's base state:  the parent's sounding
    import shutil
    snd = os.path.join(RUNS, "sfc_parent", "snd", "input_sounding")
    os.makedirs(os.path.dirname(snd), exist_ok=True)
    shutil.copy(os.path.join(RUNS, "sfc_parent", "input_sounding_ext"), snd)
    run("sfc_nest", SER, n, files=[pf, snd], timeout=7200)
    # expected:  the parent's surface at the nest's ground points (record at t)
    Pn = nc(pf)
    pxh = np.asarray(Pn["xh"][:], "f8")
    pyh = np.asarray(Pn["yh"][:], "f8")
    pt = np.asarray(Pn["time"][:], "f8")
    for f, t, sx, sy in (("cm1out_t000001.nc", 0.0, 0, 0), ("cm1out_t000002.nc", 900.0, 11, 7)):
        N = nc(os.path.join(RUNS, "sfc_nest", f))
        nx_ = np.asarray(N["xh"][:], "f8") * 1000.0
        ny_ = np.asarray(N["yh"][:], "f8") * 1000.0
        r = int(np.argmin(np.abs(pt - t)))
        gx = (xc - 15000.0) + (nx_ - nx_[0] + 500.0) + 1000.0 * sx
        gy = (yc - 15000.0) + (ny_ - ny_[0] + 500.0) + 1000.0 * sy
        ii = np.clip(np.rint(np.interp(gx, pxh, np.arange(len(pxh)))).astype(int), 0, len(pxh) - 1)
        jj = np.clip(np.rint(np.interp(gy, pyh, np.arange(len(pyh)))).astype(int), 0, len(pyh) - 1)
        for v, pv in (("xland", "sfc_xland"), ("lu", "sfc_lu")):
            e = np.asarray(Pn[pv][r], "f8")[jj[:, None], ii[None, :]]
            a = np.asarray(N[v][0], "f8")
            print("  t=%5.0f %-9s nest == parent (nearest point):  %d of %d cells" % (t, v, (a == e).sum(), a.size))
        e = np.asarray(Pn["sfc_tsk"][r], "f8")
        print("  t=%5.0f tsk nest range %.2f-%.2f K, parent %.2f-%.2f K" %
              (t, np.asarray(N["tsk"][0]).min(), np.asarray(N["tsk"][0]).max(), e.min(), e.max()))


if __name__ == "__main__":
    tests = dict(ext=t_ext, rst=t_rst, np=t_np, nest=t_nest)
    for name in sys.argv[1:]:
        print("==== %s" % name)
        tests[name]()
