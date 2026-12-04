"""Moving one-way nests (src/nest.F) and moving domains over external data
(src/extdata.F).

usage:  python test_movnest.py <test> [<test> ...]      (or "all")
        BASE=<dir with cm1_serial.exe, cm1_mpi.exe>  for the regression tests

  regress  fixed nests and a fixed HRRR-driven run are bit-for-bit identical
           to the executables in $BASE (before moving nests):  parent run
           history, the 1 km nest, the 200 m nest (60 s), HRRR 30 min
  zero     the moving-nest code with zero motion (the parent file marked
           automove=1, umove = 0 in both) equals the fixed nest
  rst      moving nests (umove differs from the parent's;  automove = 1)
           restart bit-for-bit (binary and netCDF restart files, 4 -> 2
           processors), and 2 vs 4 processors are identical
  galilean a 1 km nest moving at +10,-5 m/s relative to the parent:
           initial conditions equal the parent (winds shifted by umove),
           and nest - parent at the same ground positions, against the
           baseline of stock CM1 run in two frames (gal_stock)
  ext      HRRR-driven 3 km domain moving at umove=10, vmove=5:  initial
           state equals the fixed run (winds shifted), runs 30 min, and
           restarts bit-for-bit
Requires the test_nest.py parent run (tests/runs/nest_parent).
"""
import glob, os, shutil, sys
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from rt import run, compare, ROOT, RUNS
import test_nest as TN
import test_ext as TE

SER = os.path.join(ROOT, "build_serial/run/cm1.exe")
MPI = os.path.join(ROOT, "build_mpi/run/cm1.exe")
BASE = os.environ.get("BASE", "")
PFILE = TN.PFILE


def nc(path):
    import netCDF4
    return netCDF4.Dataset(path)


def all_outputs(a, b, pat="cm1out_t*.nc"):
    fs = sorted(os.path.basename(f) for f in glob.glob(os.path.join(RUNS, a, pat)))
    assert fs, (a, pat)
    worst = 0.0
    for f in fs:
        worst = max(worst, compare(a, b, f, quiet=True))
    print("  %s vs %s:  %d files, max |diff| = %g  %s" % (a, b, len(fs), worst,
          "IDENTICAL" if worst == 0.0 else "DIFFERENT"))
    return worst


def t_regress():
    assert BASE, "set BASE"
    bm = os.path.join(BASE, "cm1_mpi.exe")
    bs = os.path.join(BASE, "cm1_serial.exe")
    # parent:  history output identical (cm1nest.nc gains the motion variables)
    short = dict(TN.PARENT, timax=2700.0, rstfrq=-1.0)
    run("mv_reg_parent_new", MPI, short, np=4)
    run("mv_reg_parent_old", bm, short, np=4)
    all_outputs("mv_reg_parent_new", "mv_reg_parent_old")
    for v in ("u", "v", "w", "th", "pi", "q_qv", "q_qr"):
        a = nc(os.path.join(RUNS, "mv_reg_parent_new", "cm1nest.nc"))[v][:]
        b = nc(os.path.join(RUNS, "mv_reg_parent_old", "cm1nest.nc"))[v][:]
        assert np.array_equal(a, b), v
    print("  cm1nest.nc fields identical")
    # nests driven by the same parent file
    same = dict(TN.SAME, nest_sbc=1, timax=600.0, tapfrq=300.0)
    run("mv_reg_same_new", MPI, same, np=4, files=[PFILE])
    run("mv_reg_same_old", bm, same, np=4, files=[PFILE])
    all_outputs("mv_reg_same_new", "mv_reg_same_old")
    fine = dict(TN.FINE, timax=60.0, tapfrq=60.0)
    run("mv_reg_fine_new", MPI, fine, np=4, files=[PFILE])
    run("mv_reg_fine_old", bm, fine, np=4, files=[PFILE])
    all_outputs("mv_reg_fine_new", "mv_reg_fine_old")
    # HRRR-driven, fixed domain
    s = TE.base(100, 3000.0, 45, 400.0, 10.0, 1800.0, 600.0)
    fs = TE.hrrr("20240524_18z", [28, 29])
    s["ext_files"] = ",".join("'%s'" % os.path.basename(f) for f in fs)
    run("mv_reg_ext_new", SER, s, files=fs, timeout=7200)
    run("mv_reg_ext_old", bs, s, files=fs, timeout=7200)
    all_outputs("mv_reg_ext_new", "mv_reg_ext_old")


def marked_parent_file(dst):
    """copy of the parent file with the global attribute automove = 1"""
    import netCDF4
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    shutil.copy(PFILE, dst)
    d = netCDF4.Dataset(dst, "a")
    d.setncattr("automove", np.int32(1))
    d.close()
    return dst


def t_zero():
    mf = marked_parent_file(os.path.join(RUNS, "mv_files", "marked", "cm1nest.nc"))
    same = dict(TN.SAME, timax=600.0, tapfrq=300.0)
    run("mv_zero_fixed", MPI, same, np=4, files=[PFILE])
    d = run("mv_zero_moving", MPI, same, np=4, files=[mf])
    assert "MOVING nest" in open(os.path.join(d, "log.txt")).read()
    all_outputs("mv_zero_fixed", "mv_zero_moving")


# nest moving at (+1.5,+1.5) m/s relative to the parent (12.5, 3.0 m/s);
# the parent data (x = -21..5 km, y = -9..17 km) hold it for 1200 s
MOVE = dict(TN.SAME, imove=1, umove=14.0, vmove=4.5, timax=1200.0, rstfrq=600.0, tapfrq=600.0)


def t_rst():
    os.environ["OMPI_MCA_rmaps_base_oversubscribe"] = "1"
    cases = {
        "bin": (dict(MOVE, restart_format=1), 4, 4),
        "nc": (dict(MOVE, restart_format=2), 4, 4),
        "np42": (dict(MOVE, restart_format=2), 4, 2),
        # automove = 1 (supercell tracking) on the 16 km nest
        "auto": (dict(MOVE, restart_format=2, automove=1, timax=600.0, rstfrq=300.0,
                      tapfrq=300.0), 4, 4),
    }
    for tag, (s, n1, n2) in cases.items():
        run("mv_rst_%s_full" % tag, MPI, s, np=n1, files=[PFILE])
        run("mv_rst_%s_rst" % tag, MPI, dict(s, irst=1, rstnum=1), np=n2,
            restart_from="mv_rst_%s_full" % tag, files=[PFILE])
        w = compare("mv_rst_%s_full" % tag, "mv_rst_%s_rst" % tag, "cm1out_t000003.nc")
        print("  %s restart: %s" % (tag, "IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))
    run("mv_np2", MPI, dict(MOVE, rstfrq=-1.0), np=2, files=[PFILE])
    run("mv_np4", MPI, dict(MOVE, rstfrq=-1.0), np=4, files=[PFILE])
    all_outputs("mv_np2", "mv_np4")
    csv = os.path.join(RUNS, "mv_rst_auto_full", "cm1out_lqg.csv")
    if os.path.exists(csv):
        lines = open(csv).read().splitlines()
        print("  automove:  first/last rows of cm1out_lqg.csv")
        for l in (lines[0], lines[1], lines[-1]):
            print("    " + l[:160])


def bilin(px, py, f, x, y):
    """bilinear interpolation of f[..., ny, nx] on the grid (px, py) at the
    points x (nx'), y (ny')"""
    i = np.clip(np.searchsorted(px, x) - 1, 0, len(px) - 2)
    j = np.clip(np.searchsorted(py, y) - 1, 0, len(py) - 2)
    fx = ((x - px[i]) / (px[i + 1] - px[i]))[None, :]
    fy = ((y - py[j]) / (py[j + 1] - py[j]))[:, None]
    a = f[..., j[:, None], i[None, :]]
    b = f[..., j[:, None], i[None, :] + 1]
    c = f[..., j[:, None] + 1, i[None, :]]
    d = f[..., j[:, None] + 1, i[None, :] + 1]
    return (1 - fy) * ((1 - fx) * a + fx * b) + fy * ((1 - fx) * c + fx * d)


def gal_errors(ndir, um, vm, label):
    """nest (1 km, same grid as the parent) minus the parent at the same
    ground positions, from the parent records in cm1nest.nc"""
    P = nc(PFILE)
    pt = np.asarray(P["time"][:])
    pxh = np.asarray(P["xh"][:], "f8"); pyh = np.asarray(P["yh"][:], "f8")
    th0 = np.asarray(P["th0"][:], "f8")
    pum, pvm = 12.5, 3.0
    for f in sorted(glob.glob(os.path.join(RUNS, ndir, "cm1out_t*.nc"))):
        N = nc(f)
        t = float(N["time"][0])
        r = int(np.argmin(abs(pt - (2400.0 + t))))
        assert abs(pt[r] - (2400.0 + t)) < 1e-3
        rx, ry = (um - pum) * t, (vm - pvm) * t
        # nest position:  X = nest_x0 + (x - xorg) + R,  xorg = the nest's west edge
        xh = np.asarray(N["xh"][:], "f8") * 1000.0
        yh = np.asarray(N["yh"][:], "f8") * 1000.0
        xn = TN.NEST["nest_x0"] + (xh - xh[0] + 0.5 * (xh[1] - xh[0])) + rx
        yn = TN.NEST["nest_y0"] + (yh - yh[0] + 0.5 * (yh[1] - yh[0])) + ry
        out = []
        for v, pv, add in (("th", "th", th0[:, None, None]), ("w", "w", 0.0), ("qr", "q_qr", 0.0)):
            nv = np.asarray(N[v][0], "f8")
            if v == "w":
                nv = 0.5 * (nv[1:] + nv[:-1])
                pf = np.asarray(P[pv][r], "f8"); pf = 0.5 * (pf[1:] + pf[:-1])
            else:
                pf = np.asarray(P[pv][r], "f8") + add
            pi = bilin(pxh, pyh, pf, xn, yn)
            d = np.abs(nv - pi)
            out.append("%s %.2e rms %.1e (%s)" % (v, d.max(), np.sqrt((d ** 2).mean()),
                                                  " ".join("%.0e" % x for x in TN.edge_profile(d)[:5])))
        print("    %-7s t=%5.0f  rel. shift %6.0f,%6.0f m   max|nest-parent|:  %s" % (label, t, rx, ry, "   ".join(out)))


def gal_stock():
    """baseline:  stock CM1 (the parent setup, no nest) in two frames 1.67 m/s
    apart, compared at the same ground points (whole-cell shifts, no
    interpolation).  A mature storm is this sensitive to the frame by itself."""
    s = dict(TN.PARENT, nest_write=0, rstfrq=-1.0, tapfrq=600.0)
    d = 1000.0 / 600.0
    run("gal_stock_a", MPI, dict(s, umove=12.5, vmove=3.0), np=4)
    run("gal_stock_b", MPI, dict(s, umove=12.5 + d, vmove=3.0 + d), np=4)
    for f in sorted(glob.glob(os.path.join(RUNS, "gal_stock_a", "cm1out_t*.nc"))):
        A = nc(f); B = nc(f.replace("gal_stock_a", "gal_stock_b"))
        t = float(A["time"][0]); n = int(round(t / 600.0))
        out = []
        for v in ("th", "w", "qr"):
            a = np.asarray(A[v][0], "f8"); b = np.asarray(B[v][0], "f8")
            if v == "w": a = 0.5 * (a[1:] + a[:-1]); b = 0.5 * (b[1:] + b[:-1])
            # ground point of b's cell (j,i) is a's cell (j+n, i+n)
            aa = a[:, n:, n:]; bb = b[:, :b.shape[1] - n, :b.shape[2] - n]
            dd = np.abs(aa - bb)[:, 8:-8, 8:-8]
            out.append("%s max %.2e rms %.1e" % (v, dd.max(), np.sqrt((dd ** 2).mean())))
        print("  stock  t=%5.0f shift %d cells   %s" % (t, n, "   ".join(out)))


def t_galilean():
    os.environ["OMPI_MCA_rmaps_base_oversubscribe"] = "1"
    base = dict(TN.SAME, nest_sbc=1, timax=1200.0, tapfrq=300.0)
    run("mv_gal_fixed", MPI, base, np=4, files=[PFILE])
    run("mv_gal_moving", MPI, dict(base, umove=14.0, vmove=4.5), np=4, files=[PFILE])
    print("  nest - parent at the same ground positions (and by distance from the edge):")
    gal_errors("mv_gal_fixed", 12.5, 3.0, "fixed")
    gal_errors("mv_gal_moving", 14.0, 4.5, "moving")
    # one parent cell per 600 s:  no interpolation in the comparison at the output times
    um, vm = 12.5 + 1000.0 / 600.0, 3.0 + 1000.0 / 600.0
    run("mv_gal_cell", MPI, dict(base, umove=um, vmove=vm), np=4, files=[PFILE])
    gal_errors("mv_gal_cell", um, vm, "cell")
    gal_stock()
    # initial conditions:  identical positions at t=0, winds shifted
    A = nc(os.path.join(RUNS, "mv_gal_fixed", "cm1out_t000001.nc"))
    B = nc(os.path.join(RUNS, "mv_gal_moving", "cm1out_t000001.nc"))
    for v in ("th", "w", "qv", "qr"):
        print("    t=0 %-3s max|diff| = %g" % (v, np.abs(np.asarray(A[v][:], "f8") - np.asarray(B[v][:], "f8")).max()))
    du = np.asarray(A["u"][:], "f8") - (np.asarray(B["u"][:], "f8") + 1.5)
    dv = np.asarray(A["v"][:], "f8") - (np.asarray(B["v"][:], "f8") + 1.5)
    print("    t=0 u_fixed - (u_moving + 1.5) max %g,   v: %g" % (np.abs(du).max(), np.abs(dv).max()))


def t_ext():
    fs = TE.hrrr("20240524_18z", [28, 29])
    s = TE.base(100, 3000.0, 45, 400.0, 10.0, 1800.0, 600.0)
    s["ext_files"] = ",".join("'%s'" % os.path.basename(f) for f in fs)
    run("mv_ext_fixed", SER, s, files=fs, timeout=7200)
    m = dict(s, imove=1, umove=10.0, vmove=5.0, rstfrq=900.0, restart_format=2,
             restart_reset_frqtim=".false.")
    d = run("mv_ext_moving", SER, m, files=fs, timeout=7200)
    for l in open(os.path.join(d, "log.txt")):
        if "window" in l or "moving domain" in l or "MOVING" in l:
            print("   " + l.rstrip())
    A = nc(os.path.join(RUNS, "mv_ext_fixed", "cm1out_t000001.nc"))
    B = nc(os.path.join(RUNS, "mv_ext_moving", "cm1out_t000001.nc"))
    for v in ("th", "qv", "w", "prs", "tsk"):
        if v in A.variables:
            print("    t=0 %-3s max|diff| = %g" % (v, np.abs(np.asarray(A[v][:], "f8") - np.asarray(B[v][:], "f8")).max()))
    print("    t=0 u: max|u_fixed - (u_moving+10)| = %g" %
          np.abs(np.asarray(A["u"][:], "f8") - np.asarray(B["u"][:], "f8") - 10.0).max())
    print("    t=0 v: max|v_fixed - (v_moving+5)| = %g" %
          np.abs(np.asarray(A["v"][:], "f8") - np.asarray(B["v"][:], "f8") - 5.0).max())
    # after 30 min:  compare at the same ground positions (shift 18 km, 9 km = 6, 3 points)
    A = nc(os.path.join(RUNS, "mv_ext_fixed", "cm1out_t000004.nc"))
    B = nc(os.path.join(RUNS, "mv_ext_moving", "cm1out_t000004.nc"))
    for v in ("th", "qv", "w"):
        a = np.asarray(A[v][0], "f8")[..., 3:, 6:]
        b = np.asarray(B[v][0], "f8")[..., :-3, :-6]
        d = np.abs(a - b)[..., 10:-10, 10:-10]
        print("    t=1800 %-3s same ground points, interior:  max|diff| %.3g  rms %.3g  (field range %.3g)" %
              (v, d.max(), np.sqrt((d ** 2).mean()), a.max() - a.min()))
    run("mv_ext_rst", SER, dict(m, irst=1, rstnum=1), files=fs, restart_from="mv_ext_moving", timeout=7200)
    w = compare("mv_ext_moving", "mv_ext_rst", "cm1out_t000004.nc")
    print("  moving ext restart: %s" % ("IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))


if __name__ == "__main__":
    names = sys.argv[1:]
    tests = dict(regress=t_regress, zero=t_zero, rst=t_rst, galilean=t_galilean, ext=t_ext)
    if names == ["all"]:
        names = list(tests)
    for n in names:
        print("==== %s" % n)
        tests[n]()
