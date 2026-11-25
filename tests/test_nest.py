"""One-way nesting tests.

usage:  python test_nest.py <test> [<test> ...]      (or "all")

  parent   1 km supercell (64x64 km, 0-3600 s) writing cm1nest.nc for the
           region x=-16..0 km, y=-4..12 km every 30 s from 2400 s.
           Restarted at 2400 s (with a copy of cm1nest.nc):  the file and
           the history output must be bit-for-bit identical.
  same     nest with the parent's grid (1 km) over the region, 2400-3600 s
           (nest_sbc=1):  initial conditions must equal the parent exactly;
           afterwards the nest is compared with the parent (differences
           should be small, and not grow)
  fine     200 m nest (80x80 points, stretched vertical grid, 44 levels),
           2400-3600 s, on 4 processors (default nest_sbc=2)
  mpi      the 200 m nest (60 s) on 2 and 4 processors, and a 24x24 1 km
           nest of a short bubble parent run on 4 and 9 processors:
           bit-for-bit identical
  rst      nest restarts (1 km nest, restart at 600 s):  binary and netCDF
           restart files, 4 -> 2 processors (all with the default
           nest_sbc=2), and nest_sbc=1 with nudging aloft; restarted runs
           must equal the continuous runs
Requires the parent test first.
"""
import glob, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from rt import run, compare, ROOT, RUNS

SER = os.path.join(ROOT, "build_serial/run/cm1.exe")
MPI = os.path.join(ROOT, "build_mpi/run/cm1.exe")

PARENT = dict(nx=64, ny=64, nz=40, dx=1000.0, dy=1000.0, dz=500.0, dtl=6.0, timax=3600.0,
              tapfrq=300.0, rstfrq=1200.0, statfrq=60.0, output_format=2, restart_format=2,
              apmasscon=0, nest_write=1, nest_wstart=2400.0, nest_wfrq=30.0,
              nest_wx1=-16000.0, nest_wx2=0.0, nest_wy1=-4000.0, nest_wy2=12000.0)
# nest settings common to all nests (parent time 2400 s = nest time 0)
NEST = dict(PARENT, nest_write=0, nest_read=1, nest_x0=-16000.0, nest_y0=-4000.0,
            nest_t0=2400.0, timax=1200.0, iinit=0)
SAME = dict(NEST, nx=16, ny=16)
FINE = dict(NEST, nx=80, ny=80, dx=200.0, dy=200.0, dtl=1.5, nz=44,
            stretch_z=1, ztop=20000.0, str_bot=0.0, str_top=3000.0, dz_bot=100.0, dz_top=500.0)
PFILE = os.path.join(RUNS, "nest_parent", "cm1nest.nc")


def nc(path):
    import netCDF4
    return netCDF4.Dataset(path)


def parent_sub(pdir, pfile, ndir, nfile, var, x0, y0):
    """parent field over the nest domain (nest grid = parent grid)"""
    P = nc(os.path.join(RUNS, pdir, pfile)); N = nc(os.path.join(RUNS, ndir, nfile))
    a = np.asarray(P[var][0], "f8"); b = np.asarray(N[var][0], "f8")
    sl = [slice(None)]
    for d in P[var].dimensions[2:]:
        pc = np.asarray(P[d][:], "f8"); ncd = np.asarray(N[d][:], "f8")
        off = (x0 if d[0] == "x" else y0) / 1000.0 - (ncd[0] - (ncd[1] - ncd[0]) * (0.5 if d[1] == "h" else 0.0))
        i0 = int(np.argmin(abs(pc - (ncd[0] + off))))
        assert abs(pc[i0] - (ncd[0] + off)) < 1e-3, (d, pc[i0], ncd[0] + off)
        sl.append(slice(i0, i0 + len(ncd)))
    return a[tuple(sl)], b


def edge_profile(d):
    ny_, nx_ = d.shape[-2:]
    ix = np.arange(nx_); iy = np.arange(ny_)
    dist = np.minimum(np.minimum(ix, nx_ - 1 - ix)[None, :], np.minimum(iy, ny_ - 1 - iy)[:, None])
    return [float(d[..., dist == k].max()) for k in range(min(8, dist.max() + 1))]


def t_parent():
    run("nest_parent", MPI, PARENT, np=4)
    run("nest_parent_rst", MPI, dict(PARENT, irst=1, rstnum=2), np=4,
        restart_from="nest_parent", copy_files=[PFILE])
    compare("nest_parent", "nest_parent_rst", "cm1nest.nc")
    compare("nest_parent", "nest_parent_rst", "cm1out_t000013.nc")


def t_same():
    # nest_sbc=1 holds every variable to the parent at the boundaries, so the
    # parent is the reference everywhere (with the default nest_sbc=2,
    # outflowing scalars near the edges are free to differ)
    run("nest_same", MPI, dict(SAME, nest_sbc=1), np=4, files=[PFILE])
    print("  initial conditions vs parent at 2400 s (prognostic variables):")
    ok = True
    for v in ("u", "v", "w", "th", "qv", "qc", "qr", "qi", "qs", "qg", "ncr", "nci", "ncs", "ncg"):
        a, b = parent_sub("nest_parent", "cm1out_t000009.nc", "nest_same", "cm1out_t000001.nc", v, -16000.0, -4000.0)
        d = np.abs(a - b).max()
        ok = ok and d == 0.0
        print("    %-4s max|diff| = %g" % (v, d))
    print("  initial conditions", "IDENTICAL" if ok else "DIFFERENT")
    a, b = parent_sub("nest_parent", "cm1out_t000009.nc", "nest_same", "cm1out_t000001.nc", "prs", -16000.0, -4000.0)
    print("  (prs is diagnosed from pi' by getset; max|diff| = %g Pa)" % np.abs(a - b).max())
    print("  nest vs parent afterwards (max |diff|, and by distance from the nest edge in grid points):")
    for k in range(2, 6):
        pf = "cm1out_t%06d.nc" % (k + 8); nf = "cm1out_t%06d.nc" % k
        t = float(nc(os.path.join(RUNS, "nest_same", nf))["time"][0])
        for v in ("u", "w", "th", "qr"):
            a, b = parent_sub("nest_parent", pf, "nest_same", nf, v, -16000.0, -4000.0)
            d = np.abs(a - b)
            print("    t=%5.0f %-3s max %.3e  (parent max %.3e)  edge->in: %s" %
                  (t, v, d.max(), np.abs(a).max(), " ".join("%.1e" % x for x in edge_profile(d))))


def t_fine():
    run("nest_fine", MPI, FINE, np=4, timeout=7200, files=[PFILE])
    for f in sorted(glob.glob(os.path.join(RUNS, "nest_fine", "cm1out_t*.nc"))):
        d = nc(f)
        w = np.asarray(d["w"][0]); th = np.asarray(d["th"][0, 0]); qr = np.asarray(d["qr"][0])
        print("    t=%5.0f  max w %.1f  min w %.1f  sfc th range %.2f..%.2f  max qr %.2e  max |u| %.1f" %
              (d["time"][0], w.max(), w.min(), th.min(), th.max(), qr.max(), np.abs(d["u"][0]).max()))


def t_mpi():
    short = dict(FINE, timax=60.0, tapfrq=60.0)
    run("nest_mpi_np2", MPI, short, np=2, files=[PFILE])
    run("nest_mpi_np4", MPI, short, np=4, files=[PFILE])
    compare("nest_mpi_np2", "nest_mpi_np4", "cm1out_t000002.nc")
    # 24x24 nest of a short (bubble) parent run, on 4 and on 9 (3x3)
    # processors; with 9, the middle processor has no boundary.  (Base CM1
    # itself is not bit-for-bit across every decomposition, eg 12x12 points
    # on 4 vs 9 processors, or 15x15 on 3 vs 9; these two decompositions are.)
    P2 = dict(PARENT, timax=120.0, tapfrq=60.0, rstfrq=-1.0, nest_wstart=0.0, nest_wfrq=6.0,
              nest_wx1=-10000.0, nest_wx2=10000.0, nest_wy1=-10000.0, nest_wy2=10000.0)
    run("nest_mpi_parent", MPI, P2, np=4)
    f2 = [os.path.join(RUNS, "nest_mpi_parent", "cm1nest.nc")]
    N2 = dict(P2, nx=24, ny=24, nest_write=0, nest_read=1, nest_x0=-12000.0, nest_y0=-12000.0,
              nest_t0=-1.0, iinit=0)
    os.environ["OMPI_MCA_rmaps_base_oversubscribe"] = "1"
    run("nest_mpi_np4b", MPI, N2, np=4, files=f2)
    run("nest_mpi_np9", MPI, N2, np=9, files=f2)
    compare("nest_mpi_np4b", "nest_mpi_np9", "cm1out_t000003.nc")


def t_rst():
    base = dict(SAME, timax=1200.0, rstfrq=600.0, tapfrq=600.0)
    cases = {
        "bin": (dict(base, restart_format=1), 4, 4),
        "nc": (dict(base, restart_format=2), 4, 4),
        "np42": (dict(base, restart_format=2), 4, 2),
        "opts": (dict(base, restart_format=2, nest_sbc=1, nest_znudge=12000.0,
                      nest_dznudge=2000.0, nest_tautop=30.0), 4, 4),
    }
    for tag, (s, n1, n2) in cases.items():
        run("nest_rst_%s_full" % tag, MPI, s, np=n1, files=[PFILE])
        run("nest_rst_%s_rst" % tag, MPI, dict(s, irst=1, rstnum=1), np=n2,
            restart_from="nest_rst_%s_full" % tag, files=[PFILE])
        compare("nest_rst_%s_full" % tag, "nest_rst_%s_rst" % tag, "cm1out_t000003.nc")
        ext = "nc" if s["restart_format"] == 2 else None
        if ext:
            compare("nest_rst_%s_full" % tag, "nest_rst_%s_rst" % tag, "cm1rst_000002.nc")


TESTS = dict(parent=t_parent, same=t_same, fine=t_fine, mpi=t_mpi, rst=t_rst)

if __name__ == "__main__":
    names = sys.argv[1:]
    if names == ["all"]:
        names = list(TESTS)
    for n in names:
        print("==== %s" % n)
        TESTS[n]()
