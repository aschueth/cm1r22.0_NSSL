"""
LQG storm-centering (automove, src/autotrans.F) tests.

    python3 test_lqg.py <case> [np] [baseline_cm1.exe]

cases:
    off    automove = 0 must be bit-identical to a build without autotrans
           (give that build's cm1.exe as the 3rd argument)
    sc     automove = 1 (supercell, default WK case), 2 h:  storm tracking
    rst    automove = 1, 2 (and 3 with 4th argument 123):  restarts (binary
           and netcdf) reproduce the full run bit for bit
    adt    automove = 1 with adapt_dt = 1:  tracking, and a restart (netcdf)
           reproduces the full run bit for bit
    dtinv  automove = 1 with dtl = 7.5 and 3.75 (fixed):  the tracks should
           be close (the filter and controller are the same in time)
    tor    automove = 3 (tornado) on the supercell case:  only checks that
           it runs (and tor500, rst with 3):  with the 500 m averaging radius
           (tor_rcrit) there are no points to average at dx = 2 km and very
           few at 500 m.  Tests of the tracking need a tornado-scale vortex
           and dx of ~20 m.
    qlcs   automove = 2 (QLCS), CM1's cold-pool case (iinit = 2):  tracking
    qlcs_noobs  automove = 2 on the supercell case (no cold pool colder than
           -4 K at first):  the observation falls back to the domain centre
    spinup restart an automove = 0 run with automove = 1 (spin-up first,
           then storm-centering)
    cpfrac automove = 2 cold-pool threshold (lqg_cp_frac):  the default
           (fixed -4 K) is bit-identical to a build without it (give that
           build's cm1.exe as the 3rd argument), and restarts (binary and
           netcdf) with lqg_cp_frac = 0.3 reproduce the full run
    line   automove = 2 on a squall line from a line thermal (iinit = 8,
           Weisman-Klemp sounding, 10 m/s of shear over 2.5 km, 240 x 40 km,
           dx = 1 km, 4 h):  fixed -4 K (lqg_cp_frac = 0) vs relative
           (lqg_cp_frac = 0.3)

(1 vs 2 processors are not compared:  stock CM1 r22 differs between them
for this case even with automove = 0.)
"""
import os, sys, glob
import numpy as np
from rt import run, compare, ROOT, RUNS

EXE = os.path.join(ROOT, "build_serial", "run", "cm1.exe")
EXE_MPI = os.path.join(ROOT, "build_mpi", "run", "cm1.exe")

# default namelist (WK supercell, imove=1, umove=12.5, vmove=3), netcdf output
BASE = dict(output_format=2, timax=1800.0, tapfrq=600.0, statfrq=60.0)
# QLCS mode (automove = 2) needs a cold pool:  CM1's cold pool (west half of
# the domain, -6 K at the ground, 2.5 km deep), periodic north-south
QLCS = dict(iinit=2, sbc=1, nbc=1)
# squall line from a line thermal (north-south, random perturbations),
# periodic north-south
LINE = dict(iinit=8, isnd=5, iwnd=1, nx=240, ny=40, nz=40, dx=1000.0, dy=1000.0, dtl=6.0,
            sbc=1, nbc=1, wbc=2, ebc=2, umove=0.0, vmove=0.0, automove=2,
            timax=14400.0, tapfrq=900.0, statfrq=60.0)


def exe(np_):
    return EXE_MPI if np_ > 1 else EXE


def lqg_series(name):
    import netCDF4
    # (a restart with changed settings writes a new series, cm1out_stats.02.nc)
    s = netCDF4.Dataset(sorted(glob.glob(os.path.join(RUNS, name, "cm1out_stats*.nc")))[-1])
    t = s["time"][:]
    return t, {v: s[v][:] for v in ("X_kal11", "X_kal21", "X_kal31", "X_kal41",
                                    "X_lqg11", "X_lqg21", "X_lqg31", "X_lqg41")}


if __name__ == "__main__":
    case = sys.argv[1]
    np_ = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    if case == "off":
        base_exe = sys.argv[3]
        base_nml = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(base_exe))),
                                "run", "namelist.input")
        run("lqg_off_new", exe(np_), dict(BASE, automove=0), np=np_)
        run("lqg_off_old", base_exe, BASE, np=np_, namelist=base_nml)
        for f in sorted(glob.glob(os.path.join(RUNS, "lqg_off_new", "cm1out_*.nc"))):
            compare("lqg_off_new", "lqg_off_old", os.path.basename(f))
    elif case == "sc":
        run("lqg_sc", exe(np_), dict(BASE, automove=1, timax=7200.0, tapfrq=900.0), np=np_)
        t, x = lqg_series("lqg_sc")
        for i in range(0, len(t), 10):
            print("t=%5.0f  Kalman pos (%7.0f,%7.0f) vel (%5.2f,%5.2f)   LQG pos (%7.0f,%7.0f) vel=umove,vmove (%5.2f,%5.2f)" % (
                t[i], x["X_kal11"][i], x["X_kal21"][i], x["X_kal31"][i], x["X_kal41"][i],
                x["X_lqg11"][i], x["X_lqg21"][i], x["X_lqg31"][i], x["X_lqg41"][i]))
    elif case == "rst":
        for am in [int(a) for a in (sys.argv[3] if len(sys.argv) > 3 else '12')]:
            for fmt in (1, 2):
                s = dict(BASE, automove=am, timax=2400.0, tapfrq=600.0, rstfrq=1200.0, restart_format=fmt)
                if am == 2:
                    s.update(QLCS)
                if am == 3:
                    s.update(timax=3600.0, rstfrq=1800.0)
                full = "lqg_rst_full_np%d_a%d_f%d" % (np_, am, fmt)
                rst = "lqg_rst_rst_np%d_a%d_f%d" % (np_, am, fmt)
                run(full, exe(np_), s, np=np_)
                run(rst, exe(np_), dict(s, irst=1, rstnum=1), np=np_, restart_from=full)
                for b in sorted(os.path.basename(f) for f in glob.glob(os.path.join(RUNS, full, "cm1out_t0*.nc")))[-2:]:
                    compare(full, rst, b)
    elif case == "qlcs":
        run("lqg_qlcs", exe(np_), dict(BASE, automove=2, timax=3600.0, **QLCS), np=np_)
        t, x = lqg_series("lqg_qlcs")
        for i in range(0, len(t), 10):
            print("t=%5.0f  Kalman x %7.0f u %5.2f   LQG x %7.0f umove %5.2f" % (
                t[i], x["X_kal11"][i], x["X_kal31"][i], x["X_lqg11"][i], x["X_lqg31"][i]))
    elif case == "qlcs_noobs":
        run("lqg_qlcs_noobs", exe(np_), dict(BASE, automove=2, timax=3600.0), np=np_)
        t, x = lqg_series("lqg_qlcs_noobs")
        for i in range(0, len(t), 10):
            print("t=%5.0f  Kalman x %7.0f u %5.2f   LQG x %7.0f umove %5.2f" % (
                t[i], x["X_kal11"][i], x["X_kal31"][i], x["X_lqg11"][i], x["X_lqg31"][i]))
    elif case == "cpfrac":
        base_exe = sys.argv[3]
        base_nml = os.path.join(os.path.dirname(os.path.dirname(base_exe)), "run", "namelist.input")
        s = dict(BASE, automove=2, timax=1800.0, **QLCS)
        run("lqg_cpf_new", exe(np_), s, np=np_)
        run("lqg_cpf_old", base_exe, s, np=np_, namelist=base_nml)
        for f in sorted(glob.glob(os.path.join(RUNS, "lqg_cpf_new", "cm1out_*.nc"))):
            compare("lqg_cpf_new", "lqg_cpf_old", os.path.basename(f))
        for fmt in (1, 2):
            s = dict(BASE, automove=2, lqg_cp_frac=0.3, timax=2400.0, tapfrq=600.0, rstfrq=1200.0,
                     restart_format=fmt, **QLCS)
            full, rst = "lqg_cpf_full_f%d" % fmt, "lqg_cpf_rst_f%d" % fmt
            run(full, exe(np_), s, np=np_)
            run(rst, exe(np_), dict(s, irst=1, rstnum=1), np=np_, restart_from=full)
            for b in ("cm1out_t000004.nc", "cm1out_t000005.nc"):
                compare(full, rst, b)
    elif case == "line":
        for tag, f in (("fix", 0.0), ("rel", 0.3)):
            run("lqg_line_" + tag, exe(np_), dict(BASE, lqg_cp_frac=f, **LINE), np=np_,
                timeout=12 * 3600)
    elif case == "spinup":
        s = dict(BASE, automove=0, timax=1200.0, rstfrq=1200.0, restart_format=2)
        run("lqg_spin0", exe(np_), s, np=np_)
        run("lqg_spin1", exe(np_), dict(s, automove=1, timax=3600.0, irst=1, rstnum=1),
            np=np_, restart_from="lqg_spin0")
        t, x = lqg_series("lqg_spin1")
        for i in range(0, len(t), 10):
            print("t=%5.0f  Kalman pos (%7.0f,%7.0f)   umove,vmove (%5.2f,%5.2f)" % (
                t[i], x["X_kal11"][i], x["X_kal21"][i], x["X_lqg31"][i], x["X_lqg41"][i]))
    elif case == "adt":
        s = dict(BASE, automove=1, adapt_dt=1, timax=3600.0, tapfrq=900.0, rstfrq=1800.0, restart_format=2)
        run("lqg_adt_full", exe(np_), s, np=np_)
        run("lqg_adt_rst", exe(np_), dict(s, irst=1, rstnum=1), np=np_, restart_from="lqg_adt_full")
        for b in ("cm1out_t000004.nc", "cm1out_t000005.nc"):
            compare("lqg_adt_full", "lqg_adt_rst", b)
    elif case == "dtinv":
        for tag, d in (("75", 7.5), ("375", 3.75)):
            run("lqg_dt" + tag, exe(np_), dict(BASE, automove=1, dtl=d, timax=5400.0, tapfrq=900.0), np=np_)
        ta, xa = lqg_series("lqg_dt75")
        tb, xb = lqg_series("lqg_dt375")
        for i in range(0, len(ta), 10):
            j = int(np.argmin(abs(tb - ta[i])))
            print("t=%5.0f  dt=7.5: pos (%7.0f,%7.0f) umove,vmove (%5.2f,%5.2f)   dt=3.75: pos (%7.0f,%7.0f) umove,vmove (%5.2f,%5.2f)" % (
                ta[i], xa["X_lqg11"][i], xa["X_lqg21"][i], xa["X_lqg31"][i], xa["X_lqg41"][i],
                xb["X_lqg11"][j], xb["X_lqg21"][j], xb["X_lqg31"][j], xb["X_lqg41"][j]))
    elif case == "tor":
        run("lqg_tor", exe(np_), dict(BASE, automove=3, timax=5400.0, tapfrq=900.0), np=np_)
        t, x = lqg_series("lqg_tor")
        for i in range(0, len(t), 10):
            print("t=%5.0f  Kalman pos (%7.0f,%7.0f) vel (%5.2f,%5.2f)   umove,vmove (%5.2f,%5.2f)" % (
                t[i], x["X_kal11"][i], x["X_kal21"][i], x["X_kal31"][i], x["X_kal41"][i],
                x["X_lqg31"][i], x["X_lqg41"][i]))
    elif case == "tor500":
        # 500 m grid (48 km domain), vorticity output:  the vortex centre
        # found by tornado_obs vs. the low-level vertical vorticity maximum
        s = dict(BASE, automove=3, dx=500.0, dy=500.0, nx=96, ny=96, dtl=3.0, timax=5400.0,
                 tapfrq=900.0, output_vort=1)
        run("lqg_tor500", exe(np_), s, np=np_, timeout=7200)
        import csv, netCDF4
        rows = list(csv.DictReader(open(os.path.join(RUNS, "lqg_tor500", "cm1out_lqg.csv"))))
        for f in sorted(glob.glob(os.path.join(RUNS, "lqg_tor500", "cm1out_t0*.nc")))[1:]:
            d = netCDF4.Dataset(f)
            t = float(d["time"][0])
            r = min(rows, key=lambda q: abs(float(q["time"]) - t))
            xo = (float(r["obs_x"]) - float(r["xlqr_x"])) / 1000.0
            yo = (float(r["obs_y"]) - float(r["xlqr_y"])) / 1000.0
            z = d["zvort"][0, 0]
            dims = d["zvort"].dimensions
            xf, yf = d[dims[-1]][:], d[dims[-2]][:]
            j, i = np.unravel_index(np.argmax(z), z.shape)
            print("t=%5.0f  obs_ok %s vt %6.2f r %5.0f   obs (%6.2f,%6.2f) km   max zvort(k=1) %.4f at (%6.2f,%6.2f) km" % (
                t, r["obs_ok"], float(r["obs_aux1"]), float(r["obs_aux2"]), xo, yo, z[j, i], xf[i], yf[j]))
    else:
        raise SystemExit(__doc__)
