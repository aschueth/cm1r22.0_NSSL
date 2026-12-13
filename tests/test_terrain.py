"""
Terrain from the external data (ext_read = 1, ext_terrain = 1).

    python3 test_terrain.py <case> [np] [baseline_cm1.exe]

cases:
    reg       ext_terrain = 0 (default) is bit-identical to a build without
              ext_terrain (3rd argument):  HRRR GRIB (sc_quick) and WRF
              (synthetic wrfout from HRRR) input
    flat      flat terrain (500 m MSL) through ext_terrain = 1 vs the
              flattening path (ext_terrain = 0):  uniform flow and a dry
              warm bubble;  the differences should be at round-off level
    rest      resting, stable atmosphere (N = 0.01) over a 1 km bell hill
              (a = 10 km) for 6 h:  spurious winds, ext_terrain = 1 vs stock
              CM1 with the same terrain (itern = 4) and sounding (isnd = 7)
    sc        supercell (Weisman-Klemp sounding, quarter-circle hodograph,
              1 K bubble as iinit = 1) crossing an 800 m N-S ridge 30 km
              east of the bubble, 2.5 h:  ext_terrain = 1 vs stock CM1 (same
              terrain, sounding and bubble) and vs the same storm over flat
              ground (ext_terrain = 1, flat)
    real      HRRR 2026-05-13 12Z f03-f09 over the Front Range (3 km, 300 km
              domain, 1.5-4 km terrain), 6 h, clear air:  drift from HRRR
              (u, v, theta away from the relaxation zone, every hour, vs the
              HRRR fields in cm1ext.nc), ext_terrain = 1 vs 0 (flattened)
    rst       the supercell over the ridge, 1 h:  restarts (binary and netCDF,
              from 30 min) reproduce the full run, and np (2nd argument,
              eg 4) processors reproduce 1, bit for bit
    hill      uniform flow (U = 10 m/s, N = 0.01) over a 400 m bell hill
              (Nh/U = 0.4) for 3 h:  mountain waves, ext_terrain = 1 vs
              stock CM1 (open boundaries), and linear theory (w at the
              ground, u w momentum flux)
"""
import glob, os, sys
import numpy as np
import netCDF4
from rt import run, compare, ROOT, RUNS
import synth_wrfout as sw

EXE = os.path.join(ROOT, "build_serial", "run", "cm1.exe")
EXE_MPI = os.path.join(ROOT, "build_mpi", "run", "cm1.exe")
DATA = os.path.join(os.path.dirname(ROOT), "hrrr_data")
SYN = os.path.join(RUNS, "terrain_data")
CTRLAT, CTRLON = 40.0, -105.0

# dry idealized setup:  1 km, 48 levels of 375 m (top 18 km), free slip,
# no surface fluxes, radiation or Coriolis, Rayleigh damping above 12 km
IDEAL = dict(nx=80, ny=80, nz=48, dx=1000.0, dy=1000.0, dz=375.0, dtl=6.0,
             tapfrq=1800.0, statfrq=-60.0, output_format=2, imoist=0, ptype=0,
             cm1setup=1, sfcmodel=0, isfcflx=0, radopt=0, icor=0, irdamp=1, zd=12000.0,
             wbc=2, ebc=2, sbc=2, nbc=2, apmasscon=0, isnd=7, iinit=0, imove=0,
             umove=0.0, vmove=0.0, lspgrad=0, ctrlat=CTRLAT, ctrlon=CTRLON,
             output_zs=1, output_w=1)


# bookkeeping in the restart files, not model state:  output record count
# and the parcel-output time (they differ after a restart in all runs, not
# only with terrain);  the processor layout, and the domain-total budget
# diagnostics (summed over processors in a different order)
RST_BOOK = ("time", "nrec", "prcltim")
MPI_BOOK = ("numprocs", "ppnode", "myi2", "myj2", "qbudget", "asq")


def exe(np_):
    return EXE_MPI if np_ > 1 else EXE


def bell(h0, a, base=300.0):
    def h(X, Y):
        return base + h0 / (1.0 + (X ** 2 + Y ** 2) / a ** 2) ** 1.5
    return h


def make_ext(name, hgt_fn, env, hours=(0, 6), bubble=None, nx=100, dx=1000.0, ny=None):
    os.makedirs(SYN, exist_ok=True)
    g = sw.Grid(nx, ny or nx, dx, CTRLAT, CTRLON)
    X, Y = g.mesh()
    path = os.path.join(SYN, name + ".nc")
    times = ["2026-06-01_%02d:00:00" % h for h in hours]
    sw.write(path, g, hgt_fn(X, Y), env, times, bubble=bubble)
    return path


def ext_run(name, path, settings, np_=1, terrain=1):
    s = dict(IDEAL, **settings)
    s.update(ext_read=1, ext_type="'wrf'", ext_files="'%s'" % os.path.basename(path),
             ext_terrain=terrain, terrain_flag=(terrain == 1))
    return run(name, exe(np_), s, np=np_, files=[path])


def stock_run(name, zs, sounding, settings, np_=1):
    """stock CM1:  terrain zs (CM1 interior grid) from perts.dat (itern = 4)"""
    os.makedirs(SYN, exist_ok=True)
    pf = os.path.join(SYN, name + "_perts.dat")
    np.asarray(zs, dtype="<f4").tofile(pf)
    snd = os.path.join(SYN, name + "_sounding")
    open(snd, "w").write(sounding)
    d = os.path.join(SYN, name + "_files")
    os.makedirs(d, exist_ok=True)
    for src, dst in ((pf, "perts.dat"), (snd, "input_sounding")):
        tgt = os.path.join(d, dst)
        if os.path.lexists(tgt):
            os.remove(tgt)
        os.symlink(src, tgt)
    s = dict(IDEAL, **settings)
    s.update(terrain_flag=True, itern=4)
    return run(name, exe(np_), s, np=np_,
               copy_files=[os.path.join(d, "perts.dat"), os.path.join(d, "input_sounding")])


def outs(name):
    return sorted(glob.glob(os.path.join(RUNS, name, "cm1out_t[0-9]*.nc")) + glob.glob(os.path.join(RUNS, name, "cm1out_[0-9]*.nc")))


def field(f, v):
    return np.asarray(netCDF4.Dataset(f)[v][0], dtype="f8")


def winds(name):
    """time, max |u|, |v|, |w| of each output (u relative to its initial value)"""
    fs = outs(name)
    u0 = field(fs[0], "u")
    rows = []
    for f in fs:
        nc = netCDF4.Dataset(f)
        t = float(nc["time"][0])
        u = np.asarray(nc["u"][0], "f8") - u0
        rows.append((t, np.abs(u).max(), np.abs(np.asarray(nc["v"][0])).max(),
                     np.abs(np.asarray(nc["w"][0])).max()))
    return rows


def track(name, x0=0.0, y0=0.0, r=20.0):
    """the main updraft:  time, max w between 3 and 7 km above the ground,
    and its x, y (km), searched within r (km) of its previous position
    (starting at x0, y0), so storms that form elsewhere are not followed"""
    rows = []
    for f in outs(name):
        nc = netCDF4.Dataset(f)
        w = np.asarray(nc["w"][0], "f8")
        z = np.asarray(nc["zf"][:], "f8")
        z = z * (1000.0 if z.max() < 100 else 1.0)
        ks = (z >= 3000.0) & (z <= 7000.0)
        X, Y = np.meshgrid(np.asarray(nc["xh"][:], "f8"), np.asarray(nc["yh"][:], "f8"))
        sub = np.where(np.hypot(X - x0, Y - y0)[None] <= r, w[ks], -1e9)
        k, j, i = np.unravel_index(sub.argmax(), sub.shape)
        rows.append((float(nc["time"][0]), sub.max(), float(nc["xh"][i]), float(nc["yh"][j])))
        if sub.max() > 10.0:
            x0, y0 = rows[-1][2], rows[-1][3]
    return rows


def rain(name):
    """max accumulated rain (cm), area of > 1 cm (km2) and its centroid"""
    nc = netCDF4.Dataset(outs(name)[-1])
    r = np.asarray(nc["rain"][0], "f8")
    X, Y = np.meshgrid(np.asarray(nc["xh"][:]), np.asarray(nc["yh"][:]))
    m = r > 1.0
    dx = float(nc["xh"][1] - nc["xh"][0])
    return (r.max(), m.sum() * dx * dx, (X[m].mean() if m.any() else np.nan), (Y[m].mean() if m.any() else np.nan))


def drift(name, margin=12):
    """rms difference of u, v, theta from the external fields (cm1ext.nc, on
    the CM1 grid) at each output time:  hour, (u, v, th) at the 3 lowest
    levels, (u, v, th) at all levels;  margin points off each side"""
    e = netCDF4.Dataset(os.path.join(RUNS, name, "cm1ext.nc"))
    te = np.asarray(e["time"][:])
    th0 = np.asarray(e["th0"][:], "f8")
    rows = []
    for f in outs(name):
        nc = netCDF4.Dataset(f)
        t = float(nc["time"][0])
        n = int(np.argmin(np.abs(te - t)))
        if abs(te[n] - t) > 1.0:
            continue
        sc = 1000.0 if float(np.abs(nc["xh"][:]).max()) < 1e4 else 1.0
        row = [t / 3600.0]
        out = {}
        for v, xa, ya in (("u", "xf", "yh"), ("v", "xh", "yf"), ("th", "xh", "yh")):
            a = np.asarray(nc[v][0], "f8")
            xm, ym = np.asarray(nc[xa][:], "f8") * sc, np.asarray(nc[ya][:], "f8") * sc
            xe, ye = np.asarray(e[xa][:], "f8"), np.asarray(e[ya][:], "f8")
            ii = np.array([np.argmin(np.abs(xe - x)) for x in xm])
            jj = np.array([np.argmin(np.abs(ye - y)) for y in ym])
            b = np.asarray(e[v][n], "f8")[:, jj][:, :, ii]
            if v == "th":
                b = b + th0[:, None, None]
            d = (a - b)[:, margin:-margin, margin:-margin]
            out[v] = (np.sqrt((d[:3] ** 2).mean()), np.sqrt((d ** 2).mean()))
        row += [out[v][0] for v in ("u", "v", "th")] + [out[v][1] for v in ("u", "v", "th")]
        rows.append(tuple(row))
    return rows


def drag(name):
    """x pressure drag on the terrain, sum of p dzs/dx at the lowest level (N)"""
    out = []
    for f in outs(name)[1:]:
        nc = netCDF4.Dataset(f)
        zs = np.asarray(nc["zs"][:], "f8").squeeze()
        p = np.asarray(nc["prs"][0, 0], "f8")
        dx = float(nc["xh"][1] - nc["xh"][0]) * (1000.0 if float(nc["xh"][1] - nc["xh"][0]) < 50 else 1.0)
        out.append((p * np.gradient(zs, dx, axis=1)).sum() * dx * dx)
    return out


def diff(a, b, vars_=("u", "v", "w", "th", "prs")):
    """max |a - b| of each variable, over all outputs"""
    out = {}
    for fa, fb in zip(outs(a), outs(b)):
        na, nb = netCDF4.Dataset(fa), netCDF4.Dataset(fb)
        for v in vars_:
            if v in na.variables and v in nb.variables:
                d = np.abs(np.asarray(na[v][:], "f8") - np.asarray(nb[v][:], "f8")).max()
                out[v] = max(out.get(v, 0.0), d)
    return out


def main(case, np_, base_exe):
    ok = True
    if case == "reg":
        import test_ext
        # HRRR GRIB, 3 km, 30 min
        s = test_ext.base(100, 3000.0, 45, 400.0, 10.0, 1800.0, 600.0)
        files = test_ext.hrrr("20240524_18z", [28, 29])
        s["ext_files"] = ",".join("'%s'" % os.path.basename(f) for f in files)
        run("ter_reg_hrrr_new", exe(np_), s, np=np_, files=files)
        bnml = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(base_exe))), "run", "namelist.input")
        run("ter_reg_hrrr_old", base_exe, s, np=np_, files=files, namelist=bnml)
        ok &= len(outs("ter_reg_hrrr_new")) > 0
        for f in outs("ter_reg_hrrr_new"):
            ok &= compare("ter_reg_hrrr_new", "ter_reg_hrrr_old", os.path.basename(f)) == 0.0
        # WRF reader (wrfout converted from HRRR)
        wf = os.path.join(DATA, "synthetic_wrf", "wrfout_test.nc")
        nc = netCDF4.Dataset(wf)
        lat = float(nc["XLAT"][0].mean())
        lon = float(nc["XLONG"][0].mean())
        s2 = dict(s, ext_type="'wrf'", ext_files="'wrfout_test.nc'", ctrlat=round(lat, 2),
                  ctrlon=round(lon, 2), nx=60, ny=60, timax=600.0, tapfrq=300.0)
        run("ter_reg_wrf_new", exe(np_), s2, np=np_, files=[wf])
        run("ter_reg_wrf_old", base_exe, s2, np=np_, files=[wf], namelist=bnml)
        ok &= len(outs("ter_reg_wrf_new")) > 0
        for f in outs("ter_reg_wrf_new"):
            ok &= compare("ter_reg_wrf_new", "ter_reg_wrf_old", os.path.basename(f)) == 0.0

    elif case == "flat":
        env = sw.stable_env(u0=10.0, v0=3.0)
        bub = lambda X, Y, Z: 2.0 * np.maximum(0.0, 1.0 - np.sqrt((X / 8e3) ** 2 + (Y / 8e3) ** 2 + ((Z - 2e3) / 1.5e3) ** 2)) ** 2
        p = make_ext("flat", lambda X, Y: 500.0 + 0 * X, env, hours=(0, 3), bubble=bub)
        st = dict(timax=7200.0)
        ext_run("ter_flat_t1", p, st, np_, terrain=1)
        ext_run("ter_flat_t0", p, st, np_, terrain=0)
        d = diff("ter_flat_t1", "ter_flat_t0")
        w = winds("ter_flat_t0")
        print("  max |w| of the flat run (bubble):  %.3f m/s" % max(r[3] for r in w))
        print("  ext_terrain = 1 vs 0 (flat), max differences:  " +
              "  ".join("%s %.2e" % kv for kv in d.items()))
        ok &= d["w"] < 1e-3 * max(r[3] for r in w) + 1e-4

    elif case in ("rest", "hill"):
        if case == "rest":
            env = sw.stable_env()
            h = bell(1000.0, 10000.0)
            st = dict(timax=21600.0)
            hours = (0, 6)
        else:
            env = sw.stable_env(u0=10.0)
            h = bell(400.0, 10000.0)
            st = dict(timax=10800.0)
            hours = (0, 3)
        p = make_ext(case, h, env, hours=hours)
        ext_run("ter_%s_ext" % case, p, st, np_)
        f0 = outs("ter_%s_ext" % case)[0]
        zs = field(f0, "zs")
        zdat = float(netCDF4.Dataset(os.path.join(RUNS, "ter_%s_ext" % case, "cm1ext.nc")).zdatum)
        snd = os.path.join(SYN, case + "_snd")
        sw.write_sounding(snd, env, zdat=zdat)
        stock_run("ter_%s_stock" % case, zs, open(snd).read(), st, np_)
        for name in ("ter_%s_ext" % case, "ter_%s_stock" % case):
            print("  %s:" % name)
            for t, du, dv, ww in winds(name):
                print("    t = %6.0f s   max |u - u(0)| %.4f   |v| %.4f   |w| %.4f m/s" % (t, du, dv, ww))
        d = diff("ter_%s_ext" % case, "ter_%s_stock" % case)
        print("  ext vs stock, max differences:  " + "  ".join("%s %.3g" % kv for kv in d.items()))
        if case == "rest":
            # spurious winds:  small, and not growing
            w = winds("ter_rest_ext")
            print("  spurious |u|, |v| < 0.05 m/s:  max %.4f" % max(max(r[1], r[2]) for r in w))
            ok &= max(max(r[1], r[2]) for r in w) < 0.05
            ok &= w[-1][1] < 1.5 * max(r[1] for r in w[:len(w) // 2 + 1])
        else:
            # surface pressure drag vs linear theory (Smith 1980, 3-D bell,
            # hydrostatic):  D = pi/4 rho0 N U h0^2 a
            dl = np.pi / 4 * 1.17 * 0.01 * 10.0 * 400.0 ** 2 * 1.0e4
            for name in ("ter_hill_ext", "ter_hill_stock"):
                dr = drag(name)
                late = np.mean(dr[len(dr) // 2:])
                print("  %s:  drag (1e8 N) %s   mean of the 2nd half %.3f   linear %.3f" %
                      (name, " ".join("%.3f" % x for x in np.array(dr) / 1e8), late / 1e8, dl / 1e8))
                if name == "ter_hill_ext":
                    ok &= abs(late / dl - 1.0) < 0.1
    elif case == "sc":
        env = sw.wk_env(du=-7.0, dv=-3.0)
        def bub(X, Y, Z):          # CM1 iinit = 1 (init3d.F)
            beta = np.sqrt((X / 1e4) ** 2 + (Y / 1e4) ** 2 + ((Z - 1400.0) / 1400.0) ** 2)
            return np.where(beta < 1.0, np.cos(0.5 * np.pi * beta) ** 2, 0.0)
        ridge = lambda X, Y: 800.0 * np.exp(-((X - 30e3) / 8e3) ** 2)
        st = dict(nx=140, ny=100, nz=50, dz=400.0, timax=9000.0, tapfrq=900.0, zd=15000.0,
                  imoist=1, ptype=5, output_rain=1, output_dbz=1)
        pr = make_ext("sc_ridge", ridge, env, hours=(0, 3), bubble=bub, nx=170, ny=130)
        pf = make_ext("sc_flat", lambda X, Y: 0.0 * X, env, hours=(0, 3), bubble=bub, nx=170, ny=130)
        if not os.environ.get("TER_ANALYZE"):
            ext_run("ter_sc_ext", pr, st, np_)
            ext_run("ter_sc_flat", pf, st, np_)
        zs = field(outs("ter_sc_ext")[0], "zs")
        zdat = float(netCDF4.Dataset(os.path.join(RUNS, "ter_sc_ext", "cm1ext.nc")).zdatum)
        snd = os.path.join(SYN, "sc_snd")
        sw.write_sounding(snd, env, zdat=zdat)
        if not os.environ.get("TER_ANALYZE"):
            stock_run("ter_sc_stock", zs, open(snd).read(), dict(st, iinit=1), np_)
        tr = {n: track(n) for n in ("ter_sc_ext", "ter_sc_stock", "ter_sc_flat")}
        print("  updraft (max w at 3-7 km AGL):  t (min), w (m/s), x, y (km)")
        print("    %5s  %-24s %-24s %-24s" % ("t", "ext (ridge)", "stock (ridge)", "ext (flat)"))
        for rows in zip(*tr.values()):
            print("    %5.0f  " % (rows[0][0] / 60) + " ".join("%5.1f %6.1f %6.1f     " % r[1:] for r in rows))
        sep = [np.hypot(a[2] - b[2], a[3] - b[3]) for a, b in zip(tr["ter_sc_ext"], tr["ter_sc_stock"])]
        print("  ext vs stock main-updraft separation (km):  " + " ".join("%.1f" % x for x in sep))
        rr = {}
        for n in tr:
            rr[n] = rain(n)
            print("  %-14s rain:  max %.2f cm, area > 1 cm %5.0f km2, centroid x %.1f y %.1f km" % ((n,) + rr[n]))
        # ext_terrain = 1 reproduces stock CM1 over the same ridge:  the main
        # updraft while it lasts (to 1 h, before the storms diverge), and the
        # rain swath
        e, k = tr["ter_sc_ext"], tr["ter_sc_stock"]
        ok &= max(sep[:5]) < 5.0
        ok &= all(abs(a[1] - b[1]) < 0.15 * max(a[1], b[1]) for a, b in zip(e[2:5], k[2:5]))
        a, b = rr["ter_sc_ext"], rr["ter_sc_stock"]
        ok &= abs(a[1] / b[1] - 1.0) < 0.25 and np.hypot(a[2] - b[2], a[3] - b[3]) < 10.0
    elif case == "real":
        import test_ext
        s = test_ext.base(100, 3000.0, 45, 400.0, 10.0, 21600.0, 3600.0)
        s.update(ctrlat=39.75, ctrlon=-105.0, output_zs=1)
        files = test_ext.hrrr("20260513_12z", range(3, 10))
        s["ext_files"] = ",".join("'%s'" % os.path.basename(f) for f in files)
        res = {}
        for t in (1, 0):
            name = "ter_real_t%d" % t
            run(name, exe(np_), dict(s, ext_terrain=t, terrain_flag=(t == 1)), np=np_, files=files,
                timeout=6 * 3600)
            res[t] = drift(name)
        print("  rms difference from HRRR, interior (u, v m/s; theta K), 3 lowest levels / all levels:")
        print("    hour   ext_terrain = 1                      ext_terrain = 0 (flattened)")
        for r1, r0 in zip(res[1], res[0]):
            print("    %4.0f   " % r1[0] + " ".join("%5.2f" % x for x in r1[1:]) + "    " +
                  " ".join("%5.2f" % x for x in r0[1:]))
        ok &= len(res[1]) == 7
        ok &= all(np.isfinite(r[1:]).all() for r in res[1])
        ok &= res[1][-1][2] <= 1.2 * res[0][-1][2]
    elif case == "rst":
        env = sw.wk_env(du=-7.0, dv=-3.0)
        def bub(X, Y, Z):
            beta = np.sqrt((X / 1e4) ** 2 + (Y / 1e4) ** 2 + ((Z - 1400.0) / 1400.0) ** 2)
            return np.where(beta < 1.0, np.cos(0.5 * np.pi * beta) ** 2, 0.0)
        ridge = lambda X, Y: 800.0 * np.exp(-((X - 30e3) / 8e3) ** 2)
        pr = make_ext("sc_ridge", ridge, env, hours=(0, 3), bubble=bub, nx=170, ny=130)
        st = dict(nx=140, ny=100, nz=50, dz=400.0, timax=3600.0, tapfrq=900.0, zd=15000.0,
                  imoist=1, ptype=5, output_rain=1, output_dbz=1, rstfrq=1800.0)
        for fmt in (1, 2):
            full = "ter_rst_full%d" % fmt
            ext_run(full, pr, dict(st, restart_format=fmt), 1)
            s2 = dict(IDEAL, **dict(st, restart_format=fmt, irst=1, rstnum=1))
            s2.update(ext_read=1, ext_type="'wrf'", ext_files="'%s'" % os.path.basename(pr),
                      ext_terrain=1, terrain_flag=True)
            run("ter_rst_rst%d" % fmt, EXE, s2, np=1, files=[pr], restart_from=full)
            for f in outs("ter_rst_rst%d" % fmt):
                ok &= compare(full, "ter_rst_rst%d" % fmt, os.path.basename(f)) == 0.0
            if fmt == 2:
                ok &= compare(full, "ter_rst_rst2", "cm1rst_000002.nc", skip=RST_BOOK) == 0.0
        if np_ > 1:
            ext_run("ter_rst_np%d" % np_, pr, dict(st, restart_format=2), np_)
            ok &= len(outs("ter_rst_np%d" % np_)) == len(outs("ter_rst_full2")) > 0
            for f in outs("ter_rst_full2"):
                ok &= compare("ter_rst_full2", "ter_rst_np%d" % np_, os.path.basename(f)) == 0.0
            ok &= compare("ter_rst_full2", "ter_rst_np%d" % np_, "cm1rst_000002.nc",
                          skip=RST_BOOK + MPI_BOOK) == 0.0
    else:
        raise SystemExit(__doc__)
    print("%-6s %s" % (case, "PASS" if ok else "FAIL"), flush=True)
    return ok


if __name__ == "__main__":
    case = sys.argv[1]
    np_ = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    base_exe = sys.argv[3] if len(sys.argv) > 3 else None
    main(case, np_, base_exe)
