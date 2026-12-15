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
    regt      static terrain (the supercell over the ridge, 1 h) is
              bit-identical to a build without the moving-terrain code
              (3rd argument)
    mrest     resting, stable atmosphere over a 1 km bell hill, the domain
              moving at 5 m/s (the terrain moves through the grid), 3 h:
              spurious ground-relative winds, vs the same with a fixed
              domain
    mslip     as mhill (fixed vs 5 m/s, 2 h) with a semi-slip lower
              boundary (bbc = 3, sfcmodel = 1, z0 = 0.1 m):  drag, w, u, and
              the friction velocity ust near the hill
    mhill     Galilean invariance:  U = 10 m/s over a 400 m bell hill, a
              fixed domain vs domains moving at 5 m/s (3 h) and 10 m/s
              (1.5 h;  no flow relative to the grid):  the surface drag,
              and w near the hill in ground-relative coordinates
    mrst      the supercell over the ridge on a domain moving at 5 m/s, 1 h:
              restarts (binary and netCDF, from 30 min) and np processors
              (2nd argument) reproduce the full run bit for bit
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


def drag(name, umove=0.0, x0=None, half=30.0):
    """x pressure drag on the terrain, sum of p' dzs/dx at the lowest level (N).
    x0 (km, ground coordinates):  only within half (km) of the terrain at x0,
    for a domain moving at umove;  p' is the pressure minus that of the
    environment (the first output's westmost column) at the same height"""
    out = []
    fs = outs(name)
    n0 = netCDF4.Dataset(fs[0])
    jm = n0["prs"].shape[2] // 2
    zr = np.asarray(n0["zhval"][0, :, jm, 1], "f8") if "zhval" in n0.variables else None
    lpr = np.log(np.asarray(n0["prs"][0, :, jm, 1], "f8"))
    for f in fs[1:]:
        nc = netCDF4.Dataset(f)
        zs = np.asarray(nc["zs"][:], "f8").squeeze()
        p = np.asarray(nc["prs"][0, 0], "f8")
        xh = np.asarray(nc["xh"][:], "f8")
        dxk = float(xh[1] - xh[0])
        dx = dxk * (1000.0 if dxk < 50 else 1.0)
        if zr is not None:
            z = np.asarray(nc["zhval"][0, 0], "f8")
            p = p - np.exp(np.interp(z, zr, lpr))
        g = p * np.gradient(zs, dx, axis=1)
        if x0 is not None:
            t = float(nc["time"][0])
            xc = x0 - umove * t / 1000.0
            g = g[:, np.abs(xh - xc) <= half]
        out.append(g.sum() * dx * dx)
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


def bell_at(h0, a, x0, base=300.0):
    def h(X, Y):
        return base + h0 / (1.0 + ((X - x0) ** 2 + Y ** 2) / a ** 2) ** 1.5
    return h


def shifted(name_m, name_f, umove, var="w", win=(5.0, 45.0, -20.0, 20.0), zmax=12000.0, u0=0.0):
    """ground-relative comparison (u:  of u - u0, the output u being relative
    to the domain):  the field of the moving run name_m and
    of the fixed run name_f at each common output time, in the window
    (x1, x2, y1, y2 in km, ground coordinates) below zmax (m AGL-free:  model
    levels whose sigma < zmax);  rows of (t, rms fixed, rms difference)"""
    rows = []
    ff = {round(float(netCDF4.Dataset(f)["time"][0])): f for f in outs(name_f)}
    for fm in outs(name_m):
        nm = netCDF4.Dataset(fm)
        t = round(float(nm["time"][0]))
        if t == 0 or t not in ff:
            continue
        nf = netCDF4.Dataset(ff[t])
        xh = np.asarray(nf["xh"][:], "f8")
        yh = np.asarray(nf["yh"][:], "f8")
        dx = xh[1] - xh[0]
        sh = int(round(umove * t / 1000.0 / dx))      # cells the domain has moved
        a = np.asarray(nf[var][0], "f8")
        b = np.asarray(nm[var][0], "f8")
        zv = np.asarray(nf["zh"][:] if "zh" in nf.variables else nf["z"][:], "f8")
        kk = np.where(zv < zmax / 1000.0 if zv.max() < 100 else zv < zmax)[0]
        ii = np.where((xh >= win[0]) & (xh <= win[1]))[0]
        jj = np.where((yh >= win[2]) & (yh <= win[3]))[0]
        if a.ndim == 2:
            A = a[jj][:, ii]
            B = b[jj][:, ii - sh]
            rows.append((t, float(np.sqrt(np.mean(A ** 2))), float(np.sqrt(np.mean((A - B) ** 2)))))
            continue
        if var == "w":
            kk = np.append(kk, kk[-1] + 1)
        A = a[kk][:, jj][:, :, ii]
        B = b[kk][:, jj][:, :, ii - sh]
        if var == "u":
            A = A - u0
            B = B + umove - u0
        rows.append((t, float(np.sqrt(np.mean(A ** 2))), float(np.sqrt(np.mean((A - B) ** 2)))))
    return rows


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
    elif case == "regt":
        if not base_exe:
            raise SystemExit("regt needs the baseline cm1.exe (3rd argument)")
        env = sw.wk_env(du=-7.0, dv=-3.0)
        def bub(X, Y, Z):
            beta = np.sqrt((X / 1e4) ** 2 + (Y / 1e4) ** 2 + ((Z - 1400.0) / 1400.0) ** 2)
            return np.where(beta < 1.0, np.cos(0.5 * np.pi * beta) ** 2, 0.0)
        ridge = lambda X, Y: 800.0 * np.exp(-((X - 30e3) / 8e3) ** 2)
        pr = make_ext("sc_ridge", ridge, env, hours=(0, 3), bubble=bub, nx=170, ny=130)
        st = dict(nx=140, ny=100, nz=50, dz=400.0, timax=3600.0, tapfrq=900.0, zd=15000.0,
                  imoist=1, ptype=5, output_rain=1, output_dbz=1)
        ext_run("ter_regt_new", pr, st, 1)
        s2 = dict(IDEAL, **st)
        s2.update(ext_read=1, ext_type="'wrf'", ext_files="'%s'" % os.path.basename(pr),
                  ext_terrain=1, terrain_flag=True)
        run("ter_regt_base", base_exe, s2, np=1, files=[pr])
        for f in outs("ter_regt_base"):
            ok &= compare("ter_regt_base", "ter_regt_new", os.path.basename(f)) == 0.0
    elif case == "mrest":
        env = sw.stable_env()
        h = bell_at(1000.0, 10000.0, 25000.0)
        p = make_ext("mrest", h, env, hours=(0, 3), nx=240)
        st = dict(nx=120, ny=120, timax=10800.0)
        ext_run("ter_mrest_fix", p, st, np_)
        ext_run("ter_mrest_mov", p, dict(st, imove=1, umove=5.0), np_)
        worst = {}
        for name in ("ter_mrest_fix", "ter_mrest_mov"):
            print("  %s  (ground-relative):" % name)
            w = winds(name)
            for t, du, dv, ww in w:
                print("    t = %6.0f s   max |u - u(0)| %.4f   |v| %.4f   |w| %.4f m/s" % (t, du, dv, ww))
            worst[name] = max(max(r[1], r[2]) for r in w)
        w = winds("ter_mrest_mov")
        print("  moving:  spurious |u|, |v| < 0.05 m/s:  max %.4f  (fixed %.4f)" %
              (worst["ter_mrest_mov"], worst["ter_mrest_fix"]))
        ok &= worst["ter_mrest_mov"] < 0.05
        ok &= w[-1][1] < 1.5 * max(r[1] for r in w[:len(w) // 2 + 1])
    elif case == "mhill":
        env = sw.stable_env(u0=10.0)
        h = bell_at(400.0, 10000.0, 25000.0)
        p = make_ext("mhill", h, env, hours=(0, 3), nx=240)
        st = dict(nx=120, ny=120, timax=10800.0)
        ext_run("ter_mhill_fix", p, st, np_)
        ext_run("ter_mhill_m5", p, dict(st, imove=1, umove=5.0), np_)
        ext_run("ter_mhill_m10", p, dict(st, imove=1, umove=10.0, timax=5400.0), np_)
        dl = np.pi / 4 * 1.17 * 0.01 * 10.0 * 400.0 ** 2 * 1.0e4
        dr = {n: drag(n, um, 25.0) for n, um in (("ter_mhill_fix", 0.0), ("ter_mhill_m5", 5.0),
                                                 ("ter_mhill_m10", 10.0))}
        for n, d in dr.items():
            print("  %-15s drag (1e8 N) %s   (linear %.3f)" % (n, " ".join("%.3f" % x for x in np.array(d) / 1e8), dl / 1e8))
        for n, um in (("ter_mhill_m5", 5.0), ("ter_mhill_m10", 10.0)):
            m = len(dr[n])
            rel = [abs(a / b - 1.0) for a, b in zip(dr[n], dr["ter_mhill_fix"][:m])]
            print("  %s vs fixed:  drag, relative difference %s" % (n, " ".join("%.3f" % x for x in rel)))
            ok &= max(rel[1:]) < 0.05
            for var in ("w", "u"):
                rows = shifted(n, "ter_mhill_fix", um, var=var, u0=10.0)
                print("  %s vs fixed:  %s near the hill (ground-relative), rms fixed / rms difference:  %s" %
                      (n, var, "  ".join("t=%d %.4f/%.4f" % r for r in rows)))
                ok &= all(r[2] < 0.1 * r[1] for r in rows if r[0] >= 3600)
    elif case == "mslip":
        # as mhill, with surface friction:  semi-slip lower boundary (bbc = 3,
        # sfcmodel = 1, z0 = 0.1 m, no heat fluxes);  the stress uses the
        # ground-relative wind (u + umove), so a domain moving at 5 m/s must
        # reproduce the fixed one
        env = sw.stable_env(u0=10.0)
        h = bell_at(400.0, 10000.0, 25000.0)
        p = make_ext("mslip", h, env, hours=(0, 3), nx=240)
        st = dict(nx=120, ny=120, timax=7200.0, bbc=3, sfcmodel=1, isfcflx=0,
                  set_znt=1, cnst_znt=0.1, output_sfcdiags=1)
        ext_run("ter_mslip_fix", p, st, np_)
        ext_run("ter_mslip_m5", p, dict(st, imove=1, umove=5.0), np_)
        # the same over flat ground:  how much of the difference is the moving
        # frame itself (advection relative to the grid) with a friction layer
        pf = make_ext("mslipflat", lambda X, Y: 300.0 + 0.0 * X, env, hours=(0, 3), nx=240)
        ext_run("ter_mslipflat_fix", pf, st, np_)
        ext_run("ter_mslipflat_m5", pf, dict(st, imove=1, umove=5.0), np_)
        for var in ("u", "ust"):
            rows = shifted("ter_mslipflat_m5", "ter_mslipflat_fix", 5.0, var=var, u0=10.0)
            print("  flat ground, m5 vs fixed:  %s, rms fixed / rms difference:  %s" %
                  (var, "  ".join("t=%d %.4f/%.4f" % r for r in rows)))
        dr = {n: drag(n, um, 25.0) for n, um in (("ter_mslip_fix", 0.0), ("ter_mslip_m5", 5.0))}
        for n, d in dr.items():
            print("  %-15s drag (1e8 N) %s" % (n, " ".join("%.3f" % x for x in np.array(d) / 1e8)))
        rel = [abs(a / b - 1.0) for a, b in zip(dr["ter_mslip_m5"], dr["ter_mslip_fix"])]
        print("  ter_mslip_m5 vs fixed:  drag, relative difference %s" % " ".join("%.3f" % x for x in rel))
        ok &= max(rel[1:]) < 0.05
        for var in ("w", "u", "ust"):
            rows = shifted("ter_mslip_m5", "ter_mslip_fix", 5.0, var=var, u0=10.0)
            print("  ter_mslip_m5 vs fixed:  %s near the hill (ground-relative), rms fixed / rms difference:  %s" %
                  (var, "  ".join("t=%d %.4f/%.4f" % r for r in rows)))
            ok &= all(r[2] < 0.1 * r[1] for r in rows if r[0] >= 3600)
    elif case == "mrst":
        env = sw.wk_env(du=-7.0, dv=-3.0)
        def bub(X, Y, Z):
            beta = np.sqrt((X / 1e4) ** 2 + (Y / 1e4) ** 2 + ((Z - 1400.0) / 1400.0) ** 2)
            return np.where(beta < 1.0, np.cos(0.5 * np.pi * beta) ** 2, 0.0)
        ridge = lambda X, Y: 800.0 * np.exp(-((X - 30e3) / 8e3) ** 2)
        pr = make_ext("sc_ridge_m", ridge, env, hours=(0, 3), bubble=bub, nx=220, ny=130)
        st = dict(nx=140, ny=100, nz=50, dz=400.0, timax=3600.0, tapfrq=900.0, zd=15000.0,
                  imoist=1, ptype=5, output_rain=1, output_dbz=1, rstfrq=1800.0,
                  imove=1, umove=5.0, vmove=0.0)
        for fmt in (1, 2):
            full = "ter_mrst_full%d" % fmt
            ext_run(full, pr, dict(st, restart_format=fmt), 1)
            s2 = dict(IDEAL, **dict(st, restart_format=fmt, irst=1, rstnum=1))
            s2.update(ext_read=1, ext_type="'wrf'", ext_files="'%s'" % os.path.basename(pr),
                      ext_terrain=1, terrain_flag=True)
            run("ter_mrst_rst%d" % fmt, EXE, s2, np=1, files=[pr], restart_from=full)
            for f in outs("ter_mrst_rst%d" % fmt):
                ok &= compare(full, "ter_mrst_rst%d" % fmt, os.path.basename(f)) == 0.0
            if fmt == 2:
                ok &= compare(full, "ter_mrst_rst2", "cm1rst_000002.nc", skip=RST_BOOK) == 0.0
        if np_ > 1:
            ext_run("ter_mrst_np%d" % np_, pr, dict(st, restart_format=2), np_)
            ok &= len(outs("ter_mrst_np%d" % np_)) == len(outs("ter_mrst_full2")) > 0
            for f in outs("ter_mrst_full2"):
                ok &= compare("ter_mrst_full2", "ter_mrst_np%d" % np_, os.path.basename(f)) == 0.0
            ok &= compare("ter_mrst_full2", "ter_mrst_np%d" % np_, "cm1rst_000002.nc",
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
