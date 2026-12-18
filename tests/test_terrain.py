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
    mreal     HRRR over the Front Range (as real) with the domain moving
              east at 6 m/s for 6 h, surface fluxes and friction:  drift
              from HRRR vs the fixed domain;  1 h restart and 1 vs np
              processors bit for bit
    mhill     Galilean invariance:  U = 10 m/s over a 400 m bell hill, a
              fixed domain vs domains moving at 5 m/s (3 h) and 10 m/s
              (1.5 h;  no flow relative to the grid):  the surface drag,
              and w near the hill in ground-relative coordinates
    wofs      a real WRF file (WoFS/DART ensemble mean, 1 km, NSSL 2-moment
              with hail;  ../output_mean.nc.202205240000, one time:  the
              boundary conditions held constant):  the West Texas
              supercell of 2022-05-24 00Z on CM1's NSSL scheme (ptype =
              27), the domain following it (automove = 1) over the
              terrain, 1 h:  the storm survives and stays near the domain
              centre;  restart (netCDF, from 30 min) and 1 vs np
              processors bit for bit
    mfsbm     FSBM (ptype = 60):  a resting, stable atmosphere (N = 0.015,
              moist-stable in the cloud, RH 60%) with a cloud patch (RH
              101% at 1.8-3.5 km MSL, 12 km radius, theta_v unchanged)
              over a 1 km bell hill, fixed vs the domain moving at 5 m/s,
              1 h:  spurious winds;  the difference of the cloud water
              (ground-relative) of the moving run from the fixed, vs the
              same over flat ground (the moving frame alone loses cloud:
              the patch is advected through the grid);  restart (netCDF,
              from 30 min) and 1 vs np processors bit for bit.  With
              FSBM_NOSHIFT_EXE (a build without the shift of FSBM's
              previous theta, qv in tmove_step) the same moving run with
              it, for comparison
    msdm      SDM (ptype = 70, warm;  4 super-droplets per 1 km x 1 km x
              400 m cell below 4.5 km):  as mfsbm (the cloud patch over the
              hill and over flat ground, fixed vs moving at 5 m/s, 1 h;
              the initial super-droplets differ between the fixed and
              moving domains, so the moving-frame difference includes
              sampling);  flat ground (300 m) through the terrain code vs
              without terrain, SDM vs the same with Morrison (ptype = 5);  restart (from 30 min) and 1 vs np
              processors bit for bit
    dem       ext_terrain = 2 (a DEM, tools/dem_download.py format, at
              1/240 deg) of the 1 km bell hill of "rest", the same as the
              external terrain:  CM1's terrain vs ext_terrain = 1 (cell
              averages vs points:  within 2% of the hill, centred within
              50 m:  the DEM's projection), and spurious winds at rest, 2 h
    demv      flat external terrain (500 m), the DEM an 800 m hill and a
              400 m valley (100 m below the external ground):  the
              external data are remapped in height to CM1's levels
              (nest.F dem_remap);  vs ext_terrain = 1 with that terrain in
              the external data:  the terrain, the boundary rows on the
              external terrain, spurious winds at rest, 2 h
    mdem      a compact hill and valley (cos**2) in the DEM on a domain
              moving at 5 m/s, 1 h (clear of the blend zone):  spurious
              winds;  restart (netCDF, from 30 min) and 1 vs np processors
              bit for bit
    dsfc      ext_dem_sfcadj:  demv's terrain, the skin 3 K above the air,
              5 m/s wind:  skin temperature and sensible heat flux as with
              the terrain in the external file, qfx/hfx as the external
              model's (flat);  vs ext_dem_sfcadj = 0;  1 vs np bit for bit
    mrst      the supercell over the ridge on a domain moving at 5 m/s, 1 h:
              restarts (binary and netCDF, from 30 min) and np processors
              (2nd argument) reproduce the full run bit for bit
"""
import glob, os, sys
import numpy as np
import netCDF4
from rt import run, compare, ROOT, RUNS
import synth_wrfout as sw

EXE = os.environ.get("TER_EXE", os.path.join(ROOT, "build_serial", "run", "cm1.exe"))
EXE_MPI = os.environ.get("TER_EXE_MPI", os.path.join(ROOT, "build_mpi", "run", "cm1.exe"))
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


def make_ext(name, hgt_fn, env, hours=(0, 6), bubble=None, nx=100, dx=1000.0, ny=None, moist=None,
             tsk_off=0.0):
    os.makedirs(SYN, exist_ok=True)
    g = sw.Grid(nx, ny or nx, dx, CTRLAT, CTRLON)
    X, Y = g.mesh()
    path = os.path.join(SYN, name + ".nc")
    times = ["2026-06-01_%02d:00:00" % h for h in hours]
    sw.write(path, g, hgt_fn(X, Y), env, times, bubble=bubble, moist=moist, tsk_off=tsk_off)
    return path


def ext_run(name, path, settings, np_=1, terrain=1, namelist=None, exe_=None, dem=None):
    s = dict(IDEAL, **settings)
    s.update(ext_read=1, ext_type="'wrf'", ext_files="'%s'" % os.path.basename(path),
             ext_terrain=terrain, terrain_flag=(terrain >= 1))
    files = [path]
    if dem:
        s.update(ext_dem_file="'%s'" % os.path.basename(dem))
        files.append(dem)
    return run(name, exe_ or exe(np_), s, np=np_, files=files, namelist=namelist)


def make_dem(name, hgt_fn, nx=100, ny=None, dx=1000.0, res=1.0 / 240.0):
    """a DEM file as tools/dem_download.py writes it (lat, lon,
    elevation(lat, lon) int16), of hgt_fn (x, y relative to the domain
    centre, on the projection of make_ext's grid), at res degrees, over
    the external grid of make_ext (nx, ny, dx) plus 5 km"""
    os.makedirs(SYN, exist_ok=True)
    g = sw.Grid(nx, ny or nx, dx, CTRLAT, CTRLON)
    xc, yc = g.fwd(CTRLAT, CTRLON)
    hx = 0.5 * nx * dx + 5e3
    hy = 0.5 * (ny or nx) * dx + 5e3
    c = [g.inv(xc + sx * hx, yc + sy * hy) for sx in (-1, 0, 1) for sy in (-1, 0, 1)]
    la = [p[0] for p in c]
    lo = [p[1] for p in c]
    lat = np.arange(np.floor(min(la) / res), np.ceil(max(la) / res) + 1) * res
    lon = np.arange(np.floor(min(lo) / res), np.ceil(max(lo) / res) + 1) * res
    LON, LAT = np.meshgrid(lon, lat)
    x, y = g.fwd(LAT, LON)
    e = np.rint(hgt_fn(x - xc, y - yc)).astype("i2")
    path = os.path.join(SYN, name + "_dem.nc")
    d = netCDF4.Dataset(path, "w")
    d.createDimension("lat", lat.size)
    d.createDimension("lon", lon.size)
    d.createVariable("lat", "f8", ("lat",))[:] = lat
    d.createVariable("lon", "f8", ("lon",))[:] = lon
    d.createVariable("elevation", "i2", ("lat", "lon"))[:] = e
    d.close()
    return path


def nml_group(tag, group, extra):
    """run/namelist.input with a namelist group added (eg &sdm_params)"""
    from rt import RUN
    os.makedirs(RUNS, exist_ok=True)
    p = os.path.join(RUNS, "namelist.%s" % tag)
    text = open(os.path.join(RUN, "namelist.input")).read()
    text += "\n &%s\n" % group + "".join(" %s = %s,\n" % kv for kv in extra.items()) + " /\n"
    open(p, "w").write(text)
    return p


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


def drift(name, margin=12, umove=0.0, vmove=0.0):
    """rms difference of u, v, theta from the external fields (cm1ext.nc, on
    the CM1 grid) at each output time:  hour, (u, v, th) at the 3 lowest
    levels, (u, v, th) at all levels;  margin points off each side.  A domain
    moving at (umove, vmove):  compared at its ground position, with u, v
    relative to the ground"""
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
            a = np.asarray(nc[v][0], "f8") + {"u": umove, "v": vmove}.get(v, 0.0)
            xm = np.asarray(nc[xa][:], "f8") * sc + umove * t
            ym = np.asarray(nc[ya][:], "f8") * sc + vmove * t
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


def cloud_env(theta0=288.0, nbv=0.01, z1=1800.0, z2=3500.0, rh_in=1.01, rh_out=0.6):
    """constant N at rest, RH rh_in between z1 and z2 (m MSL), rh_out
    elsewhere (qv from the hydrostatic pressure, as wk_env)"""
    zf = np.arange(0.0, 30001.0, 5.0)
    th = theta0 * np.exp(nbv ** 2 * zf / sw.G)
    rh = np.where((zf >= z1) & (zf <= z2), rh_in, rh_out)
    qv = np.zeros_like(zf)
    for _ in range(20):
        pr = sw.hydro(zf, th, qv, sw.P00)
        t = th * (pr / sw.P00) ** (sw.RD / sw.CP)
        es = 611.2 * np.exp(17.67 * (t - 273.15) / (t - 29.65))
        qv = rh * (sw.RD / sw.RV) * es / (pr - es)
    zero = np.zeros_like(zf)

    def env(z):
        z = np.asarray(z, dtype=float)
        return tuple(np.interp(z, zf, f) for f in (th, qv, zero, zero))
    return env


def cloud_patch(x0, y0, r, z1=1800.0, z2=3500.0, rh_in=1.01, rh_out=0.6, dz=200.0):
    """moist(X, Y, Z, th, qv, p) for synth_wrfout.write:  RH rh_in within r of
    (x0, y0) between z1 and z2 (m MSL), tapering (cos^2, over the outer half
    of r and over dz) to rh_out;  theta adjusted to keep theta_v unchanged,
    so the patch has no buoyancy"""
    def moist(X, Y, Z, th, qv, p):
        rr = np.hypot(X - x0, Y - y0) / r
        fr = np.where(rr <= 0.5, 1.0, np.where(rr < 1.0, np.cos(np.pi * (rr - 0.5)) ** 2, 0.0))
        fz = np.clip(np.minimum(Z - (z1 - dz), (z2 + dz) - Z) / dz, 0.0, 1.0)
        rh = rh_out + (rh_in - rh_out) * fr * np.sin(0.5 * np.pi * fz) ** 2
        thv = th * (1 + sw.REPS * qv) / (1 + qv)
        th1, qv1 = th, qv
        for _ in range(5):
            t = th1 * (p / sw.P00) ** (sw.RD / sw.CP)
            es = 611.2 * np.exp(17.67 * (t - 273.15) / (t - 29.65))
            qv1 = rh * (sw.RD / sw.RV) * es / (p - es)
            th1 = thv * (1 + qv1) / (1 + sw.REPS * qv1)
        return th1, qv1
    return moist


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
    elif case == "mreal":
        # HRRR over the Front Range (as real), the domain moving east at
        # 6 m/s (the 0-6 km mean wind) over the Rockies for 6 h, with surface
        # fluxes and friction (sfcmodel = 3; the surface fields follow the
        # ground, sfc_shift):  drift from HRRR vs the fixed domain;  then 1 h:
        # restart (netCDF, from 30 min) and 1 vs np processors bit for bit
        import test_ext
        um, vm = 6.0, 0.0
        s = test_ext.base(100, 3000.0, 45, 400.0, 10.0, 21600.0, 3600.0)
        s.update(ctrlat=39.75, ctrlon=-105.0, output_zs=1, ext_terrain=1, terrain_flag=True)
        files = test_ext.hrrr("20260513_12z", range(3, 10))
        s["ext_files"] = ",".join("'%s'" % os.path.basename(f) for f in files)
        sm = dict(s, imove=1, umove=um, vmove=vm)
        run("ter_mreal_fix", exe(np_), s, np=np_, files=files, timeout=8 * 3600)
        run("ter_mreal_mov", exe(np_), sm, np=np_, files=files, timeout=8 * 3600)
        res = {"fix": drift("ter_mreal_fix"), "mov": drift("ter_mreal_mov", umove=um, vmove=vm)}
        print("  rms difference from HRRR, interior (u, v m/s; theta K), 3 lowest levels / all levels:")
        print("    hour   fixed domain                         moving at %.0f m/s" % um)
        for r1, r0 in zip(res["fix"], res["mov"]):
            print("    %4.0f   " % r1[0] + " ".join("%5.2f" % x for x in r1[1:]) + "    " +
                  " ".join("%5.2f" % x for x in r0[1:]))
        ok &= len(res["mov"]) == 7 and all(np.isfinite(r[1:]).all() for r in res["mov"])
        ok &= all(m[j] <= 1.2 * f[j] + 0.1 for f, m in zip(res["fix"], res["mov"]) for j in (4, 5, 6))
        s1 = dict(sm, timax=3600.0, tapfrq=900.0, rstfrq=1800.0, restart_format=2)
        run("ter_mreal_full", EXE, s1, np=1, files=files, timeout=4 * 3600)
        run("ter_mreal_rst", EXE, dict(s1, irst=1, rstnum=1), np=1, files=files,
            restart_from="ter_mreal_full", timeout=4 * 3600)
        for f in outs("ter_mreal_rst"):
            ok &= compare("ter_mreal_full", "ter_mreal_rst", os.path.basename(f)) == 0.0
        ok &= compare("ter_mreal_full", "ter_mreal_rst", "cm1rst_000002.nc", skip=RST_BOOK) == 0.0
        if np_ > 1:
            run("ter_mreal_np%d" % np_, exe(np_), s1, np=np_, files=files, timeout=4 * 3600)
            for f in outs("ter_mreal_full"):
                ok &= compare("ter_mreal_full", "ter_mreal_np%d" % np_, os.path.basename(f)) == 0.0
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
        # the baseline predates the ext_dem_* options:  drop them
        nl = os.path.join(RUNS, "regt_base_namelist.input")
        os.makedirs(RUNS, exist_ok=True)
        with open(os.path.join(ROOT, "run", "namelist.input")) as fi, open(nl, "w") as fo:
            fo.writelines(l for l in fi if not l.strip().startswith("ext_dem_"))
        run("ter_regt_base", base_exe, s2, np=1, files=[pr], namelist=nl)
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
    elif case == "mfsbm":
        # the cloud is a patch over the hill (RH 60% around it, so that the
        # lateral boundaries do not feed it)
        env = cloud_env(nbv=0.015, rh_in=0.6)
        h = bell_at(1000.0, 10000.0, 20000.0)
        p = make_ext("mfsbm", h, env, hours=(0, 3), nx=180, ny=80,
                     moist=cloud_patch(20000.0, 0.0, 12000.0))
        st = dict(nx=80, ny=40, nz=30, dz=400.0, timax=3600.0, tapfrq=600.0, zd=9000.0,
                  imoist=1, ptype=60, restart_format=2, rstfrq=1800.0)
        mv = dict(st, imove=1, umove=5.0)
        ext_run("ter_mfsbm_fix", p, st, 1)
        ext_run("ter_mfsbm_m5", p, mv, 1)
        # the same over flat ground:  the moving frame itself (the patch is
        # advected through the grid, and its edges diffuse) loses cloud
        pf = make_ext("mfsbmflat", lambda X, Y: 300.0 + 0.0 * X, env, hours=(0, 3), nx=180, ny=80,
                      moist=cloud_patch(20000.0, 0.0, 12000.0))
        ext_run("ter_mfsbmflat_fix", pf, st, 1)
        ext_run("ter_mfsbmflat_m5", pf, mv, 1)
        runs = ["ter_mfsbm_fix", "ter_mfsbm_m5", "ter_mfsbmflat_fix", "ter_mfsbmflat_m5"]
        noshift = os.environ.get("FSBM_NOSHIFT_EXE")
        if noshift:
            s3 = dict(IDEAL, **mv)
            s3.update(ext_read=1, ext_type="'wrf'", ext_files="'%s'" % os.path.basename(p),
                      ext_terrain=1, terrain_flag=True)
            run("ter_mfsbm_m5ns", noshift, s3, np=1, files=[p])
            runs.append("ter_mfsbm_m5ns")
        for name in runs:
            w = winds(name)
            qc = [float(np.asarray(netCDF4.Dataset(f)["qc"][0]).sum()) for f in outs(name)]
            print("  %-16s max spurious |u| %.4f |v| %.4f |w| %.4f m/s;  sum qc (g/kg) %s" %
                  (name, max(r[1] for r in w), max(r[2] for r in w), max(r[3] for r in w),
                   " ".join("%.1f" % (1e3 * q) for q in qc)))
        win = (0.0, 35.0, -15.0, 15.0)
        flat = shifted("ter_mfsbmflat_m5", "ter_mfsbmflat_fix", 5.0, var="qc", win=win, zmax=6000.0)
        print("  flat ground, m5 vs fixed:  qc (ground-relative), rms fixed / rms difference:  %s" %
              "  ".join("t=%d %.3e/%.3e" % r for r in flat))
        for name in [r for r in runs if r.startswith("ter_mfsbm_m5")]:
            for var in ("qc", "u", "w"):
                rows = shifted(name, "ter_mfsbm_fix", 5.0, var=var, win=win, zmax=6000.0)
                print("  %s vs fixed:  %s (ground-relative), rms fixed / rms difference:  %s" %
                      (name, var, "  ".join("t=%d %.3e/%.3e" % r for r in rows)))
                if name == "ter_mfsbm_m5" and var == "qc":
                    # the hill adds little to the moving frame's own difference
                    ok &= all(r[2] < 1.2 * f[2] for r, f in zip(rows, flat))
        wf = max(max(r[1], r[2]) for r in winds("ter_mfsbm_fix"))
        wm = max(max(r[1], r[2]) for r in winds("ter_mfsbm_m5"))
        print("  spurious |u|, |v|:  moving %.4f, fixed %.4f m/s" % (wm, wf))
        ok &= wm < 1.5 * wf + 0.02
        # restart and processors
        s2 = dict(IDEAL, **dict(mv, irst=1, rstnum=1))
        s2.update(ext_read=1, ext_type="'wrf'", ext_files="'%s'" % os.path.basename(p),
                  ext_terrain=1, terrain_flag=True)
        run("ter_mfsbm_rst", EXE, s2, np=1, files=[p], restart_from="ter_mfsbm_m5")
        ok &= len(outs("ter_mfsbm_rst")) > 0
        for f in outs("ter_mfsbm_rst"):
            ok &= compare("ter_mfsbm_m5", "ter_mfsbm_rst", os.path.basename(f)) == 0.0
        ok &= compare("ter_mfsbm_m5", "ter_mfsbm_rst", "cm1rst_000002.nc", skip=RST_BOOK) == 0.0
        if np_ > 1:
            ext_run("ter_mfsbm_np%d" % np_, p, mv, np_)
            ok &= len(outs("ter_mfsbm_np%d" % np_)) == len(outs("ter_mfsbm_m5")) > 0
            for f in outs("ter_mfsbm_m5"):
                ok &= compare("ter_mfsbm_m5", "ter_mfsbm_np%d" % np_, os.path.basename(f)) == 0.0
            ok &= compare("ter_mfsbm_m5", "ter_mfsbm_np%d" % np_, "cm1rst_000002.nc",
                          skip=RST_BOOK + MPI_BOOK) == 0.0
    elif case == "msdm":
        env = cloud_env(nbv=0.015, rh_in=0.6)
        moist = cloud_patch(20000.0, 0.0, 12000.0)
        p = make_ext("msdm", bell_at(1000.0, 10000.0, 20000.0), env, hours=(0, 3), nx=180, ny=80,
                     moist=moist)
        pf = make_ext("msdmflat", lambda X, Y: 300.0 + 0.0 * X, env, hours=(0, 3), nx=180, ny=80,
                      moist=moist)
        # 4 SDs per cell below sigma = 4.5 km;  longer substeps (condensation,
        # coalescence, motion) than the defaults:  a cloud at rest on a 1 km grid
        sdm = dict(sdm_cold=".false.", sdm_inisdnc=4.0, sdm_sdnmlvol=4.0e8, sdm_zupper=4500.0,
                   sdm_dtcmph="0.5, 1.0, 2.0, 0.4, 0.1")
        nl = nml_group("msdm", "sdm_params", sdm)
        st = dict(nx=64, ny=32, nz=30, dz=400.0, timax=3600.0, tapfrq=600.0, zd=9000.0,
                  imoist=1, ptype=70, restart_format=2, rstfrq=1800.0)
        mv = dict(st, imove=1, umove=5.0)
        for name, pp, s_, ter in (("ter_msdm_fix", p, st, 1), ("ter_msdm_m5", p, mv, 1),
                                  ("ter_msdmflat_fix", pf, st, 1), ("ter_msdmflat_m5", pf, mv, 1),
                                  ("ter_msdmflat_noter", pf, st, 0)):
            ext_run(name, pp, s_, 1, terrain=ter, namelist=nl)
        # the same flat pair with Morrison (ptype = 5):  the terrain path of
        # the external data alone changes the cloud a little (near saturation)
        ext_run("ter_msdmflat_m2m", pf, dict(st, ptype=5), 1, terrain=1)
        ext_run("ter_msdmflat_m2m_noter", pf, dict(st, ptype=5), 1, terrain=0)
        runs = ["ter_msdm_fix", "ter_msdm_m5", "ter_msdmflat_fix", "ter_msdmflat_m5", "ter_msdmflat_noter"]
        for name in runs:
            w = winds(name)
            qc = [float(np.asarray(netCDF4.Dataset(f)["qc"][0]).sum()) for f in outs(name)]
            print("  %-18s max spurious |u| %.4f |v| %.4f |w| %.4f m/s;  sum qc (g/kg) %s" %
                  (name, max(r[1] for r in w), max(r[2] for r in w), max(r[3] for r in w),
                   " ".join("%.1f" % (1e3 * q) for q in qc)))
        win = (5.0, 32.0, -12.0, 12.0)
        flat = shifted("ter_msdmflat_m5", "ter_msdmflat_fix", 5.0, var="qc", win=win, zmax=6000.0)
        hill = shifted("ter_msdm_m5", "ter_msdm_fix", 5.0, var="qc", win=win, zmax=6000.0)
        nt = shifted("ter_msdmflat_noter", "ter_msdmflat_fix", 0.0, var="qc", win=win, zmax=6000.0)
        for lab, rows in (("hill, m5 vs fixed", hill), ("flat, m5 vs fixed", flat),
                          ("flat, no terrain vs terrain code", nt)):
            print("  %-34s qc (ground-relative), rms / rms difference:  %s" %
                  (lab, "  ".join("t=%d %.3e/%.3e" % r for r in rows)))
        ok &= all(r[2] < 1.5 * f[2] for r, f in zip(hill, flat))
        def qsum(n):
            return np.array([float(np.asarray(netCDF4.Dataset(f)["qc"][0]).sum()) for f in outs(n)[1:]])
        rs = qsum("ter_msdmflat_fix") / qsum("ter_msdmflat_noter")
        rm = qsum("ter_msdmflat_m2m") / qsum("ter_msdmflat_m2m_noter")
        print("  flat, sum qc terrain code / no terrain:  SDM %s;  Morrison %s" %
              (" ".join("%.4f" % x for x in rs), " ".join("%.4f" % x for x in rm)))
        ok &= bool(np.all(np.abs(rs - rm) < 0.01))
        wf = max(max(r[1], r[2]) for r in winds("ter_msdm_fix"))
        wm = max(max(r[1], r[2]) for r in winds("ter_msdm_m5"))
        print("  spurious |u|, |v|:  moving %.4f, fixed %.4f m/s" % (wm, wf))
        ok &= wm < 1.5 * wf + 0.02
        s2 = dict(IDEAL, **dict(mv, irst=1, rstnum=1))
        s2.update(ext_read=1, ext_type="'wrf'", ext_files="'%s'" % os.path.basename(p),
                  ext_terrain=1, terrain_flag=True)
        run("ter_msdm_rst", EXE, s2, np=1, files=[p], restart_from="ter_msdm_m5", namelist=nl)
        ok &= len(outs("ter_msdm_rst")) > 0
        for f in outs("ter_msdm_rst"):
            ok &= compare("ter_msdm_m5", "ter_msdm_rst", os.path.basename(f)) == 0.0
        if np_ > 1:
            ext_run("ter_msdm_np%d" % np_, p, mv, np_, namelist=nl)
            ok &= len(outs("ter_msdm_np%d" % np_)) == len(outs("ter_msdm_m5")) > 0
            for f in outs("ter_msdm_m5"):
                ok &= compare("ter_msdm_m5", "ter_msdm_np%d" % np_, os.path.basename(f)) == 0.0
    elif case == "dem":
        env = sw.stable_env()
        h = bell(1000.0, 10000.0)
        p = make_ext("dem", h, env, hours=(0, 3))
        dm = make_dem("dem", h)
        st = dict(timax=7200.0)
        ext_run("ter_dem_t1", p, st, np_, terrain=1)
        ext_run("ter_dem_t2", p, dict(st, ext_dem_smooth=0), np_, terrain=2, dem=dm)
        z1 = field(outs("ter_dem_t1")[0], "zs")
        z2 = field(outs("ter_dem_t2")[0], "zs")
        x = np.asarray(netCDF4.Dataset(outs("ter_dem_t1")[0])["xh"][:], "f8") * 1e3
        y = np.asarray(netCDF4.Dataset(outs("ter_dem_t1")[0])["yh"][:], "f8") * 1e3
        X, Y = np.meshgrid(x - x.mean(), y - y.mean())
        a1 = z1 - z1.min()
        a2 = z2 - z2.min()
        off = (np.hypot((a2 * X).sum() / a2.sum() - (a1 * X).sum() / a1.sum(),
                        (a2 * Y).sum() / a2.sum() - (a1 * Y).sum() / a1.sum()))
        dz = np.abs(z2 - z1).max()
        print("  terrain:  max |zs(DEM) - zs(external)| %.2f m  (hill %.0f m);  centroid offset %.1f m" %
              (dz, a1.max(), off))
        ok &= dz < 0.02 * a1.max() and off < 50.0
        for name in ("ter_dem_t1", "ter_dem_t2"):
            print("  %s:" % name)
            for t, du, dv, ww in winds(name):
                print("    t = %6.0f s   max |u - u(0)| %.4f   |v| %.4f   |w| %.4f m/s" % (t, du, dv, ww))
        w = winds("ter_dem_t2")
        ok &= max(max(r[1], r[2]) for r in w) < 0.05
        ok &= w[-1][1] < 1.5 * max(r[1] for r in w[:len(w) // 2 + 1])
    elif case in ("demv", "mdem"):
        env = sw.stable_env()
        hv = lambda X, Y: (500.0 + 800.0 / (1.0 + ((X + 15e3) ** 2 + Y ** 2) / 6e3 ** 2) ** 1.5
                           - 400.0 / (1.0 + ((X - 15e3) ** 2 + Y ** 2) / 6e3 ** 2) ** 1.5)
        flat = lambda X, Y: 500.0 + 0.0 * X
        if case == "demv":
            p = make_ext("demv_flat", flat, env, hours=(0, 3))
            pr = make_ext("demv_ref", hv, env, hours=(0, 3))
            dm = make_dem("demv", hv)
            st = dict(timax=7200.0)
            ext_run("ter_demv_t2", p, dict(st, ext_dem_smooth=0), np_, terrain=2, dem=dm)
            ext_run("ter_demv_ref", pr, st, np_, terrain=1)
            f2 = outs("ter_demv_t2")[0]
            fr = outs("ter_demv_ref")[0]
            z2 = field(f2, "zs")
            zr = field(fr, "zs")
            zd2 = float(netCDF4.Dataset(os.path.join(RUNS, "ter_demv_t2", "cm1ext.nc")).zdatum)
            zdr = float(netCDF4.Dataset(os.path.join(RUNS, "ter_demv_ref", "cm1ext.nc")).zdatum)
            # MSL
            m2 = z2 + zd2
            mr = zr + zdr
            inner = (slice(12, -12), slice(12, -12))
            edge = np.concatenate([m2[0, :], m2[-1, :], m2[:, 0], m2[:, -1]])
            print("  terrain (MSL):  DEM run %.1f to %.1f m,  reference %.1f to %.1f m;  "
                  "inside max |difference| %.2f m;  boundary rows %.2f to %.2f m (external 500)" %
                  (m2.min(), m2.max(), mr.min(), mr.max(), np.abs(m2 - mr)[inner].max(), edge.min(), edge.max()))
            ok &= np.abs(m2 - mr)[inner].max() < 20.0 and np.abs(edge - 500.0).max() < 0.01
            # initial theta at CM1's levels (both runs on nearly the same
            # terrain inside):  the remap vs the external model's own columns
            t2 = field(f2, "th")[:, 12:-12, 12:-12]
            tr = field(fr, "th")[:, 12:-12, 12:-12]
            print("  initial theta, DEM run vs reference (inside):  max |difference| %.3f K" %
                  np.abs(t2 - tr).max())
            ok &= np.abs(t2 - tr).max() < 0.5
            worst = {}
            for name in ("ter_demv_t2", "ter_demv_ref"):
                print("  %s:" % name)
                w = winds(name)
                for t, du, dv, ww in w:
                    print("    t = %6.0f s   max |u - u(0)| %.4f   |v| %.4f   |w| %.4f m/s" % (t, du, dv, ww))
                worst[name] = max(max(r[1], r[2]) for r in w)
            w = winds("ter_demv_t2")
            print("  spurious |u|, |v|:  DEM %.4f   reference %.4f m/s" % (worst["ter_demv_t2"], worst["ter_demv_ref"]))
            ok &= worst["ter_demv_t2"] < 0.05
            ok &= w[-1][1] < 1.5 * max(r[1] for r in w[:len(w) // 2 + 1])
        else:
            # compact hill and valley (cos**2, radius 10 km), nx = 120:  the
            # hill drifts 18 km toward the west edge in an hour and stays
            # clear of the blend zone (the outer nest_nrelax = 10 cells),
            # where the terrain would change in time as it passed through
            # (real forcing, README.extdata)
            def hc(X, Y):
                def cos2(x0, h):
                    r = np.minimum(np.sqrt((X - x0) ** 2 + Y ** 2) / 10e3, 1.0)
                    return h * np.cos(0.5 * np.pi * r) ** 2
                return 500.0 + cos2(-15e3, 800.0) - cos2(15e3, 400.0)
            p = make_ext("mdem_flat", flat, env, hours=(0, 3), nx=180)
            dm = make_dem("mdem", hc, nx=180)
            st = dict(nx=120, ny=120, timax=3600.0, tapfrq=900.0, imove=1, umove=5.0, rstfrq=1800.0,
                      restart_format=2, ext_dem_smooth=1)
            ext_run("ter_mdem_full", p, st, 1, terrain=2, dem=dm)
            w = winds("ter_mdem_full")
            for t, du, dv, ww in w:
                print("    t = %6.0f s   max |u - u(0)| %.4f   |v| %.4f   |w| %.4f m/s" % (t, du, dv, ww))
            mw = max(max(r[1], r[2]) for r in w)
            print("  moving over the DEM:  spurious |u|, |v| < 0.05 m/s:  max %.4f" % mw)
            ok &= mw < 0.05
            s2 = dict(IDEAL, **dict(st, irst=1, rstnum=1))
            s2.update(ext_read=1, ext_type="'wrf'", ext_files="'%s'" % os.path.basename(p),
                      ext_terrain=2, terrain_flag=True, ext_dem_file="'%s'" % os.path.basename(dm))
            run("ter_mdem_rst", EXE, s2, np=1, files=[p, dm], restart_from="ter_mdem_full")
            for f in outs("ter_mdem_rst"):
                ok &= compare("ter_mdem_full", "ter_mdem_rst", os.path.basename(f)) == 0.0
            ok &= compare("ter_mdem_full", "ter_mdem_rst", "cm1rst_000002.nc", skip=RST_BOOK) == 0.0
            if np_ > 1:
                ext_run("ter_mdem_np%d" % np_, p, st, np_, terrain=2, dem=dm)
                ok &= len(outs("ter_mdem_np%d" % np_)) == len(outs("ter_mdem_full")) > 0
                for f in outs("ter_mdem_full"):
                    ok &= compare("ter_mdem_full", "ter_mdem_np%d" % np_, os.path.basename(f)) == 0.0
                ok &= compare("ter_mdem_full", "ter_mdem_np%d" % np_, "cm1rst_000002.nc",
                              skip=RST_BOOK + MPI_BOOK) == 0.0
    elif case == "dsfc":
        # ext_dem_sfcadj:  the skin 3 K warmer than the air at the ground
        # (daytime, upward fluxes), an 800 m hill and a 400 m valley in the
        # DEM only, over flat external terrain.  With the adjustment the skin
        # temperature is as in the reference (the terrain in the external
        # file, skin 3 K above its own ground air), so the sensible heat
        # flux is too;  the moisture flux is the external model's (the
        # flat run's:  moisture availability rescaled);  5 m/s wind
        env = sw.stable_env(qv=0.003, u0=5.0)
        hv = lambda X, Y: (500.0 + 800.0 / (1.0 + ((X + 15e3) ** 2 + Y ** 2) / 6e3 ** 2) ** 1.5
                           - 400.0 / (1.0 + ((X - 15e3) ** 2 + Y ** 2) / 6e3 ** 2) ** 1.5)
        flat = lambda X, Y: 500.0 + 0.0 * X
        p = make_ext("dsfc_flat", flat, env, hours=(0, 3), tsk_off=3.0)
        pr = make_ext("dsfc_ref", hv, env, hours=(0, 3), tsk_off=3.0)
        dm = make_dem("dsfc", hv)
        st = dict(timax=60.0, tapfrq=60.0, imoist=1, ptype=5, sfcmodel=1, isfcflx=1,
                  output_sfcflx=1, output_sfcparams=1, ext_dem_smooth=0)
        ext_run("ter_dsfc_t2", p, st, np_, terrain=2, dem=dm)
        ext_run("ter_dsfc_t2off", p, dict(st, ext_dem_sfcadj=0), np_, terrain=2, dem=dm)
        ext_run("ter_dsfc_ref", pr, st, np_, terrain=1)
        ext_run("ter_dsfc_flat", p, st, np_, terrain=1)
        inner = (slice(12, -12), slice(12, -12))
        def last(name, v):
            return field(outs(name)[-1], v)[inner]
        def rms(a):
            return float(np.sqrt(np.mean(a ** 2)))
        tr = last("ter_dsfc_ref", "tsk")
        for v in ("tsk", "hfx", "qfx"):
            r = last("ter_dsfc_ref", v)
            f = last("ter_dsfc_flat", v)
            a = last("ter_dsfc_t2", v)
            b = last("ter_dsfc_t2off", v)
            print("  %-4s  reference %9.3g to %9.3g;  rms difference from the reference:  adjusted %.3g   "
                  "not adjusted %.3g;  from the flat run:  adjusted %.3g   not adjusted %.3g" %
                  (v, r.min(), r.max(), rms(a - r), rms(b - r), rms(a - f), rms(b - f)))
            if v == "tsk":
                ok &= np.abs(a - r).max() < 0.3
                ok &= rms(a - r) < 0.2 * rms(b - r)
            elif v == "hfx":
                ok &= rms(a - r) < 0.3 * rms(b - r)
        # the moisture flux over the heat flux (the wind and stability, which
        # the terrain changes, cancel):  the external model's (the flat run)
        bw = {n: last(n, "qfx") / last(n, "hfx") for n in ("ter_dsfc_t2", "ter_dsfc_flat", "ter_dsfc_ref")}
        e = rms(bw["ter_dsfc_t2"] / bw["ter_dsfc_flat"] - 1.0)
        print("  qfx/hfx, relative rms difference from the flat run:  adjusted %.4f   (reference %.4f)" %
              (e, rms(bw["ter_dsfc_ref"] / bw["ter_dsfc_flat"] - 1.0)))
        ok &= e < 0.03
        if np_ > 1:
            ext_run("ter_dsfc_t2s", p, st, 1, terrain=2, dem=dm)
            for f in outs("ter_dsfc_t2s"):
                ok &= compare("ter_dsfc_t2s", "ter_dsfc_t2", os.path.basename(f)) == 0.0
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
    elif case == "wofs":
        wf = os.path.join(os.path.dirname(ROOT), "output_mean.nc.202205240000")
        if not os.path.exists(wf):
            print("wofs   SKIP (no %s)" % wf, flush=True)
            return True
        s = dict(nx=80, ny=80, nz=46, dx=1000.0, dy=1000.0, dz=375.0, dtl=5.0,
                 timax=3600.0, tapfrq=600.0, statfrq=-60.0, output_format=2,
                 imoist=1, ptype=27, cm1setup=1, sfcmodel=3, isfcflx=1, radopt=0,
                 icor=1, irbc=4, irdamp=1, zd=14000.0, apmasscon=0, isnd=7, iinit=0,
                 lspgrad=0, ctrlat=33.84, ctrlon=-102.76, ext_read=1, ext_type="'wrf'",
                 ext_files="'%s'" % os.path.basename(wf), ext_mavail=1, ext_margin=40000.0,
                 ext_terrain=1, terrain_flag=True, imove=1, umove=1.0, vmove=8.0, automove=1,
                 output_zs=1, output_w=1, output_dbz=1, output_rain=1, output_uh=1,
                 rstfrq=1800.0, restart_format=2)
        run("ter_wofs_full", EXE, s, np=1, files=[wf], timeout=6 * 3600)
        fs = outs("ter_wofs_full")
        print("  time   max dBZ   max w   max UH   UH max from the centre (km)   dBZ>40 centroid (km)")
        rows = []
        for f in fs:
            d = netCDF4.Dataset(f)
            t = float(d["time"][0])
            dbz = np.asarray(d["dbz"][0], "f8")
            w = np.asarray(d["winterp"][0] if "winterp" in d.variables else d["w"][0], "f8")
            x = np.asarray(d["xh"][:], "f8")
            y = np.asarray(d["yh"][:], "f8")
            uh = np.asarray(d["uh"][0], "f8")
            col = dbz.max(axis=0)
            m = col > 40.0
            X, Y = np.meshgrid(x - x.mean(), y - y.mean())
            cx = X[m].mean() if m.any() else np.nan
            cy = Y[m].mean() if m.any() else np.nan
            ju, iu = np.unravel_index(uh.argmax(), uh.shape)
            rows.append((t, dbz.max(), w.max(), uh.max(), X[ju, iu], Y[ju, iu], cx, cy))
        dl = None
        csv = os.path.join(RUNS, "ter_wofs_full", "cm1out_lqg.csv")
        if os.path.exists(csv):
            dl = open(csv).read().splitlines()
        for r in rows:
            print("  %5.0f   %5.1f   %5.1f   %6.0f      %6.1f %6.1f              %6.1f %6.1f" % r)
        if dl:
            print("  cm1out_lqg.csv:  %d rows;  last:  %s" % (len(dl) - 1, dl[-1][:160]))
        ok &= len(rows) == 7
        ok &= all(np.isfinite(r[1:3]).all() for r in rows)
        ok &= rows[-1][1] > 50.0 and max(r[2] for r in rows[1:]) > 15.0
        # the mesocyclone (UH maximum) stays near the centre of the moving domain
        ok &= all(np.hypot(r[4], r[5]) < 10.0 for r in rows[1:])
        # restart (netCDF, from 30 min) and 1 vs np processors bit for bit
        s1 = s
        run("ter_wofs_rst", EXE, dict(s1, irst=1, rstnum=1), np=1, files=[wf],
            restart_from="ter_wofs_full", timeout=6 * 3600)
        for f in outs("ter_wofs_rst"):
            ok &= compare("ter_wofs_full", "ter_wofs_rst", os.path.basename(f)) == 0.0
        ok &= compare("ter_wofs_full", "ter_wofs_rst", "cm1rst_000002.nc", skip=RST_BOOK) == 0.0
        if np_ > 1:
            run("ter_wofs_np%d" % np_, exe(np_), s1, np=np_, files=[wf], timeout=6 * 3600)
            for f in outs("ter_wofs_full"):
                ok &= compare("ter_wofs_full", "ter_wofs_np%d" % np_, os.path.basename(f)) == 0.0
    else:
        raise SystemExit(__doc__)
    print("%-6s %s" % (case, "PASS" if ok else "FAIL"), flush=True)
    return ok


if __name__ == "__main__":
    case = sys.argv[1]
    np_ = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    base_exe = sys.argv[3] if len(sys.argv) > 3 else None
    main(case, np_, base_exe)
