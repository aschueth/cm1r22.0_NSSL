"""Parcel vorticity budget (prcl_vortbud) and pressure decomposition
(prcl_pdcomp) along parcel paths.

  python test_parcel_vb.py <test> ...      (or "all")

The default supercell (run/namelist.input:  60 x 60 x 40, dx = 2 km) with
Coriolis (icor = 1), 7200 parcels (2 levels, every 2 km), parcel output
every time step (prclfrq = dtl), 3-D output with output_pdcomp = 1.

  off     both off:  3-D and parcel output identical to the code before
          ($BASE/build_serial/run/cm1.exe)
  on      both on:  3-D output and parcel paths unchanged;  zeta = zvort;
          the pi' parts at the parcels = the 3-D fields interpolated;
          closure of the zeta, xi, eta budgets along the parcels
  np      on, 1 vs 4 processors:  parcel output identical
  rst     on, restarted at TRST:  parcel output after it identical
  ter     on, over a 1500 m hill (a = 8 km, x = 20 km, itern = 4) in the
          storm's path (fixed domain):
          zeta = zvort at the parcels;  xi, eta vs CM1's own vorticity
          output (output_vort, terrain-following form) interpolated to
          the parcels, compared with the same check over flat ground, and
          the size of the terrain terms;  closure along the parcels
  ter_np  terrain, 1 vs 4 processors:  parcel output identical
  ter_rst terrain, restarted at TRST:  parcel output after it identical
"""
import os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rt import run, compare, ROOT, RUNS, RUN

SER = os.path.join(ROOT, "build_serial/run/cm1.exe")
MPI = os.path.join(ROOT, "build_mpi/run/cm1.exe")
BASE = os.environ.get("BASE", "")
TMAX, TRST = 3600.0, 1800.0
S = dict(iprcl=1, nparcels=7200, prclfrq=7.5, timax=TMAX, tapfrq=900.0, output_format=2,
         icor=1, output_pdcomp=1, rstfrq=-1.0)
ON = dict(prcl_vortbud=1, prcl_pdcomp=1)
OFF = dict(prcl_vortbud=0, prcl_pdcomp=0)


def nml_base():
    """the namelist without the new options (for the code before them)"""
    p = os.path.join(RUNS, "namelist.pvb_base")
    os.makedirs(RUNS, exist_ok=True)
    text = "".join(l for l in open(os.path.join(RUN, "namelist.input"))
                   if "prcl_vortbud" not in l and "prcl_pdcomp" not in l)
    open(p, "w").write(text)
    return p


def go(name, s, np_=1, restart_from=None, exe=None, namelist=None):
    exe = exe or (MPI if np_ > 1 else SER)
    if np_ > 1:
        os.environ["OMPI_MCA_rmaps_base_oversubscribe"] = "1"
    return run(name, exe, s, np=np_, restart_from=restart_from, namelist=namelist, timeout=4 * 3600)


def pdata(name):
    import netCDF4
    d = netCDF4.Dataset(os.path.join(RUNS, name, "cm1out_pdata.nc"))
    return d


def same_pdata(a, b, t0=-1.0):
    da, db = pdata(a), pdata(b)
    ta, tb = np.asarray(da["time"][:]), np.asarray(db["time"][:])
    worst = 0.0
    for v in da.variables:
        if v not in db.variables or da[v].ndim < 2:
            continue
        xa, xb = np.asarray(da[v][:]), np.asarray(db[v][:])
        ia = [i for i, t in enumerate(ta) if t > t0 and t in tb]
        ib = [list(tb).index(ta[i]) for i in ia]
        worst = max(worst, float(np.nanmax(np.abs(xa[ia] - xb[ib]))))
    return worst


def t_off():
    s = dict(S, timax=900.0)
    go("pvb_off", dict(s, **OFF))
    go("pvb_base", s, exe=os.path.join(BASE, "build_serial/run/cm1.exe"), namelist=nml_base())
    for f in ("cm1out_t000001.nc", "cm1out_t000002.nc"):
        w = compare("pvb_off", "pvb_base", f)
        print("  options off vs before:  %s  %s" % (f, "IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))
    w = same_pdata("pvb_off", "pvb_base")
    print("  options off vs before:  parcel output %s" % ("IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))


def t_on():
    go("pvb_on", dict(S, **ON))
    go("pvb_off_full", dict(S, **OFF))
    for k in range(1, 6):
        f = "cm1out_t%06d.nc" % k
        w = compare("pvb_on", "pvb_off_full", f, quiet=True)
        print("  on vs off:  %s  %s" % (f, "IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))
    w = same_pdata("pvb_on", "pvb_off_full")
    print("  on vs off:  common parcel variables %s" % ("IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))
    d = pdata("pvb_on")
    z, zv = np.asarray(d["zeta"][:]), np.asarray(d["zvort"][:])
    x, y = np.asarray(d["x"][:]), np.asarray(d["y"][:])
    inner = (np.abs(x) < 58000.0) & (np.abs(y) < 58000.0)      # more than dx from the open boundaries
    print("  zeta vs zvort (more than dx from the boundaries):  max |diff| %.3e  (max |zvort| %.3e)" % (
        np.abs(z - zv)[inner].max(), np.abs(zv).max()))
    check_pd("pvb_on")
    closure("pvb_on")


def check_pd(name):
    """pi' parts at the parcels vs the 3-D fields interpolated (at the 3-D output times)"""
    import netCDF4
    d = pdata(name)
    tp = np.asarray(d["time"][:])
    for k, t in enumerate((900.0, 1800.0, 2700.0, 3600.0), 2):
        n = int(np.argmin(np.abs(tp - t)))
        g = netCDF4.Dataset(os.path.join(RUNS, name, "cm1out_t%06d.nc" % k))
        xh, yh, zh = (np.asarray(g[v][:]) * 1000.0 for v in ("xh", "yh", "zh"))
        x, y, zz = (np.asarray(d[v][n]) for v in ("x", "y", "z"))
        out = []
        for v in ("pipb", "pipdl", "pipdn", "pipc"):
            f = np.asarray(g[v][0])
            fi = trilin(f, xh, yh, zh, x, y, zz)
            p = np.asarray(d[v][n])
            ok = (zz > zh[0]) & (zz < zh[-1])
            out.append("%s %.1e/%.1e" % (v, np.abs(p - fi)[ok].max(), np.abs(fi[ok]).max()))
        print("  t=%5.0f  pi' parts:  parcel - 3-D interpolated, max |diff| / max |value|:  %s" % (tp[n], "  ".join(out)))


def trilin(f, xh, yh, zh, x, y, z):
    i = np.clip(np.searchsorted(xh, x) - 1, 0, len(xh) - 2)
    j = np.clip(np.searchsorted(yh, y) - 1, 0, len(yh) - 2)
    k = np.clip(np.searchsorted(zh, z) - 1, 0, len(zh) - 2)
    ax = np.clip((x - xh[i]) / (xh[i + 1] - xh[i]), 0, 1)
    ay = np.clip((y - yh[j]) / (yh[j + 1] - yh[j]), 0, 1)
    az = np.clip((z - zh[k]) / (zh[k + 1] - zh[k]), 0, 1)
    r = 0.0
    for di, wx in ((0, 1 - ax), (1, ax)):
        for dj, wy in ((0, 1 - ay), (1, ay)):
            for dk, wz in ((0, 1 - az), (1, az)):
                r = r + wx * wy * wz * f[k + dk, j + dj, i + di]
    return r


def closure(name):
    """D(omega)/Dt along the parcels:  the change of xi, eta, zeta over 5-min
    windows vs the time integral of the terms (parcels above 1 km);  the
    correlation, the slope (change = slope * integral), and the regression
    coefficient of each term (1:  the term is consistent)"""
    d = pdata(name)
    t = np.asarray(d["time"][:])
    zz = np.asarray(d["z"][:])
    terms = ("tilt", "stretch", "sgs", "idiff", "ediff", "baro", "cor")
    for t0, t1 in ((1200.0, 1500.0), (2400.0, 2700.0), (3000.0, 3300.0)):
        i0, i1 = int(np.argmin(np.abs(t - t0))), int(np.argmin(np.abs(t - t1)))
        m = zz[i0:i1 + 1].min(0) > 1000.0
        for c in ("xi", "eta", "zeta"):
            om = np.asarray(d[c][:])
            obs = (om[i1] - om[i0])[m]
            X = []
            for q in terms:
                a = np.asarray(d["%s_%s" % (c, q)][:])
                if q in ("tilt", "stretch"):
                    I = np.trapezoid(a[i0:i1 + 1], t[i0:i1 + 1], axis=0)
                else:      # the tendency of the step that ends at each time
                    I = (a[i0 + 1:i1 + 1] * np.diff(t[i0:i1 + 1])[:, None]).sum(0)
                X.append(I[m])
            X = np.array(X).T
            tot = X.sum(1)
            r = np.corrcoef(obs, tot)[0, 1]
            slope = (obs * tot).sum() / (tot * tot).sum()
            use = [k for k in range(len(terms)) if np.abs(X[:, k]).max() > 0]
            coef = np.linalg.lstsq(X[:, use], obs, rcond=None)[0]
            print("  %4.0f-%4.0f s %-4s (%d parcels):  corr %.2f, slope %.2f;  coefficients: %s" % (
                t0, t1, c, m.sum(), r, slope,
                " ".join("%s %.2f" % (terms[k], cf) for k, cf in zip(use, coef))))


def t_np():
    go("pvb_np1", dict(S, **ON, timax=900.0))
    go("pvb_np4", dict(S, **ON, timax=900.0), np_=4)
    w = same_pdata("pvb_np1", "pvb_np4")
    print("  1 vs 4 processors:  parcel output %s" % ("IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))


def t_rst():
    s = dict(S, **ON, timax=2700.0, rstfrq=TRST)
    go("pvb_full", s)
    go("pvb_rst", dict(s, irst=1, rstnum=1, restart_reset_frqtim=False), restart_from="pvb_full")
    w = same_pdata("pvb_full", "pvb_rst", t0=TRST + 1.0)
    print("  restart at %.0f s:  parcel output after it %s" % (TRST, "IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))


def hill_files(h0=1500.0, a=8000.0, x0=20000.0):
    """perts.dat (itern = 4) for the default 60 x 60, dx = 2 km grid"""
    d = os.path.join(RUNS, "pvb_ter_files")
    os.makedirs(d, exist_ok=True)
    x = (np.arange(60) - 29.5) * 2000.0
    X, Y = np.meshgrid(x, x)
    zs = h0 / (1.0 + ((X - x0) ** 2 + Y ** 2) / a ** 2) ** 1.5
    p = os.path.join(d, "perts.dat")
    np.asarray(zs, dtype="<f4").tofile(p)
    return p


def vort_at_parcels(name, low=False):
    """xi, eta (parcels) vs xvort, yvort (3-D output) interpolated in x, y,
    sigma:  rms difference / rms value at the 3-D output times, parcels
    above 500 m AGL and more than 2 dx from the boundaries"""
    import netCDF4
    d = pdata(name)
    tp = np.asarray(d["time"][:])
    out = []
    for k, t in enumerate((1800.0, 2700.0, 3600.0), 3):
        n = int(np.argmin(np.abs(tp - t)))
        g = netCDF4.Dataset(os.path.join(RUNS, name, "cm1out_t%06d.nc" % k))
        xh, yh, zh = (np.asarray(g[v][:], "f8") * 1000.0 for v in ("xh", "yh", "zh"))
        xf, yf, zf = (np.asarray(g[v][:], "f8") * 1000.0 for v in ("xf", "yf", "zf"))
        zt = zf[-1]
        zs = np.asarray(g["zs"][0], "f8") if "zs" in g.variables else np.zeros((len(yh), len(xh)))
        x, y, z = (np.asarray(d[v][n], "f8") for v in ("x", "y", "z"))
        zsp = trilin(zs[None].repeat(2, 0), xh, yh, np.array([0.0, 1.0]), x, y, np.zeros_like(x))
        sig = zt * (z - zsp) / (zt - zsp)
        agl = (z - zsp <= 500.0) if low else (z - zsp > 500.0)
        ok = agl & (z - zsp > 0.0) & (np.abs(x) < 56000.0) & (np.abs(y) < 56000.0) & (sig < zh[-1])
        row = []
        # the 3-D vorticity at its own C-grid points
        for a, b, cx, cy, cz in (("xi", "xvort", xh, yf, zf), ("eta", "yvort", xf, yh, zf),
                                 ("zeta", "zvort", xf, yf, zh)):
            f = trilin(np.asarray(g[b][0], "f8"), cx, cy, cz, x, y, sig)
            p = np.asarray(d[a][n], "f8")
            row.append(np.sqrt(((p - f)[ok] ** 2).mean()) / np.sqrt((f[ok] ** 2).mean()))
        out.append((tp[n], ok.sum(), row))
    return out


def terrain_terms(name):
    """rms of the terrain parts of dw/dy and dw/dx (the chain-rule terms)
    over rms of xi, eta, from the 3-D output at 1 h (sizes the effect)"""
    import netCDF4
    g = netCDF4.Dataset(os.path.join(RUNS, name, "cm1out_t000005.nc"))
    zh = np.asarray(g["zh"][:], "f8") * 1000.0
    zt = float(np.asarray(g["zf"][:])[-1]) * 1000.0
    dx = 2000.0
    zs = np.asarray(g["zs"][0], "f8")
    w = np.asarray(g["winterp"][0], "f8") if "winterp" in g.variables else None
    if w is None:
        return None
    dwds = np.gradient(w, zh, axis=0)
    sx = -(zt - zh[:, None, None]) / (zt - zs[None]) * np.gradient(zs, dx, axis=1)[None]
    sy = -(zt - zh[:, None, None]) / (zt - zs[None]) * np.gradient(zs, dx, axis=0)[None]
    xi, eta = np.asarray(g["xvort"][0], "f8"), np.asarray(g["yvort"][0], "f8")
    xi = 0.25 * (xi[1:, 1:] + xi[1:, :-1] + xi[:-1, 1:] + xi[:-1, :-1])          # to scalar points
    eta = 0.25 * (eta[1:, :, 1:] + eta[1:, :, :-1] + eta[:-1, :, 1:] + eta[:-1, :, :-1])
    m = np.abs(sx) + np.abs(sy) > 0.02          # over the slopes
    return (np.sqrt(((sy * dwds)[m] ** 2).mean()) / np.sqrt((xi[m] ** 2).mean()),
            np.sqrt(((sx * dwds)[m] ** 2).mean()) / np.sqrt((eta[m] ** 2).mean()), m.sum())


def t_ter():
    pf = hill_files()
    # pdcomp and a moving domain are not available with terrain (stock
    # CM1):  a fixed domain, the storm (~12 m/s east) reaches the hill
    # (x = 20 km) at ~30 min
    s = dict(S, prcl_vortbud=1, prcl_pdcomp=0, output_pdcomp=0, output_vort=1, output_zs=1,
             output_winterp=1, imove=0, umove=0.0, vmove=0.0)
    if not os.environ.get("PVB_ANALYZE"):
        go("pvb_ter_flat", s)
        run("pvb_ter", SER, dict(s, terrain_flag=True, itern=4), copy_files=[pf], timeout=4 * 3600)
    # (prcl_vort gives no zvort at the parcels with terrain:  zeta is
    # checked against the 3-D output below)
    ok = True
    for name in ("pvb_ter_flat", "pvb_ter"):
        for low in (False, True):
            for t, n, row in vort_at_parcels(name, low):
                print("  %-12s %s t=%5.0f  (%4d parcels)  rms(parcel - 3-D)/rms:  xi %.4f  eta %.4f  zeta %.4f" % (
                    name, "<500 m" if low else ">500 m", t, n, row[0], row[1], row[2]))
                if name == "pvb_ter" and not low:
                    ok &= max(row) < 0.02
    tt = terrain_terms("pvb_ter")
    if tt:
        print("  terrain terms over the slopes (%d points):  rms(dsigma/dy dw/dsigma)/rms(xi) %.3f, "
              "rms(dsigma/dx dw/dsigma)/rms(eta) %.3f" % (tt[2], tt[0], tt[1]))
    closure("pvb_ter")
    print("  ter %s" % ("PASS" if ok else "FAIL"))


TER = dict(S, prcl_vortbud=1, prcl_pdcomp=0, output_pdcomp=0, imove=0, umove=0.0, vmove=0.0,
           terrain_flag=True, itern=4)


def t_ter_np():
    pf = hill_files()
    s = dict(TER, timax=900.0)
    run("pvb_ter_np1", SER, s, copy_files=[pf], timeout=4 * 3600)
    os.environ["OMPI_MCA_rmaps_base_oversubscribe"] = "1"
    run("pvb_ter_np4", MPI, s, np=4, copy_files=[pf], timeout=4 * 3600)
    w = same_pdata("pvb_ter_np1", "pvb_ter_np4")
    print("  terrain, 1 vs 4 processors:  parcel output %s" % ("IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))


def t_ter_rst():
    pf = hill_files()
    s = dict(TER, timax=2700.0, rstfrq=TRST)
    run("pvb_ter_full", SER, s, copy_files=[pf], timeout=4 * 3600)
    run("pvb_ter_rst", SER, dict(s, irst=1, rstnum=1, restart_reset_frqtim=False), restart_from="pvb_ter_full",
        copy_files=[pf], timeout=4 * 3600)
    w = same_pdata("pvb_ter_full", "pvb_ter_rst", t0=TRST + 1.0)
    print("  terrain, restart at %.0f s:  parcel output after it %s" % (TRST, "IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))


tests = dict(off=t_off, on=t_on, np=t_np, rst=t_rst, ter=t_ter, ter_np=t_ter_np, ter_rst=t_ter_rst)

if __name__ == "__main__":
    names = sys.argv[1:] or ["all"]
    if names == ["all"]:
        names = list(tests)
    for n in names:
        print("==== %s" % n)
        tests[n]()
