"""Shortwave radiation over terrain:  rad_terrain (slope, aspect and terrain
shadows in the surface shortwave, radopt = 2 or 3) and the slant-path
shortwave over terrain (slant_sw = 1, radopt = 3).

usage:  python test_radter.py <case> [np] [baseline cm1.exe]

cases:
    reg     with the baseline executable (the code before these changes, 3rd
            argument):  bit for bit (a) the slant-path shortwave on flat
            ground, (b) RRTMG and (c) RTE+RRTMGP over terrain with
            rad_terrain = 0
    slope   RRTMG over a ridge and a hill (synthetic external data, terrain
            in the external file), low evening sun:  the change of the
            surface shortwave with rad_terrain = 1 against the slope factor
            and the shadows computed here from the analytic terrain;  1 vs
            np processors bit for bit
    slant   RTE+RRTMGP, clear sky, an atmosphere uniform in height over the
            same terrain:  the slant-path surface shortwave and heating
            must equal the vertical-column ones (the air the ray crosses is
            the same at every height);  the baseline (layers along CM1's
            terrain-following levels, pressures from their thicknesses)
            for comparison (it can stop:  pressures outside RRTMGP's
            range);  1 vs np processors bit for bit
    cloud   RTE+RRTMGP slant path, a cloud patch west-northwest of the hill:
            the shadow on the terrain where rays traced through the model's
            cloud field put it (and not under the cloud, as with vertical
            columns)
"""
import os, re, sys
import numpy as np
import netCDF4

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import synth_wrfout as sw
from rt import run, compare, ROOT, RUNS
from test_terrain import make_ext, ext_run, outs, field, exe, IDEAL, EXE, cloud_env, cloud_patch

# 01 UTC on 1 June at 40 N, 105 W:  the sun about 15 degrees above the
# west-northwest horizon
HOURS = (1, 3)
SFC = dict(imoist=1, ptype=5, sfcmodel=2, isfcflx=0, output_sfcparams=1, output_sfcflx=1,
           timax=60.0, tapfrq=60.0, dtrad=300.0)
INNER = (slice(12, -12), slice(12, -12))


def ridge(X, Y):
    """a north-south ridge (1500 m) west of the centre and a round hill (700 m)
    east of it, on 300 m"""
    return (300.0 + 1500.0 * np.exp(-((X + 12e3) / 4e3) ** 2)
            + 700.0 * np.exp(-((X - 14e3) ** 2 + (Y - 10e3) ** 2) / 4e3 ** 2))


def ridge_grad(X, Y):
    a = 1500.0 * np.exp(-((X + 12e3) / 4e3) ** 2)
    b = 700.0 * np.exp(-((X - 14e3) ** 2 + (Y - 10e3) ** 2) / 4e3 ** 2)
    zx = a * (-2.0 * (X + 12e3) / 4e3 ** 2) + b * (-2.0 * (X - 14e3) / 4e3 ** 2)
    zy = b * (-2.0 * (Y - 10e3) / 4e3 ** 2)
    return zx, zy


def base_namelist():
    """run/namelist.input without the options the baseline does not know"""
    nl = os.path.join(RUNS, "radter_base_namelist.input")
    os.makedirs(RUNS, exist_ok=True)
    with open(os.path.join(ROOT, "run", "namelist.input")) as fi, open(nl, "w") as fo:
        fo.writelines(l for l in fi if not l.strip().startswith("rad_terrain"))
    return nl


def sun(name):
    """zenith, azimuth (degrees) from the log (rad_terrain or slant SW line)"""
    txt = open(os.path.join(RUNS, name, "log.txt")).read()
    m = re.findall(r"zenith =\s*([-\d.]+)\s+azimuth =\s*([-\d.]+)", txt)
    return float(m[-1][0]), float(m[-1][1])


def grid(f):
    nc = netCDF4.Dataset(f)
    xh = np.asarray(nc["xh"][:], "f8") * 1000.0
    yh = np.asarray(nc["yh"][:], "f8") * 1000.0
    X, Y = np.meshgrid(xh - xh.mean(), yh - yh.mean())
    return X, Y


def main(case, np_, base_exe):
    ok = True
    env = sw.stable_env(qv=0.004)
    if case == "reg":
        if not base_exe:
            raise SystemExit("reg needs the baseline cm1.exe (3rd argument)")
        nl = base_namelist()
        # (a) slant-path shortwave on flat ground (the default sounding)
        s = dict(cm1setup=2, ipbl=1, sfcmodel=2, bbc=3, isfcflx=1, sgsmodel=0, radopt=3, slant_sw=1,
                 timax=1200.0, tapfrq=600.0, output_format=2)
        run("rt_reg_slant_new", EXE, s, np=1)
        run("rt_reg_slant_base", base_exe, s, np=1, namelist=nl)
        for f in outs("rt_reg_slant_new"):
            ok &= compare("rt_reg_slant_base", "rt_reg_slant_new", os.path.basename(f)) == 0.0
        # (b), (c) over terrain with rad_terrain = 0
        p = make_ext("radter", ridge, env, hours=HOURS)
        for tag, extra in (("rrtmg", dict(radopt=2)), ("rrtmgp", dict(radopt=3, slant_sw=0))):
            st = dict(SFC, timax=600.0, tapfrq=300.0, **extra)
            ext_run("rt_reg_%s_new" % tag, p, dict(st, rad_terrain=0), 1)
            ext_run("rt_reg_%s_base" % tag, p, st, 1, namelist=nl, exe_=base_exe)
            for f in outs("rt_reg_%s_new" % tag):
                ok &= compare("rt_reg_%s_base" % tag, "rt_reg_%s_new" % tag, os.path.basename(f)) == 0.0
    elif case == "slope":
        p = make_ext("radter", ridge, env, hours=HOURS)
        st = dict(SFC, radopt=2)
        ext_run("rt_slope_0", p, dict(st, rad_terrain=0), 1)
        ext_run("rt_slope_1", p, dict(st, rad_terrain=1), 1)
        f0 = outs("rt_slope_0")[-1]
        f1 = outs("rt_slope_1")[-1]
        zen, az = sun("rt_slope_1")
        print("  sun:  zenith %.2f, azimuth %.2f degrees" % (zen, az))
        cz = np.cos(np.radians(zen))
        ex = np.sin(np.radians(zen)) * np.sin(np.radians(az))
        ey = np.sin(np.radians(zen)) * np.cos(np.radians(az))
        X, Y = grid(f1)
        zdat = float(netCDF4.Dataset(os.path.join(RUNS, "rt_slope_1", "cm1ext.nc")).zdatum)
        zs = field(f1, "zs")
        print("  terrain:  model vs analytic, max |difference| %.2f m" % np.abs(zs + zdat - ridge(X, Y)).max())
        zx, zy = ridge_grad(X, Y)
        fan = np.maximum(0.0, 1.0 - (zx * ex + zy * ey) / cz)
        # shadows:  march toward the sun over the analytic terrain (to the
        # edge of the domain, as the model)
        ux, uy = ex / np.hypot(ex, ey), ey / np.hypot(ex, ey)
        cot = cz / np.hypot(ex, ey)
        h0 = ridge(X, Y)
        xmin, xmax, ymin, ymax = X.min(), X.max(), Y.min(), Y.max()
        shade = np.zeros(X.shape, bool)
        for s in np.arange(50.0, 120e3, 50.0):
            xs = X + s * ux
            ys = Y + s * uy
            inside = (xs >= xmin) & (xs <= xmax) & (ys >= ymin) & (ys <= ymax)
            shade |= inside & (ridge(xs, ys) > h0 + s * cot)
        fpred = np.where(shade, 0.0, fan)
        d = (field(f1, "swdnb") - field(f0, "swdnb"))[INNER]
        fp = fpred[INNER]
        fa = fan[INNER]
        sh = shade[INNER]
        # the direct beam on a horizontal surface:  from the points in
        # shadow (d = -direct) and from the lit slopes (d = (f-1) direct)
        dsh = -d[sh & (fa > 0.2)]
        lit = (~sh) & (np.abs(fa - 1.0) > 0.15)
        dlit = d[lit] / (fa[lit] - 1.0)
        print("  direct beam (horizontal), W/m2:  from shadows %.1f +- %.1f (%d points);  "
              "from lit slopes %.1f +- %.1f (%d points)" %
              (dsh.mean(), dsh.std(), dsh.size, dlit.mean(), dlit.std(), dlit.size))
        dirb = np.median(dlit)
        err = d - (fp - 1.0) * dirb
        bad = np.abs(err) > 0.25 * dirb
        print("  change of the surface shortwave vs the prediction:  rms %.2f W/m2 (direct beam %.1f);  "
              "points off by more than 25%% of the beam:  %d of %d (shadow edges);  "
              "in shadow:  model %d, predicted %d" %
              (np.sqrt(np.mean(err ** 2)), dirb, bad.sum(), bad.size,
               (d < -0.9 * dirb).sum(), (fp == 0.0).sum()))
        ok &= sh.sum() > 20 and lit.sum() > 100
        ok &= abs(dsh.mean() / dlit.mean() - 1.0) < 0.05
        ok &= dlit.std() < 0.05 * dlit.mean()
        ok &= bad.sum() < 0.03 * bad.size
        ok &= np.sqrt(np.mean(err ** 2)) < 0.05 * dirb
        # the net shortwave at the ground (gsw) changes by (1 - albedo) times that
        # (uniform land use:  one albedo)
        g = (field(f1, "gsw") - field(f0, "gsw"))[INNER]
        k = np.sum(g * d) / np.sum(d * d)
        print("  gsw change / swdnb change:  %.4f (1 - albedo);  max |residual| %.3f W/m2" %
              (k, np.abs(g - k * d).max()))
        ok &= 0.6 < k < 0.95 and np.abs(g - k * d).max() < 0.01 * dirb
        if np_ > 1:
            ext_run("rt_slope_np%d" % np_, p, dict(st, rad_terrain=1), np_)
            for f in outs("rt_slope_1"):
                ok &= compare("rt_slope_1", "rt_slope_np%d" % np_, os.path.basename(f)) == 0.0
    elif case == "slant":
        if not base_exe:
            raise SystemExit("slant needs the baseline cm1.exe (3rd argument)")
        nl = base_namelist()
        p = make_ext("radter", ridge, env, hours=HOURS)
        st = dict(SFC, radopt=3, rad_terrain=0, output_radten=1)
        ext_run("rt_slant_v", p, dict(st, slant_sw=0), 1)
        ext_run("rt_slant_s", p, dict(st, slant_sw=1), 1)
        bst = {k: v for k, v in st.items() if k != "rad_terrain"}
        ext_run("rt_slant_bv", p, dict(bst, slant_sw=0), 1, namelist=nl, exe_=base_exe)
        try:
            ext_run("rt_slant_bs", p, dict(bst, slant_sw=1), 1, namelist=nl, exe_=base_exe)
            based = True
        except RuntimeError:
            # the baseline's tilted column takes the layer pressure thicknesses
            # of other columns:  over terrain its pressures can leave RRTMGP's range
            txt = open(os.path.join(RUNS, "rt_slant_bs", "log.txt")).read()
            m = re.search(r"RRTMGP error:[^\n]*", txt)
            print("  baseline slant-path run failed:  %s" % (m.group(0) if m else "(see its log)"))
            based = False
        zen, az = sun("rt_slant_s")
        print("  sun:  zenith %.2f, azimuth %.2f degrees" % (zen, az))
        pairs = [("new", "rt_slant_s", "rt_slant_v")]
        if based:
            pairs.append(("baseline", "rt_slant_bs", "rt_slant_bv"))
        res = {}
        for tag, a, b in pairs:
            fa = outs(a)[-1]
            fb = outs(b)[-1]
            ds = (field(fa, "swdnb") - field(fb, "swdnb"))[INNER]
            sv = field(fb, "swdnb")[INNER]
            ha = field(fa, "swten")[:, 12:-12, 12:-12]
            hb = field(fb, "swten")[:, 12:-12, 12:-12]
            rr = np.sqrt(np.mean((ha - hb) ** 2)) / np.sqrt(np.mean(hb ** 2))
            rc = np.abs((ha - hb).sum(0) / hb.sum(0)).max()
            res[tag] = (np.abs(ds).max(), rr, rc)
            print("  %-8s slant - vertical:  surface shortwave max |difference| %.3f W/m2 (of %.0f);  "
                  "heating:  rms difference %.4f of rms, column sums within %.4f" %
                  (tag, res[tag][0], sv.mean(), rr, rc))
        # (the heating is mapped back from the heights the rays sampled to
        # the column's levels:  linear in height, which smooths sharp
        # features of the profile a little)
        ok &= res["new"][0] < 0.5 and res["new"][1] < 0.02 and res["new"][2] < 0.01
        if np_ > 1:
            ext_run("rt_slant_np%d" % np_, p, dict(st, slant_sw=1), np_)
            for f in outs("rt_slant_s"):
                ok &= compare("rt_slant_s", "rt_slant_np%d" % np_, os.path.basename(f)) == 0.0
    elif case == "cloud":
        # a saturated patch (radius 4 km, 3.5-4.5 km MSL) west-northwest of
        # the hill, so that the low sun casts its shadow onto the hill;  the
        # shadow expected from rays traced here through the model's cloud
        # field (from each surface point toward the sun) vs the shadow in
        # the surface shortwave, with the slant path and with vertical columns
        cenv = cloud_env(z1=1.0e5, z2=1.0e5, rh_out=0.6)
        pc = make_ext("radter_cloud", ridge, cenv, hours=HOURS,
                      moist=cloud_patch(0.0, 14.5e3, 8.0e3, z1=3500.0, z2=4500.0, rh_in=1.05, rh_out=0.6))
        p0 = make_ext("radter_clear", ridge, cenv, hours=HOURS)
        st = dict(SFC, radopt=3, rad_terrain=0, timax=300.0, tapfrq=300.0, dtrad=60.0)
        ext_run("rt_cloud_s", pc, dict(st, slant_sw=1), 1)
        ext_run("rt_cloud_v", pc, dict(st, slant_sw=0), 1)
        ext_run("rt_cloud_c", p0, dict(st, slant_sw=1), 1)
        zen, az = sun("rt_cloud_s")
        f = outs("rt_cloud_s")[-1]
        nc = netCDF4.Dataset(f)
        qc = np.asarray(nc["qc"][0], "f8")
        sig = np.asarray(nc["zh"][:], "f8") * 1000.0
        maxz = float(nc["zf"][-1]) * 1000.0
        X, Y = grid(f)
        zs = field(f, "zs")
        print("  sun:  zenith %.2f, azimuth %.2f degrees;  cloud water max %.2f g/kg, %d cloudy points" %
              (zen, az, qc.max() * 1e3, (qc > 1e-5).sum()))
        # rays:  from each surface point, steps of 100 m in height
        tz = np.tan(np.radians(zen))
        ux, uy = np.sin(np.radians(az)), np.cos(np.radians(az))
        dxm = X[0, 1] - X[0, 0]
        cloudy = qc > 1.0e-5
        exp_sh = np.zeros(X.shape, bool)
        for h in np.arange(100.0, 8000.0, 100.0):
            xs = X + h * tz * ux
            ys = Y + h * tz * uy
            ii = np.clip(np.rint((xs - X[0, 0]) / dxm).astype(int), 0, X.shape[1] - 1)
            jj = np.clip(np.rint((ys - Y[0, 0]) / dxm).astype(int), 0, X.shape[0] - 1)
            z = zs + h                      # height of the ray (m above the datum)
            zq = zs[jj, ii]
            s = (z - zq) * maxz / (maxz - zq)   # sigma at the ray's point
            kk = np.clip(np.searchsorted(sig, s), 0, len(sig) - 1)
            exp_sh |= cloudy[kk, jj, ii] & (s >= 0.0)
        clear = field(outs("rt_cloud_c")[-1], "swdnb")
        res = {}
        for tag, name in (("slant", "rt_cloud_s"), ("vertical", "rt_cloud_v")):
            sh = field(outs(name)[-1], "swdnb") < 0.7 * clear
            iou = (sh & exp_sh).sum() / max(1, (sh | exp_sh).sum())
            res[tag] = iou
            print("  %-8s shadow (swdnb < 70%% of clear sky):  %d points (expected %d);  overlap with the "
                  "traced shadow (intersection / union) %.3f" % (tag, sh.sum(), exp_sh.sum(), iou))
        ok &= exp_sh.sum() > 20
        ok &= res["slant"] > 0.7 and res["vertical"] < 0.3
    else:
        raise SystemExit("unknown case " + case)
    print("%-6s %s" % (case, "PASS" if ok else "FAIL"))
    return ok


if __name__ == "__main__":
    case = sys.argv[1]
    np_ = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    base = sys.argv[3] if len(sys.argv) > 3 else None
    sys.exit(0 if main(case, np_, base) else 1)
