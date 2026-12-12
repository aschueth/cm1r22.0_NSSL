"""Prescribed heat sources (&heat_params, toy.input;  src/heatsrc.F).

    python test_heat.py <case> [baseline_cm1.exe]

cases:
    off    no heat sources:  bit-identical to a build without heatsrc.F
           (give that build's cm1.exe;  default supercell, output_thbudget = 1)
    khain  the low-level heating of Khain et al. (2004), formerly iinit = 15,
           as a heat source:  bit-identical to iinit = 15 in a build before
           heatsrc.F (give that build's cm1.exe;  the 2-D case of
           test_sdm.py khain with Morrison microphysics, 25 min)
    toy    data_heat/toy.input (&toyparms format of the r19.5 code) on the
           default supercell:  td_heat matches the prescribed shape and ramp;
           the same sources in &heat_params give an identical run;  a
           restart (netcdf) reproduces the full run
    frame  heat_frame = 1 (fixed to the ground) with umove,vmove:  the
           heating moves across the domain at -umove,-vmove
    azim   heat sources with the azimuthally averaged theta budget
           (doazimavg, output_thbudget = 1) stop with a message;  with
           output_thbudget = 0 the run is not stopped by the check
"""
import os, sys, glob, shutil
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rt import run, compare, ROOT, RUNS, RUN

HERE = os.path.dirname(os.path.abspath(__file__))
SER = os.path.join(ROOT, "build_serial/run/cm1.exe")
TOY = os.path.join(HERE, "data_heat", "toy.input")
SND = os.path.join(HERE, "data_sdm", "input_sounding")

BASE = dict(output_format=2, timax=1800.0, tapfrq=600.0, statfrq=60.0, output_thbudget=1)


def nml(tag, heat, base=None):
    """namelist.input with a &heat_params group (heat:  {name: [values]})"""
    p = os.path.join(RUNS, "namelist.heat_%s" % tag)
    os.makedirs(RUNS, exist_ok=True)
    text = open(base or os.path.join(RUN, "namelist.input")).read()
    text += "\n &heat_params\n" + "".join(
        " %s = %s,\n" % (k, ", ".join(str(x) for x in v)) for k, v in heat.items()) + " /\n"
    open(p, "w").write(text)
    return p


def ds(name, k):
    import netCDF4
    return netCDF4.Dataset(os.path.join(RUNS, name, "cm1out_t%06d.nc" % k))


# the sources of toy.input (warm and warm0;  warm1 and cold have zero amplitude)
TOYHEAT = dict(heat_amp=[0.020, -0.04], heat_xc=[-10000.0, -600.0], heat_yc=[-20000.0, -11600.0],
               heat_zc=[3500.0, 0.0], heat_rad=[5000.0, 2000.0], heat_depth=[1500.0, 1000.0],
               heat_t1=[0.0, 10500.0], heat_t2=[3600.0, 10650.0], heat_t3=[3601.0, 10651.0],
               heat_t4=[4800.0, 10800.0])


def shape(d, xc, yc, zc, rad, depth):
    x = np.asarray(d["xh"][:]) * 1e3
    y = np.asarray(d["yh"][:]) * 1e3
    z = np.asarray(d["zh"][:]) * 1e3
    h = np.maximum(0.0, 1.0 - ((x[None, :] - xc) ** 2 + (y[:, None] - yc) ** 2) / rad ** 2)
    v = np.maximum(0.0, 1.0 - (z - zc) ** 2 / depth ** 2)
    return v[:, None, None] * h[None, :, :]


if __name__ == "__main__":
    case = sys.argv[1]
    if case == "off":
        base_exe = sys.argv[2]
        base_nml = os.path.join(os.path.dirname(os.path.dirname(base_exe)), "run", "namelist.input")
        run("heat_off_new", SER, BASE)
        run("heat_off_old", base_exe, BASE, namelist=base_nml)
        for f in sorted(glob.glob(os.path.join(RUNS, "heat_off_new", "cm1out_*.nc"))):
            compare("heat_off_new", "heat_off_old", os.path.basename(f))

    elif case == "khain":
        base_exe = sys.argv[2]
        base_nml = os.path.join(os.path.dirname(os.path.dirname(base_exe)), "run", "namelist.input")
        import test_sdm
        s = dict(test_sdm.S2, ptype=5, nx=480, nz=128, ztop=16000.0, zd=15000.0, rdalpha=0.1, dtl=0.4,
                 timax=1500.0, tapfrq=300.0, statfrq=60.0, cm1setup=0, sgsmodel=0, output_thbudget=0)
        run("heat_khain_old", base_exe, dict(s, iinit=15), namelist=base_nml, copy_files=[SND])
        # x runs from -30 to 30 km:  centre 5 km from the west edge
        heat = dict(heat_amp=["2.7777778e-3"], heat_xc=[-25000.0], heat_rad=[5000.0], heat_hshape=[2],
                    heat_vshape=[2], heat_zc=[500.0], heat_depth=[500.0], heat_t3=[1200.0], heat_t4=[1200.0])
        run("heat_khain_new", SER, dict(s, iinit=0), namelist=nml("khain", heat), copy_files=[SND])
        for f in sorted(glob.glob(os.path.join(RUNS, "heat_khain_new", "cm1out_*.nc"))):
            compare("heat_khain_new", "heat_khain_old", os.path.basename(f))

    elif case == "toy":
        s = dict(BASE, timax=3600.0, tapfrq=900.0)
        run("heat_toy", SER, s, files=[TOY])
        run("heat_toy_nml", SER, s, namelist=nml("toy", TOYHEAT))
        for f in sorted(glob.glob(os.path.join(RUNS, "heat_toy", "cm1out_*.nc"))):
            compare("heat_toy", "heat_toy_nml", os.path.basename(f))
        # td_heat against the prescribed source (warm:  ramp t/3600 over the first hour)
        for k in (2, 3, 4, 5):
            d = ds("heat_toy", k)
            t = float(d["time"][0])
            want = 0.020 * (t / 3600.0) * shape(d, -10000.0, -20000.0, 3500.0, 5000.0, 1500.0)
            got = np.asarray(d["td_heat"][0], "f8")
            print("  t = %5.0f s:  max td_heat %.6f (expected %.6f), max |error| %.2e K/s" % (
                t, got.max(), want.max(), np.abs(got - want).max()))
        # restart
        s = dict(s, rstfrq=1800.0, restart_format=2)
        run("heat_toy_full", SER, s, files=[TOY])
        run("heat_toy_rst", SER, dict(s, irst=1, rstnum=1), restart_from="heat_toy_full", files=[TOY])
        for k in (4, 5):
            compare("heat_toy_full", "heat_toy_rst", "cm1out_t%06d.nc" % k)

    elif case == "azim":
        s = dict(BASE, timax=120.0, tapfrq=60.0, doazimavg=True, azimavgfrq=60.0)
        try:
            run("heat_azim_bud", SER, s, files=[TOY])
            print("  heat sources + azimavg theta budget:  ran (FAIL:  should stop)")
        except RuntimeError:
            log = open(os.path.join(RUNS, "heat_azim_bud", "log.txt"), errors="replace").read()
            ok = "is not supported with heat sources" in log
            print("  heat sources + azimavg theta budget:  stopped, %s" % (
                "with the message (PASS)" if ok else "but without the message (FAIL)"))
        # (azimavg itself cannot find a centre in the default supercell and
        # stops at its first call, with or without heat sources:  check only
        # that the run gets there)
        try:
            run("heat_azim_nobud", SER, dict(s, output_thbudget=0), files=[TOY])
        except RuntimeError:
            pass
        log = open(os.path.join(RUNS, "heat_azim_nobud", "log.txt"), errors="replace").read()
        ok = "begin azimavg code" in log and "is not supported with heat sources" not in log
        print("  heat sources + azimavg without the theta budget:  %s" % (
            "not stopped by the check, azimavg called (PASS)" if ok else "FAIL"))

    elif case == "frame":
        heat = dict(heat_amp=[0.01], heat_xc=[-10000.0], heat_yc=[-20000.0], heat_zc=[3500.0],
                    heat_rad=[5000.0], heat_depth=[1500.0], heat_t4=[3600.0], heat_frame=[1])
        s = dict(BASE, timax=1800.0, tapfrq=600.0)
        run("heat_frame", SER, s, namelist=nml("frame", heat))
        import netCDF4
        um = vm = None
        for line in open(os.path.join(RUNS, "heat_frame", "namelist.input")):
            if line.strip().startswith("umove"):
                um = float(line.split("=")[1].split(",")[0])
            if line.strip().startswith("vmove"):
                vm = float(line.split("=")[1].split(",")[0])
        for k in (2, 3, 4):
            d = ds("heat_frame", k)
            t = float(d["time"][0])
            q = np.asarray(d["td_heat"][0], "f8").sum(axis=0)
            x = np.asarray(d["xh"][:]); y = np.asarray(d["yh"][:])
            xc = (q.sum(axis=0) * x).sum() / q.sum(); yc = (q.sum(axis=1) * y).sum() / q.sum()
            print("  t = %5.0f s:  heating centroid (%.2f, %.2f) km;  expected (%.2f, %.2f) km" % (
                t, xc, yc, (-10000.0 - um * t) / 1e3, (-20000.0 - vm * t) / 1e3))
