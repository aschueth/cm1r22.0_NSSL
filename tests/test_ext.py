"""
Runs CM1 driven by external-model data (ext_read = 1, src/extdata.F).

    python3 test_ext.py <case> [np]

cases:
    sc_quick   2024-05-24 18Z HRRR f28-f29, 3 km, 30 min (conversion check)
    sc_morr    same, Morrison microphysics (ptype=5; snow/graupel numbers diagnosed)
    clear      2026-05-13 12Z HRRR f03-f09, 3 km, 6 h (drift test, clear air)
    clear_mstav  same, mavail = HRRR MSTAV (ext_mavail = 1)
    supercell  2024-05-24 18Z HRRR f28-f33, 1 km, 5 h (storm initiation in CM1)
    supercell00  same, started at 00Z (f30) with the storms ongoing
    rst        restart reproduces the full run (sfcmodel=3 slab, RRTMGP)

HRRR files are in ../../hrrr_data/<date>_<cycle>z (tools/hrrr_download.py).
"""
import glob, os, sys
from rt import run, ROOT

EXE = os.path.join(ROOT, "build_serial", "run", "cm1.exe")
EXE_MPI = os.path.join(ROOT, "build_mpi", "run", "cm1.exe")
DATA = os.path.join(os.path.dirname(ROOT), "hrrr_data")


def hrrr(sub, hours):
    fs = []
    for h in hours:
        f = glob.glob(os.path.join(DATA, sub, "hrrr.*.f%02d.grib2" % h))
        if len(f) != 1:
            raise FileNotFoundError("%s f%02d" % (sub, h))
        fs.append(f[0])
    return fs


def base(nx, dx, nz, dz, dt, timax, tap):
    return dict(
        nx=nx, ny=nx, nz=nz, dx=dx, dy=dx, dz=dz, dtl=dt, timax=timax, tapfrq=tap,
        statfrq=-60.0, apmasscon=0, isnd=7, iinit=0, imove=0, umove=0.0, vmove=0.0,
        icor=1, lspgrad=0, irbc=4, ptype=3, zd=15000.0,
        cm1setup=1, sfcmodel=3, isfcflx=1, ctrlat=35.5, ctrlon=-97.5,
        ext_read=1, output_format=2, output_sfcflx=1, output_sfcparams=1,
        output_sfcdiags=1, output_psfc=1,
    )


def go(name, settings, files, np=1):
    s = dict(settings)
    s["ext_files"] = ",".join("'%s'" % os.path.basename(f) for f in files)
    exe = EXE_MPI if np > 1 else EXE
    return run(name, exe, s, np=np, files=files, timeout=6 * 3600)


if __name__ == "__main__":
    case = sys.argv[1]
    np_ = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    if case == "sc_quick":
        s = base(100, 3000.0, 45, 400.0, 10.0, 1800.0, 600.0)
        go("ext_sc_quick", s, hrrr("20240524_18z", [28, 29]), np_)
    elif case == "sc_morr":
        s = base(100, 3000.0, 45, 400.0, 10.0, 1800.0, 600.0)
        s["ptype"] = 5
        go("ext_sc_morr", s, hrrr("20240524_18z", [28, 29]), np_)
    elif case in ("clear", "clear_mstav"):
        # mesoscale setup (like HRRR):  MYNN PBL and surface layer, slab soil
        # model initialized from HRRR, RRTMGP radiation at the real date/place
        s = base(134, 3000.0, 45, 400.0, 10.0, 21600.0, 1800.0)
        s.update(ctrlat=35.5, ctrlon=-97.5, cm1setup=2, ipbl=4, sfcmodel=6,
                 radopt=3, dtrad=300.0, season=1, horizturb=1, l_inf=0.0)
        # clear:  mavail from HRRR's surface fluxes (ext_mavail=2, default)
        # clear_mstav:  HRRR's MSTAV (ext_mavail=1)
        if case == "clear_mstav":
            s["ext_mavail"] = 1
        go("ext_" + case, s, hrrr("20260513_12z", range(3, 10)), np_)
    elif case == "supercell":
        # 2024-05-24 18Z HRRR f28-f33 (22Z-03Z):  the HRRR initiates an isolated
        # supercell west of OKC near 00Z that tracks east.  1 km, stretched
        # vertical grid (100 m at the ground to 500 m above 6 km, top 20 km),
        # mesoscale physics as in "clear", Thompson microphysics.
        s = base(336, 1000.0, 48, 500.0, 6.0, 18000.0, 900.0)
        s.update(ny=264, ctrlat=35.8, ctrlon=-97.2, stretch_z=1, ztop=20000.0,
                 str_bot=0.0, str_top=6000.0, dz_bot=100.0, dz_top=500.0,
                 adapt_dt=1, cm1setup=2, ipbl=4, sfcmodel=6, radopt=3, dtrad=300.0,
                 season=1, horizturb=1, l_inf=0.0, zd=16000.0)
        go("ext_supercell", s, hrrr("20240524_18z", range(28, 34)), np_)
    elif case == "supercell00":
        # same, started at 00Z (f30) with the HRRR storms already in the initial state
        s = base(336, 1000.0, 48, 500.0, 6.0, 10800.0, 900.0)
        s.update(ny=264, ctrlat=35.8, ctrlon=-97.2, stretch_z=1, ztop=20000.0,
                 str_bot=0.0, str_top=6000.0, dz_bot=100.0, dz_top=500.0,
                 adapt_dt=1, cm1setup=2, ipbl=4, sfcmodel=6, radopt=3, dtrad=300.0,
                 season=1, horizturb=1, l_inf=0.0, zd=16000.0,
                 rstfrq=1800.0, restart_format=2)
        go("ext_supercell00", s, hrrr("20240524_18z", range(30, 34)), np_)
    elif case == "rst":
        # restart (netCDF restart files) must reproduce the full run exactly
        from rt import compare
        s = base(100, 3000.0, 45, 400.0, 10.0, 1200.0, 600.0)
        s.update(rstfrq=600.0, restart_format=2, radopt=3, dtrad=300.0)
        f = hrrr("20240524_18z", [28, 29])
        go("ext_rst_full", s, f, np_)
        s2 = dict(s, irst=1, rstnum=1)
        s2["ext_files"] = ",".join("'%s'" % os.path.basename(x) for x in f)
        run("ext_rst_rst", EXE_MPI if np_ > 1 else EXE, s2, np=np_, files=f,
            restart_from="ext_rst_full")
        for b in ("cm1out_t000003.nc", "cm1rst_000002.nc"):
            print(b, compare("ext_rst_full", "ext_rst_rst", b))
    else:
        raise SystemExit(__doc__)
