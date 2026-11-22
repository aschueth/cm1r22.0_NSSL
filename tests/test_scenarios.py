"""Restart scenarios: binary vs netCDF restart files must give identical results.

usage:  python test_scenarios.py <scenario> [<scenario> ...]

For each scenario:
  <s>_bin_full, <s>_nc_full : 0-1200 s, restart files every 600 s
  <s>_bin_rst,  <s>_nc_rst  : restart from t=600 s (optionally with changed
                              settings / processors / grid), run to 1200 s
Then the two restarted runs are compared (history output at 1200 s, and
the restart files written at 1200 s), and should be bit-for-bit identical.
"""
import glob, os, sys
sys.path.insert(0, os.path.dirname(__file__))
from rt import run, compare, ROOT, RUNS

SER = os.path.join(ROOT, "build_serial/run/cm1.exe")
MPI = os.path.join(ROOT, "build_mpi/run/cm1.exe")

base = dict(timax=1200.0, tapfrq=600.0, rstfrq=600.0, statfrq=300.0, output_format=2)

SLANT = dict(cm1setup=2, ipbl=1, sfcmodel=2, bbc=3, isfcflx=1, sgsmodel=0, radopt=3, slant_sw=1)
STR = dict(nx=90, ny=90, dx=1000.0, dy=1000.0, dtl=5.0,
           stretch_x=1, dx_inner=1000.0, dx_outer=3000.0, nos_x_len=60000.0, tot_x_len=120000.0,
           stretch_y=1, dy_inner=1000.0, dy_outer=3000.0, nos_y_len=60000.0, tot_y_len=120000.0)

# name: (settings for both parts, extra settings on restart, exe, np first, np restart)
SCEN = {
    # surface layer, YSU PBL, ocean mixed layer, RRTMG radiation (+ Morrison
    # effective radii), passive tracers and parcels
    "phys": (dict(cm1setup=2, ipbl=1, sfcmodel=2, bbc=3, isfcflx=1, oceanmodel=2,
                  radopt=2, iptra=1, iprcl=1, sgsmodel=0), {}, SER, 1, 1),
    # MYNN PBL and surface layer (myx-3d/2d arrays, PBL tendencies)
    "mynn": (dict(cm1setup=2, ipbl=4, sfcmodel=6, bbc=3, isfcflx=1, sgsmodel=0), {}, SER, 1, 1),
    # change settings on restart: add tracers + parcels, turn off moving swaths
    "change": (dict(), dict(iptra=1, iprcl=1, imove=0), SER, 1, 1),
    # interpolate to a new grid on restart (same domain size)
    "interp": (dict(), dict(nx=80, ny=80, nz=50, dx=1500.0, dy=1500.0, dz=400.0, dtl=6.0), SER, 1, 1),
    # MPI: write on 4 processors, restart on 6 (new domain decomposition)
    "mpi": (dict(), dict(), MPI, 4, 6),
    # RTE+RRTMGP radiation with slant-path shortwave (radopt=3, slant_sw=1)
    "slant": (dict(cm1setup=2, ipbl=1, sfcmodel=2, bbc=3, isfcflx=1, sgsmodel=0,
                   radopt=3, slant_sw=1), {}, SER, 1, 1),
    # ... and with MPI:  written on 4 processors, restarted on 6
    "slant_mpi": (dict(cm1setup=2, ipbl=1, sfcmodel=2, bbc=3, isfcflx=1, sgsmodel=0,
                       radopt=3, slant_sw=1), {}, MPI, 4, 6),
    # slant-path shortwave on a horizontally stretched grid (1 km -> 3 km)
    "slant_str": (dict(SLANT, **STR), {}, SER, 1, 1),
    "slant_str_mpi": (dict(SLANT, **STR), {}, MPI, 4, 6),
}


def main(name):
    both, after, exe, np1, np2 = SCEN[name]
    s1 = dict(base, **both)
    s2 = dict(s1, irst=1, rstnum=1, **after)
    for fmt, tag in ((1, "bin"), (2, "nc")):
        run("%s_%s_full" % (name, tag), exe, dict(s1, restart_format=fmt), np=np1)
        run("%s_%s_rst" % (name, tag), exe, dict(s2, restart_format=fmt), np=np2,
            restart_from="%s_%s_full" % (name, tag))
    compare("%s_bin_full" % name, "%s_nc_full" % name, "cm1out_t000003.nc")
    # history files of the restarted run (new ".02" files if settings changed)
    outs = sorted(glob.glob(os.path.join(RUNS, name + "_bin_rst", "cm1out_*.nc")))
    for f in outs:
        compare("%s_bin_rst" % name, "%s_nc_rst" % name, os.path.basename(f))
    compare("%s_nc_full" % name, "%s_nc_rst" % name, "cm1rst_000002.nc")


if __name__ == "__main__":
    for n in sys.argv[1:]:
        main(n)
