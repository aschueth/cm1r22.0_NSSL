"""Test 1: default supercell case (Morrison, LES tke, open boundaries).

Continuous run 0-1800 s vs. restart at 900 s, for binary and netCDF
restart files.  Also checks binary restart files are byte-identical to
those from the unmodified cm1r22.0.
"""
import filecmp, glob, os, sys
sys.path.insert(0, os.path.dirname(__file__))
from rt import run, compare, RUNS, ROOT

new = os.path.join(ROOT, "build_serial/run/cm1.exe")
old = os.path.join(ROOT, "build_pristine_serial/run/cm1.exe")

base = dict(timax=1800.0, tapfrq=900.0, rstfrq=900.0, statfrq=300.0, output_format=2)
bin_ = dict(base, restart_format=1)
nc = dict(base, restart_format=2)
rst = dict(irst=1, rstnum=1)

run("t1_pristine_full", old, bin_)
run("t1_bin_full", new, bin_)
run("t1_nc_full", new, nc)
run("t1_bin_rst", new, dict(bin_, **rst), restart_from="t1_bin_full")
run("t1_nc_rst", new, dict(nc, **rst), restart_from="t1_nc_full")

print("binary restart files, modified vs unmodified cm1r22.0:")
for f in sorted(glob.glob(os.path.join(RUNS, "t1_pristine_full", "cm1rst*"))):
    g = os.path.join(RUNS, "t1_bin_full", os.path.basename(f))
    print("  %-26s %s" % (os.path.basename(f), "byte-identical" if filecmp.cmp(f, g, shallow=False) else "DIFFERENT"))

print("history output:")
compare("t1_bin_full", "t1_nc_full", "cm1out_t000003.nc")   # writing nc restarts changes nothing
compare("t1_bin_rst", "t1_nc_rst", "cm1out_t000003.nc")     # restart from binary == from netcdf
compare("t1_bin_full", "t1_bin_rst", "cm1out_t000003.nc")   # (info) restart vs continuous
print("restart file written at 1800 s after restarting from netcdf vs continuous run:")
compare("t1_nc_full", "t1_nc_rst", "cm1rst_000002.nc")
