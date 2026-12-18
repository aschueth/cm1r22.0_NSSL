"""Small harness for testing CM1 restart files.

run(name, exe, settings, np=1, restart_from=None, files=None)
    Make tests/runs/<name>, copy the run/ data files and namelist.input
    (with `settings` applied), optionally copy restart files from another
    run directory, link (files) or copy (copy_files) other files, eg a
    parent run's cm1nest.nc, and run cm1.  Returns the run directory.

compare(dir_a, dir_b, fname)
    Compare every variable in two netCDF files.  Returns max abs difference
    over all variables (0.0 means bit-for-bit identical).
"""
import os, re, shutil, subprocess, glob, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RUN = os.path.join(ROOT, "run")
RUNS = os.path.join(HERE, "runs")


def set_namelist(text, settings):
    for key, val in settings.items():
        if isinstance(val, bool):
            val = ".true." if val else ".false."
        pat = re.compile(r"^(\s*%s\s*=\s*)[^,\n]*," % re.escape(key), re.M | re.I)
        text, n = pat.subn(lambda m: m.group(1) + str(val) + ",", text)
        if n != 1:
            raise KeyError("namelist key %s found %d times" % (key, n))
    return text


def link_or_copy(src, dst):
    """Symlink src to dst; fall back to a hard link, then a copy (symlinks
    fail on some filesystems, eg NTFS)."""
    try:
        os.symlink(src, dst)
    except OSError:
        try:
            os.link(src, dst)
        except OSError:
            shutil.copy(src, dst)


def run(name, exe, settings, np=1, restart_from=None, namelist=None, timeout=3600, files=None,
        copy_files=None):
    d = os.path.join(RUNS, name)
    if os.path.exists(d):
        shutil.rmtree(d)
    os.makedirs(d)
    for f in os.listdir(RUN):
        src = os.path.join(RUN, f)
        if f == "namelist.input" or (os.path.isdir(src) and f != "SBM_input_33"):
            continue
        link_or_copy(src, os.path.join(d, f))
    text = open(namelist or os.path.join(RUN, "namelist.input")).read()
    open(os.path.join(d, "namelist.input"), "w").write(set_namelist(text, settings))
    if restart_from:
        for f in glob.glob(os.path.join(RUNS, restart_from, "cm1rst*")):
            shutil.copy(f, d)
    for f in files or []:
        link_or_copy(os.path.abspath(f), os.path.join(d, os.path.basename(f)))
    for f in copy_files or []:
        shutil.copy(f, d)
    cmd = [os.path.abspath(exe)]
    if np > 1:
        cmd = ["mpirun", "-np", str(np)] + cmd
    with open(os.path.join(d, "log.txt"), "w") as log:
        r = subprocess.run(cmd, cwd=d, stdout=log, stderr=subprocess.STDOUT, timeout=timeout)
    tail = open(os.path.join(d, "log.txt"), errors="replace").read()[-3000:]
    ok = r.returncode == 0 and "Program terminated normally" in tail
    print("%-34s %s" % (name, "ok" if ok else "FAILED (exit %d)" % r.returncode))
    if not ok:
        print(tail[-1500:])
        raise RuntimeError("run %s failed" % name)
    return d


def compare(a, b, fname, skip=("time",), quiet=False):
    import netCDF4
    fa = netCDF4.Dataset(os.path.join(RUNS, a, fname))
    fb = netCDF4.Dataset(os.path.join(RUNS, b, fname))
    worst, nvar, bad = 0.0, 0, []
    for v in fa.variables:
        if v in skip:
            continue
        if v not in fb.variables:
            bad.append(v + " (missing)")
            continue
        if fa[v].dtype.kind in "SUO" or str(fa[v].dtype) == "|S1":
            if not np.array_equal(np.asarray(fa[v][:]), np.asarray(fb[v][:])):
                bad.append(v + " (text differs)")
            continue
        x = np.asarray(fa[v][:], dtype="f8")
        y = np.asarray(fb[v][:], dtype="f8")
        if x.shape != y.shape:
            bad.append("%s (shape %s vs %s)" % (v, x.shape, y.shape))
            continue
        nvar += 1
        dif = float(np.max(np.abs(x - y))) if x.size else 0.0
        if dif > 0:
            bad.append("%s (%.3g)" % (v, dif))
        worst = max(worst, dif)
    extra = set(fb.variables) - set(fa.variables) - set(skip)
    bad += [v + " (extra)" for v in sorted(extra)]
    if not quiet:
        status = "IDENTICAL" if not bad else "DIFFERENT (%d): " % len(bad) + ", ".join(bad[:12]) + (", ..." if len(bad) > 12 else "")
        print("  compare %s: %s vs %s  (%d vars)  %s" % (fname, a, b, nvar, status))
    return worst if not bad or worst > 0 else float("inf")
