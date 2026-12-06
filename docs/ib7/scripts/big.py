"""180-s big-domain fs runs with the debug cut-cell flux build:  python big.py run <name> <A|B> | report"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "tests"))
import test_ib7 as T
EXE = os.environ.get("EXE")         # the debug build (experiments.patch applied)
if sys.argv[1] == "run":
    name, kind = sys.argv[2], sys.argv[3]
    s = dict(T.BOX)
    if kind == "B": s.update(T.MOVE)
    T.go(name, s, exe=EXE, np_=1)
else:
    pairs = [("ib7_fs_A", "ib7_fs_B", "baseline"), ("ib7_fs_Acb", "ib7_fs_Bcb", "flux band"),
             ("ib7_fs_Acb", "ib7_fs_Bcbap50", "flux band + half share"),
             ("ib7_fs_Acbd25", "ib7_fs_Bcbd25", "flux band + diffusion 2.5 m2/s"),
             ("ib7_fs_Acbd100", "ib7_fs_Bcbd100", "flux band + diffusion 10 m2/s")]
    if len(sys.argv) > 2: pairs = pairs[-2:]
    for a, b, lab in pairs:
        tA, dA = T.probes(a, False); t, d = T.probes(b, True)
        tf, fA = T.force(a, False); _, f = T.force(b, True)
        m = t >= T.TSTAT; mf = tf >= T.TSTAT
        print("== %s  (%s vs %s)" % (lab, b, a))
        print("  B-A mean / 2-Hz:  " + "   ".join("%s %+5.1f / %5.2f" % (k, (d[k]-dA[k])[m].mean(), T.osc(t, d[k]-dA[k])) for k in d))
        print("  force: mean %+.1f%% of A's   2-Hz %7.0f" % (100*(f-fA)[mf].mean()/fA[mf].mean(), T.osc(tf, f-fA)))
        for w0 in np.arange(0.0, T.TMAX-1e-6, 30.0):
            mm = (tA >= w0) & (tA < w0+30)
            print("    %3.0f-%3.0f  " % (w0, w0+30) + "  ".join("%s A %5.1f (%4.1f) B-A %+5.1f" % (k, dA[k][mm].mean(), dA[k][mm].std(), (d[k]-dA[k])[mm].mean()) for k in dA))
        T.galilean(a, b)
