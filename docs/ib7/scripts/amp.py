"""phase-locked 2-Hz (first harmonic) amplitude and mean of p' at cells 1..4 upstream of the
front wall (moving:  of the cut cell;  stationary:  of the building), sub-step records.
python amp.py <run> <A|B> t0 t1"""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import t7; T = t7.T
run, kind, t0, t1 = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
NI = T.NX
raw = open(os.path.join(T.RUNS, run, "ib7dbg.bin"), "rb").read()
rec = 8 + 4 * NI + 4 * (NI + 1) + 4 * 7 * NI
n = len(raw) // rec
A = np.frombuffer(raw[:n * rec], np.uint8).reshape(n, rec)
xs = A[:, :8].copy().view("f8")[:, 0]
pp = A[:, 8:8 + 4 * NI].copy().view("f4").astype("f8")
nst = int(round(T.TMAX / 0.1)); per = n // nst
if kind == "B":
    nl = next(per - k for k in range(per - 1, 0, -1) if xs[k] < xs[k - 1])
    idx = np.concatenate([np.arange(s * per + per - nl, s * per + per) for s in range(nst)])
    t = xs[idx] / T.U
else:
    # stationary:  xs = 0;  the last-stage records are the last nl of each step (same nl as B:  16)
    nl = 16
    idx = np.concatenate([np.arange(s * per + per - nl, s * per + per) for s in range(nst)])
    dts = 0.1 / nl
    t = np.concatenate([s * 0.1 + (np.arange(nl) + 0.5) * dts for s in range(nst)])
m = (t >= t0) & (t <= t1); idx = idx[m]; t = t[m]
p = 3.5e5 * (pp[idx] - pp[idx].mean(1, keepdims=True))
L = T.NX * T.DX
if kind == "B":
    g = ((T.XC - T.HX - T.U * t - T.X0) % L) / T.DX
    iw = np.floor(g).astype(int); ph = g - iw
else:
    iw = np.full(len(t), T.IB1); ph = 1.0 - ((T.U * t / T.DX) % 1.0)
out = []
for q in range(1, 5):
    y = p[np.arange(len(t)), (iw - q) % NI]
    X = np.c_[np.ones_like(ph), np.cos(2 * np.pi * ph), np.sin(2 * np.pi * ph), np.cos(4 * np.pi * ph), np.sin(4 * np.pi * ph)]
    c = np.linalg.lstsq(X, y, rcond=None)[0]
    out.append((np.hypot(c[1], c[2]), np.hypot(c[3], c[4]), c[0]))
print("%-14s %s  2-Hz / 4-Hz amplitude (mean) of p' at cells 1-4 upstream:  " % (run, kind) +
      "   ".join("%5.1f /%4.1f (%5.1f)" % o for o in out))
