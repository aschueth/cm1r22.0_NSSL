"""SCALE-SDM (Shima et al. 2020 mixed-phase, Khain04 2-D cumulonimbus) vs the
CM1 port (ptype = 70, same case:  the low-level heating as a heat source).  Same measures for both.

  SCALE_RUN=<SCALE-SDM run dir> CM1_RUN=<tests/runs/sdm_khain> python cmp_khain.py
"""
import os, glob
import numpy as np
import netCDF4
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SC = os.environ.get("SCALE_RUN", "run_khain04")                 # SCALE-SDM run directory
CM = os.environ.get("CM1_RUN", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tests", "runs", "sdm_khain"))
OUT = os.path.dirname(os.path.abspath(__file__))
rd, eps = 287.04, 287.04 / 461.5
INK, INK2, GRID = "#1f1f1f", "#6b6b6b", "#e4e4e4"
C_SC, C_CM = "#257de0", "#f47230"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True,
                     "grid.color": GRID, "grid.linewidth": 0.6, "axes.spines.top": False,
                     "axes.spines.right": False, "legend.frameon": False})
CATS = ("qc", "qr", "qi", "qs", "qg")
DX = DZ = 125.0


def scale_all():
    fs = sorted(glob.glob(os.path.join(SC, "history.pe*.nc")))
    ds = [netCDF4.Dataset(f) for f in fs]
    t = np.asarray(ds[0]["time"][:])
    x = np.concatenate([np.asarray(d["x"][:]) for d in ds])
    z = np.asarray(ds[0]["z"][:])
    cat = lambda v: np.concatenate([np.asarray(d[v][:], "f4") for d in ds], axis=-1)   # (t,z,y,x) / (t,y,x)
    rho = cat("DENS")
    out = dict(t=t, x=x, z=z)
    for c in CATS:
        # mass per volume, averaged over the 2 y points
        out[c] = (rho * cat(c.upper() + "_sd")).mean(axis=2)          # (t,z,x) kg/m3
    out["prec"] = cat("PREC_sd").mean(axis=1)                          # (t,x)
    out["w"] = cat("W").mean(axis=2)
    return out


def cm1_all():
    fs = sorted(glob.glob(os.path.join(CM, "cm1out_t*.nc")))
    t, rows, prec, ws = [], {c: [] for c in CATS}, [], []
    for f in fs:
        d = netCDF4.Dataset(f)
        a = lambda v: np.asarray(d[v][0], "f4")[:, 0, :] if d[v][0].ndim == 3 else np.asarray(d[v][0], "f4")[0]
        th, qv, prs = a("th"), a("qv"), a("prs")
        T = th * (prs / 1.0e5) ** (rd / 1004.5)
        rhod = prs / (rd * T * (1.0 + qv / eps))
        for c in CATS:
            rows[c].append(rhod * a(c))
        prec.append(a("rain") * 10.0)                                  # cm -> mm
        w = np.asarray(d["w"][0], "f4")[:, 0, :]
        ws.append(0.5 * (w[1:] + w[:-1]))
        t.append(float(d["time"][0]))
        x = (np.asarray(d["xh"][:]) - float(d["xf"][0])) * 1e3   # from the west edge, as SCALE
        z = np.asarray(d["zh"][:]) * 1e3
    out = dict(t=np.array(t), x=x, z=z, prec=np.array(prec), w=np.array(ws))
    for c in CATS:
        out[c] = np.array(rows[c])
    return out


S, C = scale_all(), cm1_all()
print("SCALE prec units check (max over time of domain-mean):", S["prec"].mean(axis=1)[[0, 30, 60, -1]])
print("CM1  rain (mm) domain mean:", C["prec"].mean(axis=1)[[0, 30, 60, -1]])


def paths(o):
    # domain-mean water paths (kg/m2)
    p = {c: o[c].sum(axis=1).mean(axis=1) * DZ for c in CATS}
    p["ice"] = p["qi"] + p["qs"] + p["qg"]
    return p


PS, PC = paths(S), paths(C)
tm_s, tm_c = S["t"] / 60.0, C["t"] / 60.0

# SCALE PREC_sd:  accumulated (m) if it never decreases, else a rate (m/s)
sp = S["prec"].mean(axis=1)
if np.all(np.diff(sp) >= -1e-12):
    acc_s = sp * 1000.0
    acc_s_x = S["prec"][-1] * 1000.0
    print("SCALE PREC_sd treated as accumulated (m)")
else:
    rate = S["prec"]                      # m/s (kg/m2/s /1000)
    acc = np.cumsum(rate * 60.0, axis=0) * 1000.0
    acc_s, acc_s_x = acc.mean(axis=1), acc[-1]
    print("SCALE PREC_sd treated as a rate (m/s)")
acc_c, acc_c_x = C["prec"].mean(axis=1), C["prec"][-1]

# ---- figure 1:  time series
fig, ax = plt.subplots(1, 5, figsize=(16, 3.4), constrained_layout=True)
for axx, k, title in zip(ax, ("qc", "qr", "ice", "qg"), ("Cloud water path", "Rain water path",
                                                          "Ice path (ice+snow+graupel)", "Graupel path")):
    axx.plot(tm_s, PS[k], color=C_SC, lw=2, label="SCALE-SDM")
    axx.plot(tm_c, PC[k], color=C_CM, lw=2, ls="--", label="CM1 port")
    axx.set_title(title + " (kg m⁻², domain mean)", loc="left", fontsize=9)
    axx.set_xlabel("time (min)")
ax[4].plot(tm_s, acc_s, color=C_SC, lw=2); ax[4].plot(tm_c, acc_c, color=C_CM, lw=2, ls="--")
ax[4].set_title("Surface precipitation (mm, domain mean)", loc="left", fontsize=9)
ax[4].set_xlabel("time (min)")
ax[0].legend(loc="upper left")
fig.suptitle("2-D cumulonimbus (Shima et al. 2020):  SCALE-SDM (solid) vs CM1 ptype = 70 (dashed)",
             x=0.01, ha="left")
fig.savefig(os.path.join(OUT, "khain_series.png"), dpi=140)

# ---- figure 2:  x-z sections of condensate
times = (20, 30, 40, 60)
fig, ax = plt.subplots(2, len(times), figsize=(16, 6.4), constrained_layout=True, sharey=True)
lev = [0.01, 0.03, 0.1, 0.3, 1, 3]
for j, tmin in enumerate(times):
    for i, (o, lab) in enumerate(((S, "SCALE-SDM"), (C, "CM1 port"))):
        it = int(np.argmin(np.abs(o["t"] - 60.0 * tmin)))
        liq = (o["qc"][it] + o["qr"][it]) * 1e3        # g/m3
        ice = (o["qi"][it] + o["qs"][it] + o["qg"][it]) * 1e3
        a = ax[i, j]
        a.contourf(o["x"] / 1e3, o["z"] / 1e3, liq, levels=lev + [100], cmap="Blues", extend="neither")
        a.contour(o["x"] / 1e3, o["z"] / 1e3, ice, levels=[0.01, 0.1, 1], colors=["#c0398e"],
                  linewidths=[0.6, 1.0, 1.6])
        a.set_xlim(0, 32); a.set_ylim(0, 14); a.grid(False)
        a.set_title("%s,  %d min" % (lab, tmin), loc="left", fontsize=9)
        if j == 0: a.set_ylabel("z (km)")
        if i == 1: a.set_xlabel("x (km)")
fig.suptitle("Liquid (qc+qr, shaded, g m⁻³: 0.01, 0.03, 0.1, 0.3, 1, 3) and ice (qi+qs+qg, magenta "
             "contours 0.01, 0.1, 1 g m⁻³)", x=0.01, ha="left")
fig.savefig(os.path.join(OUT, "khain_sections.png"), dpi=130)

# ---- figure 3:  final surface precipitation vs x, and max w vs time
fig, ax = plt.subplots(1, 2, figsize=(11, 3.4), constrained_layout=True)
ax[0].plot(S["x"] / 1e3, acc_s_x, color=C_SC, lw=2, label="SCALE-SDM")
ax[0].plot(C["x"] / 1e3, acc_c_x, color=C_CM, lw=2, ls="--", label="CM1 port")
ax[0].set_xlim(0, 40); ax[0].set_xlabel("x (km)"); ax[0].legend()
ax[0].set_title("Accumulated surface precipitation at 90 min (mm)", loc="left", fontsize=9)
ax[1].plot(tm_s, S["w"].max(axis=(1, 2)), color=C_SC, lw=2)
ax[1].plot(tm_c, C["w"].max(axis=(1, 2)), color=C_CM, lw=2, ls="--")
ax[1].set_xlabel("time (min)"); ax[1].set_title("Max updraft (m/s)", loc="left", fontsize=9)
fig.savefig(os.path.join(OUT, "khain_precip_w.png"), dpi=140)

# ---- table
print("\n%-10s %8s %8s %8s %8s %8s %8s" % ("", "maxCWP", "maxRWP", "maxIce", "t(RWP)", "prec90", "maxw"))
for lab, P, o, acc in (("SCALE", PS, S, acc_s), ("CM1", PC, C, acc_c)):
    print("%-10s %8.3f %8.3f %8.3f %8.1f %8.3f %8.1f" % (lab, P["qc"].max(), P["qr"].max(), P["ice"].max(),
          o["t"][P["qr"].argmax()] / 60, acc[-1], o["w"].max()))
print("done")
