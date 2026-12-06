"""Plots for the cut-cell buildings test (tests/test_ib7.py, 50 x 50 x 30 m building, 180 s runs)."""
import sys, os, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "tests"))
import test_ib7 as T
OUT = os.environ.get("OUT", os.path.dirname(os.path.abspath(__file__)))
U, DX, NX, NY, NZ = T.U, T.DX, T.NX, T.NY, T.NZ
x = T.X0 + DX * (np.arange(NX) + 0.5); y = T.Y0 + DX * (np.arange(NY) + 0.5); z = DX * (np.arange(NZ) + 0.5)
X1, X2, Y1, Y2, ZT = T.XC - T.HX, T.XC + T.HX, T.YC - T.HY, T.YC + T.HY, T.HZ
XL, YL, ZL = (T.XC - 110, T.XC + 230), (-110, 110), 70     # zoom
C_A, C_B, C_R = "#257de0", "#f47230", "#00b894"            # categorical slots 1-3
DIV, SEQ = "RdBu_r", "Blues"
INK, INK2 = "#191919", "#666666"
plt.rcParams.update({"axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.titlecolor": INK, "font.size": 9})


def load(name, t, moving):
    d = T.nc(name, t)
    u = np.asarray(d["u"][0], "f8"); v = np.asarray(d["v"][0], "f8"); w = np.asarray(d["w"][0], "f8")
    p = np.asarray(d["prs"][0], "f8")
    uc = 0.5 * (u[:, :, :-1] + u[:, :, 1:]); vc = 0.5 * (v[:, :-1, :] + v[:, 1:, :]); wc = 0.5 * (w[:-1] + w[1:])
    if moving: uc = uc + U
    p = p - p.mean(axis=(1, 2), keepdims=True)
    f = dict(u=uc, v=vc, w=wc, p=p)
    if moving:
        s = U * t / DX
        f = {k: T.shiftx(a, s) for k, a in f.items()}
    return f


def mean(name, moving, t0=60.0, t1=120.0, dt=0.5):
    ts = np.arange(t0, t1 + 1e-6, dt)
    acc = None
    for t in ts:
        f = load(name, t, moving)
        acc = f if acc is None else {k: acc[k] + f[k] for k in f}
    return {k: a / len(ts) for k, a in acc.items()}


def bh(ax, k=0):
    if z[k] < ZT:
        ax.add_patch(Rectangle((X1, Y1), X2 - X1, Y2 - Y1, fc="0.35", ec=INK, lw=0.8, zorder=5))
    else:
        ax.add_patch(Rectangle((X1, Y1), X2 - X1, Y2 - Y1, fill=False, ec=INK, ls="--", lw=0.8, zorder=5))


def bxz(ax):
    ax.add_patch(Rectangle((X1, 0), X2 - X1, ZT, fc="0.35", ec=INK, lw=0.8, zorder=5))


def fig_pressure(R):
    """mean p': two levels and an x-z section;  A, B, Bbr, B-A, Bbr-A"""
    j = T.JM; ks = (0, 3)
    cols = (("A", "stationary"), ("B", "moving, cut cells"), ("Bbr", "moving, penalization (old)"))
    fig, axs = plt.subplots(3, 5, figsize=(19, 9.5), constrained_layout=True)
    for r in range(3):
        for c in range(5):
            ax = axs[r, c]
            if c < 3:
                f = R[cols[c][0]]["p"]; lab = cols[c][1]; cm, lo, hi = DIV, -60, 60
            else:
                f = R[("B", "Bbr")[c - 3]]["p"] - R["A"]["p"]
                lab = ("cut cells", "penalization (old)")[c - 3] + " − stationary"; cm, lo, hi = DIV, -15, 15
            if r < 2:
                k = ks[r]
                im = ax.pcolormesh(x, y, f[k], cmap=cm, vmin=lo, vmax=hi, shading="nearest")
                bh(ax, k); ax.set_xlim(*XL); ax.set_ylim(*YL)
                ax.set_title("%s\np', z = %.1f m" % (lab, z[k]) if r == 0 else "z = %.1f m" % z[k])
                ax.set_ylabel("y (m)") if c == 0 else None
            else:
                im = ax.pcolormesh(x, z, f[:, j, :], cmap=cm, vmin=lo, vmax=hi, shading="nearest")
                bxz(ax); ax.set_xlim(*XL); ax.set_ylim(0, ZL)
                ax.set_title("x–z section, y = %.1f m" % y[j]); ax.set_xlabel("x (m)")
                ax.set_ylabel("z (m)") if c == 0 else None
            ax.set_aspect("equal")
            if c in (2, 4):
                fig.colorbar(im, ax=axs[r, :3] if c == 2 else axs[r, 3:], shrink=0.9, pad=0.01).set_label(
                    "p' (Pa)" if c == 2 else "Δp' (Pa)")
    fig.suptitle("Pressure perturbation, free-slip ground, mean over 60–120 s in the building's frame\n"
                 "(p' = pressure minus its horizontal mean at each level;  building 50 × 50 × 30 m on a 5 m grid)",
                 fontsize=11, color=INK)
    p = os.path.join(OUT, "cc_pressure_mean.png"); fig.savefig(p, dpi=105); plt.close(fig); return p


def fig_series(tag):
    """front probe p' and building force vs time:  A, B, Bbr"""
    fig, axs = plt.subplots(2, 1, figsize=(11, 7.2), constrained_layout=True, sharex=True)
    runs = (("ib7_%s_A" % tag, False, C_A, "stationary"), ("ib7_%s_B" % tag, True, C_B, "moving, cut cells"),
            ("ib7_%s_Bbr" % tag, True, C_R, "moving, penalization (old)"))
    t0, t1 = 100.0, 104.0
    for name, mv, col, lab in runs:
        t, d = T.probes(name, mv); m = (t >= t0) & (t <= t1)
        axs[0].plot(t[m], d["front"][m], color=col, lw=2, label=lab)
        axs[0].annotate(lab, (t[m][-1], d["front"][m][-1]), xytext=(6, 0), textcoords="offset points",
                        color=INK, va="center", fontsize=9)
        t, f = T.force(name, mv); m = (t >= t0) & (t <= t1)
        axs[1].plot(t[m], f[m] / 1000.0, color=col, lw=2, label=lab)
    axs[0].set_ylabel("p' 1.5 cells upstream of the front face (Pa)")
    axs[1].set_ylabel("force on the air (10³ m⁴ s⁻²)")
    axs[1].set_xlabel("time (s)   [the moving building crosses one grid cell every 0.5 s]")
    for ax in axs:
        ax.grid(True, color="0.9", lw=0.6); ax.set_axisbelow(True)
        for s in ("top", "right"): ax.spines[s].set_visible(False)
        for tt in np.arange(t0, t1 + 1e-6, 0.5): ax.axvline(tt, color="0.85", lw=0.6, zorder=0)
    axs[0].legend(loc="upper left", frameon=False, ncol=3)
    axs[0].set_xlim(t0, t1 + 0.9)
    fig.suptitle("Grid-crossing oscillation (%s)" % {"fs": "free-slip ground", "ss": "semi-slip ground",
                                                     "tlm": "semi-slip ground + TLM"}[tag], fontsize=11, color=INK)
    p = os.path.join(OUT, "cc_%s_series.png" % tag); fig.savefig(p, dpi=105); plt.close(fig); return p


def fig_flow(R, tag):
    """horizontal wind at two levels and w in the x-z section:  A, B, B-A"""
    j = T.JM; ks = (0, 3)
    fig, axs = plt.subplots(3, 3, figsize=(16, 9.5), constrained_layout=True)
    for r in range(3):
        for c, (key, lab) in enumerate((("A", "stationary, 10 m/s wind"), ("B", "moving, cut cells (building frame)"), (None, "u: cut cells − stationary"))):
            ax = axs[r, c]
            if r < 2:
                k = ks[r]
                if key:
                    f = R[key]; s = np.hypot(f["u"][k], f["v"][k])
                    im = ax.pcolormesh(x, y, s, cmap=SEQ, vmin=0, vmax=15, shading="nearest")
                    ax.streamplot(x, y, f["u"][k], f["v"][k], color="0.2", density=1.6, linewidth=0.5, arrowsize=0.6)
                else:
                    im = ax.pcolormesh(x, y, R["B"]["u"][k] - R["A"]["u"][k], cmap=DIV, vmin=-2, vmax=2, shading="nearest")
                bh(ax, k); ax.set_xlim(*XL); ax.set_ylim(*YL)
                ax.set_title("%s\nz = %.1f m" % (lab, z[k]) if r == 0 else "z = %.1f m" % z[k])
            else:
                if key:
                    f = R[key]
                    im = ax.pcolormesh(x, z, f["w"][:, j, :], cmap=DIV, vmin=-4, vmax=4, shading="nearest")
                    ax.streamplot(x, z[:16], f["u"][:16, j, :], f["w"][:16, j, :], color="0.2", density=(2.0, 0.8), linewidth=0.5, arrowsize=0.6)
                    ax.set_title("w, x–z section, y = %.1f m" % y[j])
                else:
                    im = ax.pcolormesh(x, z, R["B"]["w"][:, j, :] - R["A"]["w"][:, j, :], cmap=DIV, vmin=-2, vmax=2, shading="nearest")
                    ax.set_title("w: cut cells − stationary")
                bxz(ax); ax.set_xlim(*XL); ax.set_ylim(0, ZL); ax.set_xlabel("x (m)")
            ax.set_aspect("equal")
            if r < 2 and c == 1:
                fig.colorbar(im, ax=axs[r, :2], shrink=0.9, pad=0.01).set_label("horizontal wind (m/s)")
            if r == 2 and c == 1:
                fig.colorbar(im, ax=axs[r, :2], shrink=0.9, pad=0.01).set_label("w (m/s)")
            if c == 2:
                fig.colorbar(im, ax=ax, shrink=0.9, pad=0.01).set_label("difference (m/s)")
    fig.suptitle("Flow around the building (%s), mean over 60–120 s in the building's frame" %
                 {"fs": "free-slip ground", "tlm": "semi-slip ground + TLM"}[tag], fontsize=11, color=INK)
    p = os.path.join(OUT, "cc_%s_flow.png" % tag); fig.savefig(p, dpi=105); plt.close(fig); return p


if __name__ == "__main__":
    what = sys.argv[1:] or ["fs"]
    for tag in what:
        print(fig_series(tag))
        R = {"A": mean("ib7_%s_A" % tag, False), "B": mean("ib7_%s_B" % tag, True)}
        if tag == "fs":
            R["Bbr"] = mean("ib7_%s_Bbr" % tag, True)
            print(fig_pressure(R))
        print(fig_flow(R, tag))
