"""Band + diffusion comparison plots:  baseline vs band + 2.5 / 10 m2/s (180-s fs runs)."""
import os, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mk2 import T, load, mean, bh, bxz, x, y, z, XL, YL, ZL, X1, X2, ZT, DIV, SEQ, INK, INK2, OUT, U, DX
C = ["#257de0", "#f47230", "#00b894"]
S = [("", "baseline (5th order)"), ("cbd25", "band + 2.5 m²/s"), ("cbd100", "band + 10 m²/s")]
T0, T1 = 120.0, 180.0
def nm(tag, kind): return "ib7_fs_%s%s" % (kind, tag)
def style(ax):
    ax.grid(True, color="0.9", lw=0.6); ax.set_axisbelow(True)
    for s in ("top", "right"): ax.spines[s].set_visible(False)

def fig_force():
    fig, axs = plt.subplots(3, 1, figsize=(11, 10), constrained_layout=True)
    for (tag, lab), col in zip(S, C):
        t, fA = T.force(nm(tag, "A"), False); _, fB = T.force(nm(tag, "B"), True)
        n = max(1, int(round(1.0 / (t[1] - t[0]))))
        sm = lambda a: np.convolve(a, np.ones(n) / n, mode="same")
        m = (t >= 20) & (t <= T.TMAX - 0.6)
        axs[0].plot(t[m], sm(fA)[m] / 1e3, color=col, lw=2, label=lab)
        mm = (t >= 30) & (t <= T.TMAX - 0.6)
        axs[1].plot(t[mm], sm(fB - fA)[mm] / 1e3, color=col, lw=2, label=lab)
        z_ = (t >= 150) & (t <= 154)
        axs[2].plot(t[z_], (fB - fA)[z_] / 1e3, color=col, lw=2, label=lab)
        mf = t >= T.TSTAT
        print("%-22s A mean %.0f  B-A mean %+.1f%%  2-Hz %.0f" % (lab, fA[mf].mean(), 100 * (fB - fA)[mf].mean() / fA[mf].mean(), T.osc(t, fB - fA)))
    axs[0].set_title("Force on the air, stationary building (1-s running mean)", loc="left", color=INK)
    axs[0].set_ylabel("force (10³ m⁴ s⁻²)")
    axs[1].set_title("Moving minus stationary force (1-s running mean): the steady Galilean error", loc="left", color=INK)
    axs[1].set_ylabel("Δ force (10³ m⁴ s⁻²)"); axs[1].axhline(0, color=INK2, lw=0.8)
    axs[2].set_title("Moving minus stationary force, raw, 150–154 s: the 2-Hz grid-crossing oscillation", loc="left", color=INK)
    axs[2].set_ylabel("Δ force (10³ m⁴ s⁻²)"); axs[2].set_xlabel("time (s)"); axs[2].axhline(0, color=INK2, lw=0.8)
    for tt in np.arange(150, 154.01, 0.5): axs[2].axvline(tt, color="0.85", lw=0.6, zorder=0)
    for ax in axs: style(ax); ax.legend(frameon=False, ncol=3, loc="upper right")
    p = os.path.join(OUT, "bd_force.png"); fig.savefig(p, dpi=105); plt.close(fig); return p

def maps(R, key, title, fname, rng, drng, label):
    """columns: 3 schemes + 2 differences from baseline;  rows: z = 2.5, 17.5 m and the x-z section"""
    j = T.JM; ks = (0, 3)
    fig, axs = plt.subplots(3, 5, figsize=(19, 9.5), constrained_layout=True)
    for r in range(3):
        for c in range(5):
            ax = axs[r, c]
            if c < 3:
                f = R[c][key]; lab = S[c][1]; lo, hi, cm = rng[0], rng[1], (DIV if rng[0] < 0 else SEQ)
            else:
                f = R[c - 2][key] - R[0][key]; lab = S[c - 2][1] + "  −  baseline"; lo, hi, cm = -drng, drng, DIV
            if r < 2:
                k = ks[r]
                im = ax.pcolormesh(x, y, f[k], cmap=cm, vmin=lo, vmax=hi, shading="nearest")
                if key == "u" and c < 3:
                    ax.contour(x, y, f[k], [0.0], colors=INK, linewidths=1.0)
                bh(ax, k); ax.set_xlim(*XL); ax.set_ylim(*YL)
                ax.set_title("%s\nz = %.1f m" % (lab, z[k]) if r == 0 else "z = %.1f m" % z[k], fontsize=9)
                if c == 0: ax.set_ylabel("y (m)")
            else:
                im = ax.pcolormesh(x, z, f[:, j, :], cmap=cm, vmin=lo, vmax=hi, shading="nearest")
                if key == "u" and c < 3:
                    ax.contour(x, z, f[:, j, :], [0.0], colors=INK, linewidths=1.0)
                bxz(ax); ax.set_xlim(*XL); ax.set_ylim(0, ZL); ax.set_xlabel("x (m)")
                ax.set_title("x–z section through the centre", fontsize=9)
                if c == 0: ax.set_ylabel("z (m)")
            ax.set_aspect("equal")
            if c == 2: fig.colorbar(im, ax=axs[r, :3], shrink=0.9, pad=0.01).set_label(label)
            if c == 4: fig.colorbar(im, ax=axs[r, 3:], shrink=0.9, pad=0.01).set_label("Δ " + label)
    fig.suptitle(title, fontsize=11, color=INK)
    p = os.path.join(OUT, fname); fig.savefig(p, dpi=100); plt.close(fig); return p

def fig_gal(RA, RB):
    """moving minus stationary p' per scheme"""
    j = T.JM; ks = (0, 3)
    fig, axs = plt.subplots(3, 3, figsize=(13, 9.5), constrained_layout=True)
    for c in range(3):
        f = RB[c]["p"] - RA[c]["p"]
        for r in range(3):
            ax = axs[r, c]
            if r < 2:
                k = ks[r]; im = ax.pcolormesh(x, y, f[k], cmap=DIV, vmin=-10, vmax=10, shading="nearest")
                bh(ax, k); ax.set_xlim(*XL); ax.set_ylim(*YL)
                ax.set_title("%s\nz = %.1f m" % (S[c][1], z[k]) if r == 0 else "z = %.1f m" % z[k], fontsize=9)
            else:
                im = ax.pcolormesh(x, z, f[:, j, :], cmap=DIV, vmin=-10, vmax=10, shading="nearest")
                bxz(ax); ax.set_xlim(*XL); ax.set_ylim(0, ZL); ax.set_xlabel("x (m)")
                ax.set_title("x–z section", fontsize=9)
            ax.set_aspect("equal")
    fig.colorbar(im, ax=axs, shrink=0.6, pad=0.01).set_label("moving − stationary p' (Pa)")
    fig.suptitle("Galilean error: moving minus stationary mean p', %.0f–%.0f s (building frame)" % (T0, T1), fontsize=11, color=INK)
    p = os.path.join(OUT, "bd_galilean.png"); fig.savefig(p, dpi=100); plt.close(fig); return p

def fig_lines(RA):
    """centreline profiles (y = centre, z = 2.5 m and 12.5 m):  u and p'"""
    j = T.JM
    fig, axs = plt.subplots(2, 2, figsize=(13, 7.5), constrained_layout=True, sharex=True)
    m = (x >= XL[0]) & (x <= XL[1])
    for (tag, lab), col, R in zip(S, C, RA):
        for c, k in enumerate((0, 2)):
            u = R["u"][k, j].copy(); p = R["p"][k, j].copy()
            inb = (x > X1) & (x < X2)
            u[inb] = np.nan; p[inb] = np.nan
            axs[0, c].plot(x[m], u[m], color=col, lw=2, label=lab)
            axs[1, c].plot(x[m], p[m], color=col, lw=2, label=lab)
            # recirculation length behind the building
            xb = x[(x > X2)]; ub = u[(x > X2)]
            neg = np.where(ub < 0)[0]
            if len(neg):
                L = xb[neg[-1]] - X2 if neg[-1] < 60 else np.nan
                print("%-22s z=%.1f  reverse flow behind the back face out to %.0f m" % (lab, z[k], L))
    for c, k in enumerate((0, 2)):
        axs[0, c].set_title("Centreline, z = %.1f m" % z[k], loc="left", color=INK)
        for r in range(2):
            ax = axs[r, c]; style(ax)
            ax.axvspan(X1, X2, color="0.85", zorder=0); ax.axhline(0, color=INK2, lw=0.8)
        axs[1, c].set_xlabel("x (m)   [grey: building]")
    axs[0, 0].set_ylabel("u (m/s)"); axs[1, 0].set_ylabel("p' (Pa)")
    axs[0, 0].legend(frameon=False, loc="lower left")
    fig.suptitle("Stationary building, mean %.0f–%.0f s: wind and pressure along the centreline" % (T0, T1), fontsize=11, color=INK)
    p = os.path.join(OUT, "bd_centreline.png"); fig.savefig(p, dpi=105); plt.close(fig); return p

if __name__ == "__main__":
    print(fig_force())
    RA = [mean(nm(t, "A"), False, T0, T1, 1.0) for t, _ in S]
    RB = [mean(nm(t, "B"), True, T0, T1, 1.0) for t, _ in S]
    print(maps(RA, "p", "Stationary building: mean p', %.0f–%.0f s, and change from the baseline scheme" % (T0, T1),
               "bd_pressure.png", (-60, 60), 15, "p' (Pa)"))
    print(maps(RA, "u", "Stationary building: mean u, %.0f–%.0f s (black line: u = 0, edge of reverse flow), and change from baseline" % (T0, T1),
               "bd_wake_u.png", (-6, 14), 5, "u (m/s)"))
    print(fig_lines(RA))
    print(fig_gal(RA, RB))
