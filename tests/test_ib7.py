"""Buildings that move with the ground (ib_init = 7, src/ib7.F).

  python test_ib7.py <test> ...      (or "all")

Galilean test:  a building 10 x 10 grid cells wide and 6 high (50 x 50 x
30 m, dx = dy = dz = 5 m) in a box of 384 x 64 x 40 cells (1920 x 320 x
200 m), periodic in x, open (radiative) in y:
  A    stationary building, uniform wind U = 10 m/s (imove = 0)
  B    the same building and the ground moving at -U through air at rest
       (imove = 1, umove = U), cut cells (ib_smooth = 2)
  Bbr  as B, volume penalization (ib_smooth = 1), for comparison
B shifted back by U*t and with U added should equal A, up to the frame
dependence of CM1's own numerics (advection is not Galilean invariant):
the "ctl" test measures that with a random perturbation and no building.
(A with ib_smooth = 2 is the same as with ib_smooth = 1:  the walls of a
stationary building lie on grid faces, so no cell is cut.)

The sounding is dry adiabatic (no gravity waves), with a Rayleigh damping
layer above 120 m.  The sudden start (wind, or building motion) rings the
box's acoustic modes (about 25 Pa at 10-20 s, 4 Pa at 40-50 s, 2-4 Pa
at 80-90 s), and the wake takes longer still to settle, so runs last
180 s, statistics are from TSTAT = 60 s, and window_report gives means
over 30-s windows;  the open lateral boundaries and the damping layer let
the ringing out (the flow is along x, so they act the same in both
frames).  With a free-slip ground the wake does not reach the building's
periodic image in 180 s;  with a semi-slip ground (ss, tlm) it does after
about 90-120 s, so only their earlier windows are a clean test.  Restart
files every 60 s (to run longer).  The 2-Hz oscillation of a moving
building and the attempts to remove it:  docs/ib7/README.md.

  fs       free-slip bottom (bbc = 1):  A, B, Bbr
  ss       semi-slip bottom (bbc = 3, sfcmodel = 1), same three
  tlm      semi-slip with the thin-boundary-layer model, same three
  ctl      no building, random theta perturbation:  A vs B
  rst      B with the TLM, restart at 5 s:  identical (both formats)
  np       B with the TLM on 1 (serial), 2 and 4 processors:  identical
  off      ib_init = 7 code with do_ib = .false.:  identical to $BASE

Reported:  max and rms of |A - shifted B| for u, w, p' (p minus its
horizontal mean at each level), and
  - the total force of the building on the air, from the momentum budget
    of the periodic box:  -d/dt of the momentum of the air plus that of
    the building (each u point weighted by the part of its control volume
    outside the building, the rest at the building's velocity;  with a
    semi-slip ground it includes the ground stress):  mean, and the
    oscillation at the grid-crossing frequency U/dx = 2 Hz;
  - p' at probes outside the building, in the building's frame (1.5
    cells upstream of the front face, beside it, above the roof, in the
    wake, far away):  mean and 2-Hz oscillation.
"""
import os, sys, glob
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rt import run, compare, ROOT, RUNS, RUN

SER = os.path.join(ROOT, "build_serial/run/cm1.exe")
MPI = os.path.join(ROOT, "build_mpi/run/cm1.exe")
BASE = os.environ.get("BASE", "")
NPROC = int(os.environ.get("NPROC", "4"))     # processors for the long runs

U, DX = 10.0, 5.0
NX, NY, NZ = 384, 64, 40
XC, YC = -780.0, 0.0                    # building centre
HX, HY, HZ = 25.0, 25.0, 30.0           # half widths, height
X0, Y0 = -NX * DX / 2, -NY * DX / 2     # domain origin (CM1 centres the domain)
TMAX, TAP, TSTAT = 180.0, 0.1, 60.0
# building cells (aligned):  i 31..40, j 27..36, k 0..5
IB1, IB2 = int(round((XC - HX - X0) / DX)), int(round((XC + HX - X0) / DX)) - 1
JB1, JB2 = int(round((YC - HY - Y0) / DX)), int(round((YC + HY - Y0) / DX)) - 1
KB2 = int(round(HZ / DX)) - 1

OUT_OFF = dict(output_rain=0, output_hail=0, output_sws=0, output_svs=0, output_sps=0,
               output_srs=0, output_sgs=0, output_sus=0, output_shs=0, output_km=0, output_kh=0,
               output_qv=0, output_q=0, output_dbz=0, output_uinterp=0, output_vinterp=0,
               output_winterp=0, output_th=0, output_tke=0, output_v=1)
BOX = dict(nx=NX, ny=NY, nz=NZ, dx=DX, dy=DX, dz=DX, dtl=0.1, timax=TMAX, tapfrq=TAP,
           rstfrq=60.0, statfrq=10.0, adapt_dt=0, imoist=0, iinit=0, irandp=0, isnd=1, iwnd=6,
           testcase=0, wbc=1, ebc=1, sbc=2, nbc=2, irbc=2, bbc=1, tbc=1, sfcmodel=0, isfcflx=0,
           cm1setup=1, irdamp=1, zd=120.0, rdalpha=0.2, hrdamp=0, icor=0, lspgrad=0,
           psolver=2, imove=0, umove=0.0, vmove=0.0, do_ib=True, ib_init=7, top_cd=0.4,
           side_cd=0.4, output_format=2, **OUT_OFF)
SS = dict(bbc=3, sfcmodel=1, initsfc=1, xland0=1.0, lu0=7, output_sfcparams=1)
TLM = dict(dotlm=True, nktlm=20, kcm1tlm=1, tlm_bbc=3, tlm_nu=2, tlm_kref=0, tlm_output=1)
TLM_OFF = dict(TLM, dotlm=False)
MOVE = dict(imove=1, umove=U)


def namelist():
    p = os.path.join(RUNS, "namelist.ib7")
    os.makedirs(RUNS, exist_ok=True)
    text = open(os.path.join(RUN, "namelist.input")).read()
    text += "\n &tlm_params\n" + "".join(" %s = %s,\n" % (k, (".false." if v is False else v))
                                         for k, v in TLM_OFF.items()) + " /\n"
    text += "\n &building_params\n ib_buildings_file = 'buildings.dat',\n ib_smooth = 2,\n" \
            " ib_max_radius = 0.0,\n ib_ramp_width = 100.0,\n /\n"
    write_if_changed(p, text)
    return p


def write_if_changed(p, text):
    # (suites run in parallel share these files)
    if not os.path.exists(p) or open(p).read() != text:
        open(p, "w").write(text)


def bfile():
    p = os.path.join(RUNS, "buildings.dat")
    write_if_changed(p, "# id xc yc zbase hx hy hz\n 1 %.1f %.1f 0.0 %.1f %.1f %.1f\n" % (XC, YC, HX, HY, HZ))
    return p


def go(name, s, exe=None, np_=None, restart_from=None):
    np_ = NPROC if np_ is None else np_
    exe = exe or (MPI if np_ > 1 else SER)
    if np_ > 1:
        os.environ["OMPI_MCA_rmaps_base_oversubscribe"] = "1"
    return run(name, exe, s, np=np_, namelist=namelist(), files=[bfile()], restart_from=restart_from, timeout=6 * 3600)


def nc(name, t):
    import netCDF4
    n = int(round(t / TAP)) + 1
    return netCDF4.Dataset(os.path.join(RUNS, name, "cm1out_t%06d.nc" % n))


def fields(name, t, moving):
    d = nc(name, t)
    u = np.asarray(d["u"][0], "f8")[:, :, :NX]
    w = np.asarray(d["w"][0], "f8")
    p = np.asarray(d["prs"][0], "f8")
    if moving:
        u = u + U
    return u, w, p


def shiftx(a, s):
    """shift a field (last axis x, periodic) by s cells (float:  linear interpolation)"""
    i0 = int(np.floor(s))
    f = s - i0
    a0 = np.roll(a, i0, axis=-1)
    return a0 if f == 0 else (1 - f) * a0 + f * np.roll(a, i0 + 1, axis=-1)


def ovl(a1, a2, b1, b2):
    return np.clip(np.minimum(a2, b2) - np.maximum(a1, b1), 0, None) / (a2 - a1)


def solid_u(t, moving):
    """part of each u point's control volume inside the building (nz, ny, nx)"""
    xc = XC - (U * t if moving else 0.0)
    L = NX * DX
    xc = X0 + (xc - X0) % L
    xu = X0 + np.arange(NX) * DX                     # u points (faces)
    fx = sum(ovl(xu - DX / 2, xu + DX / 2, xc + s - HX, xc + s + HX) for s in (-L, 0.0, L))
    yh = Y0 + (np.arange(NY) + 0.5) * DX
    fy = ovl(yh - DX / 2, yh + DX / 2, YC - HY, YC + HY)
    zh = (np.arange(NZ) + 0.5) * DX
    fz = ovl(zh - DX / 2, zh + DX / 2, 0.0, HZ)
    return fz[:, None, None] * fy[None, :, None] * fx[None, None, :]


def force(name, moving):
    """force of the building on the air (per unit density):  -d/dt of the
    momentum of the air and the building (see the docstring)"""
    n = len(glob.glob(os.path.join(RUNS, name, "cm1out_t*.nc")))
    ub = -U if moving else 0.0
    P = []
    for m in range(n):
        u = np.asarray(nc(name, m * TAP)["u"][0], "f8")[:, :, :NX]
        f = solid_u(m * TAP, moving)
        P.append(((1 - f) * u + f * ub).sum() * DX ** 3)
    P = np.array(P)
    t = (np.arange(len(P) - 1) + 0.5) * TAP
    return t, -(P[1:] - P[:-1]) / TAP


# probes (k, j, i) relative to the aligned building
JM = (JB1 + JB2) // 2
IM = (IB1 + IB2) // 2
PROBES = dict(front=(3, JM, IB1 - 2), side=(3, JB1 - 2, IM), roof=(KB2 + 2, JM, IM),
              wake=(3, JM, IB2 + 6), far=(25, NY // 8, (IB1 + NX // 2) % NX))


def probes(name, moving):
    n = len(glob.glob(os.path.join(RUNS, name, "cm1out_t*.nc")))
    ts = np.arange(n) * TAP
    out = {k: [] for k in PROBES}
    for t in ts:
        p = np.asarray(nc(name, t)["prs"][0], "f8")
        if moving:
            p = shiftx(p, U * t / DX)
        p = p - p.mean(axis=(1, 2), keepdims=True)
        for k, (kk, jj, ii) in PROBES.items():
            out[k].append(p[kk, jj, ii])
    return ts, {k: np.array(v) for k, v in out.items()}


def osc(t, f, f0=U / DX, t0=TSTAT):
    """amplitude of the f0 (2 Hz) oscillation after t0 (fit of sin, cos)"""
    m = t >= t0
    tt, ff = t[m], f[m] - f[m].mean()
    A = np.c_[np.sin(2 * np.pi * f0 * tt), np.cos(2 * np.pi * f0 * tt)]
    c = np.linalg.lstsq(A, ff, rcond=None)[0]
    return float(np.hypot(*c))


def galilean(a, b, times=(5.0, 30.0, 60.0, 120.0, 180.0)):
    for t in times:
        ua, wa, pa = fields(a, t, False)
        ub, wb, pb = fields(b, t, True)
        s = U * t / DX
        ub, wb, pb = shiftx(ub, s), shiftx(wb, s), shiftx(pb, s)
        pa = pa - pa.mean(axis=(1, 2), keepdims=True); pb = pb - pb.mean(axis=(1, 2), keepdims=True)
        # outside the building (and one cell around it)
        out = np.ones((wa.shape[0],) + pa.shape[1:], bool)
        out[:KB2 + 3, JB1 - 1:JB2 + 2, IB1 - 1:IB2 + 2] = False
        def m(x, y):
            o = out[:x.shape[0]]
            d = (x - y)[o]
            return np.abs(d).max(), np.sqrt((d ** 2).mean())
        du, dw, dp = m(ua, ub), m(wa, wb), m(pa, pb)
        print("  t=%4.0f s  |A-B|  u: max %.3f rms %.4f m/s   w: max %.3f rms %.4f m/s   p': max %6.2f rms %.3f Pa"
              "   (signal: max|u-U| %.2f, max|w| %.2f, max|p'| %.1f)" %
              (t, du[0], du[1], dw[0], dw[1], dp[0], dp[1], np.abs(ua - U)[out[:ua.shape[0]]].max(),
               np.abs(wa)[out].max(), np.abs(pa)[out[:pa.shape[0]]].max()))


def drag_report(runs):
    for name, moving in runs:
        t, f = force(name, moving)
        m = t >= TSTAT
        print("  %-16s building force (t >= %.0f s):  mean %8.0f   2-Hz oscillation %7.0f  (m^4/s^2)" %
              (name, TSTAT, f[m].mean(), osc(t, f)))
        t, d = probes(name, moving)
        m = t >= TSTAT
        print("  %-16s p' probes (Pa), mean / 2-Hz osc:  " % "" +
              "   ".join("%s %6.1f / %5.2f" % (k, v[m].mean(), osc(t, v)) for k, v in d.items()))


def trio(tag, s):
    go("ib7_%s_A" % tag, s)
    go("ib7_%s_B" % tag, dict(s, **MOVE))
    go("ib7_%s_Bbr" % tag, dict(s, ib_smooth=1, **MOVE))
    print("  -- stationary (A) vs moving (B), cut cells:")
    galilean("ib7_%s_A" % tag, "ib7_%s_B" % tag)
    print("  -- stationary (A) vs moving (Bbr), volume penalization:")
    galilean("ib7_%s_A" % tag, "ib7_%s_Bbr" % tag)
    drag_report([("ib7_%s_A" % tag, False), ("ib7_%s_B" % tag, True), ("ib7_%s_Bbr" % tag, True)])
    diff_report(tag)
    window_report(tag)


def window_report(tag, w=30.0):
    """probe means, moving minus stationary, and the noise (std of A), per window"""
    tA, dA = probes("ib7_%s_A" % tag, False)
    D = {b: probes("ib7_%s_%s" % (tag, b), True)[1] for b in ("B", "Bbr")}
    print("  probe p' per %.0f-s window (Pa):  A mean (std)  |  B - A  |  Bbr - A" % w)
    for a in np.arange(0.0, TMAX - 1e-6, w):
        m = (tA >= a) & (tA < a + w)
        print("    %3.0f-%3.0f s  " % (a, a + w) + "   ".join(
            "%s %5.1f (%4.1f) | %+5.1f | %+5.1f" % (k, dA[k][m].mean(), dA[k][m].std(),
                                                    (D["B"][k] - dA[k])[m].mean(), (D["Bbr"][k] - dA[k])[m].mean())
            for k in dA))


def diff_report(tag):
    """moving minus stationary:  probes and force"""
    tA, dA = probes("ib7_%s_A" % tag, False)
    tf, fA = force("ib7_%s_A" % tag, False)
    for b in ("B", "Bbr"):
        t, d = probes("ib7_%s_%s" % (tag, b), True)
        _, f = force("ib7_%s_%s" % (tag, b), True)
        m = t >= TSTAT
        print("  %-4s - A   p' probes (Pa), mean / 2-Hz:  " % b +
              "   ".join("%s %5.1f / %5.2f" % (k, (d[k] - dA[k])[m].mean(), osc(t, d[k] - dA[k])) for k in d))
        mf = tf >= TSTAT
        print("              force:  mean %+.1f%% of A's   2-Hz %7.0f  (m^4/s^2)" %
              (100 * (f - fA)[mf].mean() / fA[mf].mean(), osc(tf, f - fA)))


def t_fs():
    trio("fs", BOX)


def t_ss():
    trio("ss", dict(BOX, **SS))


def t_tlm():
    trio("tlm", dict(BOX, **dict(SS, **TLM)))
    # the TLM under the building follows the ground
    for name, mv in (("ib7_tlm_A", False), ("ib7_tlm_B", True)):
        d = nc(name, TMAX)
        ut = np.asarray(d["utlm"][0], "f8")[:20, :, :NX] + (U if mv else 0.0)
        x0 = XC - (U * TMAX if mv else 0.0)
        i = int(((x0 - X0) % (NX * DX)) / DX) % NX
        j = int((YC - Y0) / DX)
        print("  %s:  ground-relative TLM wind under the building centre:  max |u| = %.2e m/s" %
              (name, np.abs(ut[:, j, i]).max()))


def t_ctl():
    s = dict(BOX, do_ib=False, irandp=1, timax=20.0, rstfrq=-1.0)
    go("ib7_ctl_A", s)
    go("ib7_ctl_B", dict(s, **MOVE))
    print("  -- no building, random theta perturbation (frame dependence of CM1 itself):")
    galilean("ib7_ctl_A", "ib7_ctl_B", times=(2.0, 5.0, 10.0, 20.0))


def t_rst():
    s = dict(BOX, **dict(SS, **dict(TLM, **MOVE)), timax=10.0, tapfrq=5.0, rstfrq=5.0)
    for fmt in (1, 2):
        go("ib7_full%d" % fmt, dict(s, restart_format=fmt))
        go("ib7_rst%d" % fmt, dict(s, restart_format=fmt, irst=1, rstnum=1,
                                   restart_reset_frqtim=False), restart_from="ib7_full%d" % fmt)
        w = compare("ib7_full%d" % fmt, "ib7_rst%d" % fmt, "cm1out_t000003.nc")
        print("  restart (restart_format=%d):  %s" % (fmt, "IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))


def t_np():
    s = dict(BOX, **dict(SS, **dict(TLM, **MOVE)), timax=10.0, tapfrq=5.0, rstfrq=-1.0)
    go("ib7_np1", s, np_=1)
    for n in (2, 4):
        go("ib7_np%d" % n, s, np_=n)
        w = compare("ib7_np1", "ib7_np%d" % n, "cm1out_t000003.nc")
        print("  serial vs %d processors:  %s" % (n, "IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))


def t_off():
    s = dict(output_format=2, timax=900.0, tapfrq=450.0)
    run("ib7_off", SER, s, namelist=namelist())
    run("ib7_off_base", os.path.join(BASE, "cm1_serial.exe"), s)
    for f in ("cm1out_t000001.nc", "cm1out_t000003.nc"):
        w = compare("ib7_off", "ib7_off_base", f)
        print("  do_ib off vs base:  %s" % ("IDENTICAL" if w == 0.0 else "DIFFERENT (%g)" % w))


tests = dict(off=t_off, ctl=t_ctl, fs=t_fs, ss=t_ss, tlm=t_tlm, rst=t_rst, np=t_np)

if __name__ == "__main__":
    names = sys.argv[1:] or ["all"]
    if names == ["all"]:
        names = list(tests)
    for n in names:
        print("==== " + n, flush=True)
        tests[n]()
