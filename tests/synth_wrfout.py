"""
Synthetic wrfout files for the terrain tests (ext_read = 1, ext_type = 'wrf').

A Lambert conformal grid centred at (ctrlat, ctrlon), terrain HGT(x, y),
and an environment that is a function of height above sea level only
(theta, qv, u, v), on WRF-like terrain-following levels
    Z = h + eta*(ztop - h).
Pressure is hydrostatic (integrated from p_sfc at z = 0 MSL on a fine
grid, with virtual temperature), so the external data are in balance.
An optional warm bubble is added to theta at the first time.

Only the fields CM1's WRF reader uses are written (PH, PHB, P, PB, T,
QVAPOR, U, V, W, HGT, TSK, XLAND, XLAT, XLONG, Times), plus LU_INDEX.
Staggered fields are built so that their averages to mass points are the
mass-point values (PH, PHB on w levels; U, V uniform in the stagger).

    from synth_wrfout import Grid, write
"""
import numpy as np
import netCDF4

RD, CP, RV, G = 287.04, 1005.7, 461.5, 9.81   # CM1 defaults (constants.F)
P00 = 1.0e5
REPS = RV / RD
RAD = 6370000.0


class Grid:
    """Lambert conformal grid (true latitude = ctrlat), centre at a mass point
    or between mass points (the CM1 domain centre is at (ctrlat, ctrlon))."""

    def __init__(self, nx, ny, dx, ctrlat=40.0, ctrlon=-105.0):
        self.nx, self.ny, self.dx = nx, ny, dx
        self.ctrlat, self.ctrlon = ctrlat, ctrlon
        d2r = np.pi / 180.0
        self.n = np.sin(ctrlat * d2r)
        self.f = np.cos(ctrlat * d2r) * np.tan(np.pi / 4 + ctrlat * d2r / 2) ** self.n / self.n
        xc, yc = self.fwd(ctrlat, ctrlon)
        # mass points:  x relative to the centre
        self.x = (np.arange(nx) - 0.5 * (nx - 1)) * dx
        self.y = (np.arange(ny) - 0.5 * (ny - 1)) * dx
        self.lat1, self.lon1 = self.inv(xc + self.x[0], yc + self.y[0])

    def fwd(self, lat, lon):
        d2r = np.pi / 180.0
        rho = RAD * self.f / np.tan(np.pi / 4 + lat * d2r / 2) ** self.n
        dl = (lon - self.ctrlon) * d2r
        return rho * np.sin(self.n * dl), -rho * np.cos(self.n * dl)

    def inv(self, x, y):
        rho = np.hypot(x, y) * np.sign(self.n)
        lat = 2 * np.arctan((RAD * self.f / rho) ** (1 / self.n)) - np.pi / 2
        lon = np.arctan2(x, -y) / self.n
        return np.degrees(lat), self.ctrlon + np.degrees(lon)

    def mesh(self):
        return np.meshgrid(self.x, self.y)          # (ny, nx)


def hydro(zs, th, qv, psfc):
    """pressure on the fine heights zs (from psfc at zs[0]):  dpi/dz = -g/(cp thv)"""
    thv = th * (1 + REPS * qv) / (1 + qv)
    pi = np.empty_like(zs)
    pi[0] = (psfc / P00) ** (RD / CP)
    for k in range(1, len(zs)):
        pi[k] = pi[k - 1] - G * (zs[k] - zs[k - 1]) / (CP * 0.5 * (thv[k] + thv[k - 1]))
    return P00 * pi ** (CP / RD)


def write(path, grid, hgt, env, times, nz=100, ztop=22000.0, bubble=None, psfc=1.0e5,
          tsk=None, w=None, moist=None, tsk_off=0.0):
    """
    hgt(ny, nx):  terrain (m MSL)
    env(z):  returns theta, qv, u, v at heights z (m MSL, any shape)
    times:  list of 'YYYY-MM-DD_HH:MM:SS'
    bubble(X, Y, Z):  theta perturbation (K) at the first time (X, Y relative
                      to the centre, Z above the ground)
    w(X, Y, Z, n):  optional vertical velocity (m/s) at time n
    moist(X, Y, Z, th, qv, p):  optional, returns theta, qv (at all times;
                      Z m MSL, p Pa) in place of env's
    tsk_off:  skin temperature minus the air temperature at the ground (K;
                      when tsk is None)
    """
    ny, nx = hgt.shape
    eta_w = np.linspace(0.0, 1.0, nz + 1)
    Zw = hgt[None] + eta_w[:, None, None] * (ztop - hgt[None])        # (nz+1, ny, nx)
    Zm = 0.5 * (Zw[1:] + Zw[:-1])
    zf = np.arange(0.0, ztop + 2001.0, 5.0)
    thf, qvf, _, _ = env(zf)
    pf = hydro(zf, thf, qvf, psfc)
    lnp = np.interp(Zm, zf, np.log(pf))
    X, Y = grid.mesh()

    nc = netCDF4.Dataset(path, "w", format="NETCDF4")
    nt = len(times)
    nc.createDimension("Time", None)
    nc.createDimension("DateStrLen", 19)
    nc.createDimension("west_east", nx)
    nc.createDimension("south_north", ny)
    nc.createDimension("bottom_top", nz)
    nc.createDimension("bottom_top_stag", nz + 1)
    nc.createDimension("west_east_stag", nx + 1)
    nc.createDimension("south_north_stag", ny + 1)
    for k, v in dict(MAP_PROJ=1, TRUELAT1=grid.ctrlat, TRUELAT2=grid.ctrlat, STAND_LON=grid.ctrlon,
                     DX=grid.dx, DY=grid.dx, CEN_LAT=grid.ctrlat, CEN_LON=grid.ctrlon,
                     MMINLU="USGS").items():
        nc.setncattr(k, np.float32(v) if isinstance(v, float) else v)
    T = nc.createVariable("Times", "S1", ("Time", "DateStrLen"))

    def var(name, dims):
        return nc.createVariable(name, "f4", ("Time",) + dims)

    s3 = ("bottom_top", "south_north", "west_east")
    v_ph, v_phb = var("PH", ("bottom_top_stag", "south_north", "west_east")), var("PHB", ("bottom_top_stag", "south_north", "west_east"))
    v_w = var("W", ("bottom_top_stag", "south_north", "west_east"))
    v_p, v_pb, v_t, v_qv = var("P", s3), var("PB", s3), var("T", s3), var("QVAPOR", s3)
    v_u = var("U", ("bottom_top", "south_north", "west_east_stag"))
    v_v = var("V", ("bottom_top", "south_north_stag", "west_east"))
    v2 = {n: var(n, ("south_north", "west_east")) for n in ("HGT", "TSK", "XLAND", "XLAT", "XLONG", "LU_INDEX")}

    xc, yc = grid.fwd(grid.ctrlat, grid.ctrlon)
    lat, lon = grid.inv(xc + X, yc + Y)
    th, qv, u, v = env(Zm)
    if moist is not None:
        th, qv = moist(X[None], Y[None], Zm, th, qv, np.exp(lnp))
    for n, t in enumerate(times):
        T[n] = np.frombuffer(t.encode("ascii"), dtype="S1")
        thn = th.copy()
        pn = np.exp(lnp)
        if bubble is not None and n == 0:
            dth = bubble(X[None], Y[None], Zm - hgt[None])
            thn = thn + dth
        v_ph[n] = 0.0
        v_phb[n] = G * Zw
        v_w[n] = 0.0 if w is None else w(X[None], Y[None], Zw - hgt[None], n)
        v_p[n] = 0.0
        v_pb[n] = pn
        v_t[n] = thn - 300.0
        v_qv[n] = qv
        # winds uniform in the stagger direction:  face values = the mass-point
        # values of the neighbours (U at i-1/2 from mass i-1 and i)
        uf = np.concatenate([u[:, :, :1], 0.5 * (u[:, :, 1:] + u[:, :, :-1]), u[:, :, -1:]], axis=2)
        vf = np.concatenate([v[:, :1, :], 0.5 * (v[:, 1:, :] + v[:, :-1, :]), v[:, -1:, :]], axis=1)
        v_u[n] = uf
        v_v[n] = vf
        v2["HGT"][n] = hgt
        thsfc, _, _, _ = env(hgt)
        v2["TSK"][n] = (thsfc * (np.exp(np.interp(hgt, zf, np.log(pf))) / P00) ** (RD / CP) + tsk_off
                        if tsk is None else tsk)
        v2["XLAND"][n] = 1.0
        v2["XLAT"][n] = lat
        v2["XLONG"][n] = lon
        v2["LU_INDEX"][n] = 7.0
    nc.close()


def stable_env(theta0=288.0, nbv=0.01, u0=0.0, v0=0.0, qv=0.0):
    """constant N (dry), uniform wind"""
    def env(z):
        z = np.asarray(z, dtype=float)
        th = theta0 * np.exp(nbv ** 2 * z / G)
        return th, np.full_like(z, qv), np.full_like(z, u0), np.full_like(z, v0)
    return env


def wk_env(du=0.0, dv=0.0):
    """Weisman-Klemp (1982) sounding (as CM1 isnd = 5:  qv <= 14 g/kg) with
    the CM1 iwnd = 2 quarter-circle hodograph, shifted by (du, dv);  heights
    are m MSL (the ground at 0)"""
    zf = np.arange(0.0, 30001.0, 5.0)
    zt, tht, ttr, ths = 12000.0, 343.0, 213.0, 300.0
    th = np.where(zf < zt, ths + (tht - ths) * (np.minimum(zf, zt) / zt) ** 1.25,
                  tht * np.exp(G / (ttr * CP) * (zf - zt)))
    rh = np.where(zf < zt, 1.0 - 0.75 * (np.minimum(zf, zt) / zt) ** 1.25, 0.25)
    qv = np.zeros_like(zf)
    for _ in range(20):                     # pressure and qv together
        p = hydro(zf, th, qv, P00)
        t = th * (p / P00) ** (RD / CP)
        es = 611.2 * np.exp(17.67 * (t - 273.15) / (t - 29.65))
        qv = np.minimum(0.014, rh * (RD / RV) * es / (p - es))
    a = np.minimum(zf, 2000.0) / 2000.0 * np.pi / 2
    u = np.where(zf <= 2000.0, 7.0 - 7.0 * np.cos(a),
                 np.where(zf <= 6000.0, 7.0 + (zf - 2000.0) * 24.0 / 4000.0, 31.0)) + du
    v = np.where(zf <= 2000.0, 7.0 * np.sin(a), 7.0) + dv

    def env(z):
        z = np.asarray(z, dtype=float)
        return tuple(np.interp(z, zf, f) for f in (th, qv, u, v))
    return env


def write_sounding(path, env, zdat=0.0, psfc=1.0e5, ztop=22000.0, dz=50.0):
    """CM1 input_sounding (isnd = 7) of the same environment, heights above
    zdat (m MSL;  psfc is the pressure at z = 0 MSL, as in write)"""
    zf = np.arange(0.0, zdat + ztop + 2001.0, 5.0)
    thf, qvf, _, _ = env(zf)
    pd = np.exp(np.interp(zdat, zf, np.log(hydro(zf, thf, qvf, psfc))))
    z = np.arange(dz, ztop + 1, dz)
    th, qv, u, v = env(z + zdat)
    th0, qv0, _, _ = env(np.array([zdat]))
    with open(path, "w") as f:
        f.write("%14.6f %14.6f %14.6f\n" % (pd / 100.0, th0[0], 1000 * qv0[0]))
        for row in zip(z, th, 1000 * qv, u, v):
            f.write("%14.4f %14.6f %14.6f %14.6f %14.6f\n" % row)
