"""
Test helper:  write a WRF-like wrfout file from HRRR native-level GRIB2
files (a subregion), to test CM1's ext_type='wrf' reader against its
ext_type='hrrr' reader on the same data.

    python3 hrrr2wrfout.py out.nc i1 i2 j1 j2 file1.grib2 [file2.grib2 ...]

(i1..i2, j1..j2: 1-based HRRR grid indices of the subregion.)  Staggered
fields (PH/PHB on w levels, U, V on faces, W on w levels) are built so that
their averages to mass points equal the HRRR values exactly, which is what
CM1's WRF reader does with them.  Needs eccodes (python) and netCDF4.
"""
import sys
import numpy as np
import eccodes as ec
import netCDF4

RD, CP, RV, G = 287.04, 1005.7, 461.5, 9.81   # CM1 defaults (constants.F)
P00 = 1.0e5

HYB = {(0, 3, 0): 'p', (0, 3, 5): 'z', (0, 0, 0): 't', (0, 1, 0): 'q', (0, 2, 2): 'u',
       (0, 2, 3): 'v', (0, 2, 8): 'omega', (0, 1, 22): 'QCLOUD', (0, 1, 24): 'QRAIN',
       (0, 1, 82): 'QICE', (0, 1, 25): 'QSNOW', (0, 1, 32): 'QGRAUP', (0, 6, 29): 'QNICE',
       (0, 1, 100): 'QNRAIN', (0, 6, 28): 'QNCLOUD'}


def read(fname, sl):
    h, s, soil = {}, {}, {}
    lat = lon = None
    with open(fname, 'rb') as f:
        while True:
            m = ec.codes_grib_new_from_file(f)
            if m is None:
                break
            key = (ec.codes_get(m, 'discipline'), ec.codes_get(m, 'parameterCategory'),
                   ec.codes_get(m, 'parameterNumber'))
            tl = ec.codes_get(m, 'typeOfLevel')
            nx, ny = ec.codes_get(m, 'Nx'), ec.codes_get(m, 'Ny')
            get = lambda: ec.codes_get_values(m).reshape(ny, nx)[sl]
            if lat is None:
                lat = ec.codes_get_array(m, 'latitudes').reshape(ny, nx)[sl]
                lon = ec.codes_get_array(m, 'longitudes').reshape(ny, nx)[sl]
                vd, vt = ec.codes_get(m, 'validityDate'), ec.codes_get(m, 'validityTime')
            if tl == 'hybrid' and key in HYB:
                h.setdefault(HYB[key], {})[ec.codes_get(m, 'level')] = get()
            elif tl == 'surface':
                nm = {(0, 3, 5): 'HGT', (0, 0, 0): 'TSK', (2, 0, 0): 'LAND', (2, 0, 1): 'ZNT',
                      (2, 0, 198): 'LU_INDEX', (0, 0, 11): 'HFX', (0, 0, 10): 'LH',
                      (0, 3, 0): 'PSFC'}.get(key)
                if nm:
                    s[nm] = get()
            elif tl == 'heightAboveGround' and ec.codes_get(m, 'level') == 2 and key in ((0, 0, 0), (0, 1, 0)):
                if key == (0, 0, 0):
                    s['T2'] = get()
                else:
                    q = np.maximum(get(), 0.0)
                    s['Q2'] = q / (1.0 - q)
            elif tl == 'depthBelowLand' and key == (2, 0, 194):
                s['MAVAIL'] = 0.01 * get()
            elif tl == 'depthBelowLandLayer' and key in ((2, 0, 2), (2, 0, 192)):
                d = ec.codes_get(m, 'scaledValueOfFirstFixedSurface') * 10.0 ** (-ec.codes_get(m, 'scaleFactorOfFirstFixedSurface'))
                soil.setdefault('TSLB' if key == (2, 0, 2) else 'SMOIS', {})[d] = get()
            ec.codes_release(m)
    for k in h:
        h[k] = np.array([h[k][l] for l in sorted(h[k])])     # (nz, ny, nx)
    tstr = '%04d-%02d-%02d_%02d:%02d:00' % (vd // 10000, vd // 100 % 100, vd % 100, vt // 100, vt % 100)
    return h, s, soil, lat, lon, tstr


def stag_from_mass(a, axis, first):
    """values b on faces (n+1) with 0.5*(b[i]+b[i+1]) == a[i]"""
    a = np.moveaxis(a.astype(np.float64), axis, 0)
    b = np.empty((a.shape[0] + 1,) + a.shape[1:])
    b[0] = first if first is not None else a[0]
    for i in range(a.shape[0]):
        b[i + 1] = 2.0 * a[i] - b[i]
    return np.moveaxis(b, 0, axis)


def main():
    out = sys.argv[1]
    i1, i2, j1, j2 = [int(x) for x in sys.argv[2:6]]
    files = sys.argv[6:]
    sl = (slice(j1 - 1, j2), slice(i1 - 1, i2))
    ny, nx = j2 - j1 + 1, i2 - i1 + 1
    d = netCDF4.Dataset(out, 'w', format='NETCDF4')
    for nm, n in (('Time', None), ('DateStrLen', 19), ('west_east', nx), ('south_north', ny),
                  ('west_east_stag', nx + 1), ('south_north_stag', ny + 1)):
        d.createDimension(nm, n)
    for it, f in enumerate(files):
        h, s, soil, lat, lon, tstr = read(f, sl)
        nz = h['p'].shape[0]
        if it == 0:
            d.createDimension('bottom_top', nz)
            d.createDimension('bottom_top_stag', nz + 1)
            d.setncatts(dict(MAP_PROJ=1, TRUELAT1=38.5, TRUELAT2=38.5, STAND_LON=-97.5,
                             DX=3000.0, DY=3000.0, MMINLU='MODIFIED_IGBP_MODIS_NOAH'))
            V = lambda nm, dims, dt='f4': d.createVariable(nm, dt, dims)
            V('Times', ('Time', 'DateStrLen'), 'S1')
            for nm in ('XLAT', 'XLONG', 'HGT', 'TSK', 'XLAND', 'LU_INDEX', 'ZNT', 'MAVAIL') + tuple(
                    k for k in ('HFX', 'LH', 'PSFC', 'T2', 'Q2') if k in s):
                V(nm, ('Time', 'south_north', 'west_east'))
            for nm in ('P', 'PB', 'T', 'QVAPOR') + tuple(k for k in HYB.values() if k.startswith('Q')):
                V(nm, ('Time', 'bottom_top', 'south_north', 'west_east'))
            for nm in ('PH', 'PHB', 'W'):
                V(nm, ('Time', 'bottom_top_stag', 'south_north', 'west_east'))
            V('U', ('Time', 'bottom_top', 'south_north', 'west_east_stag'))
            V('V', ('Time', 'bottom_top', 'south_north_stag', 'west_east'))
            if soil:
                ns = len(soil['TSLB'])
                d.createDimension('soil_layers_stag', ns)
                V('ZS', ('Time', 'soil_layers_stag'))
                V('TSLB', ('Time', 'soil_layers_stag', 'south_north', 'west_east'))
                V('SMOIS', ('Time', 'soil_layers_stag', 'south_north', 'west_east'))
        d['Times'][it, :] = np.array(list(tstr), dtype='S1')
        d['XLAT'][it] = lat
        d['XLONG'][it] = np.where(lon > 180, lon - 360, lon)
        for nm in ('HGT', 'TSK', 'LU_INDEX', 'ZNT', 'MAVAIL', 'HFX', 'LH', 'PSFC', 'T2', 'Q2'):
            if nm in s and nm in d.variables:
                d[nm][it] = s[nm]
        if 'LAND' in s:
            d['XLAND'][it] = np.where(s['LAND'] >= 0.5, 1.0, 2.0)
        p, t = h['p'], h['t']
        qv = np.maximum(h['q'], 0.0) / (1.0 - np.maximum(h['q'], 0.0))
        # same conversions as CM1's HRRR reader (extdata.F), done in float32
        p32, t32, qv32 = p.astype(np.float32), t.astype(np.float32), qv.astype(np.float32)
        w = -h['omega'].astype(np.float32) * np.float32(RD) * t32 * (1 + qv32 * np.float32(RV / RD)) / (1 + qv32) / (p32 * np.float32(G))
        th = t32 * (np.float32(P00) / p32) ** np.float32(RD / CP)
        d['P'][it] = np.zeros_like(p)
        d['PB'][it] = p
        d['T'][it] = th - np.float32(300.0)
        d['QVAPOR'][it] = qv
        for k in HYB.values():
            if k.startswith('Q') and k in h:
                d[k][it] = h[k]
        zint = stag_from_mass(h['z'], 0, s['HGT'])
        d['PHB'][it] = G * zint
        d['PH'][it] = np.zeros_like(zint)
        d['W'][it] = stag_from_mass(w, 0, None)
        d['U'][it] = stag_from_mass(h['u'], 2, None)
        d['V'][it] = stag_from_mass(h['v'], 1, None)
        if soil and it == 0:
            dep = sorted(soil['TSLB'])
            d['ZS'][it] = dep
            d['TSLB'][it] = np.array([soil['TSLB'][x] for x in dep])
            d['SMOIS'][it] = np.array([soil['SMOIS'][x] for x in dep])
        print('wrote time', it, tstr, 'nz', nz)
    d.close()


if __name__ == '__main__':
    main()
