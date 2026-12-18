#!/usr/bin/env python3
"""
Download a 1 arc-second (~30 m) digital elevation model for CM1's
ext_terrain = 2 (README.extdata) and write it as one netCDF file:

    lat(lat), lon(lon)             degrees (ascending, cell centres)
    elevation(lat, lon)            m above mean sea level (int16)

The tiles are the AWS Terrain Tiles ("skadi" format:  SRTM 1 arc-second
in the United States, other sources elsewhere), 1 x 1 degree, no login:

    https://elevation-tiles-prod.s3.amazonaws.com/skadi/N39/N39W106.hgt.gz

Tiles are kept in --cache, so a later run over the same area downloads
nothing.  A missing tile (open ocean) is sea level.

The area is either given (--box) or worked out from CM1's namelist
(--namelist):  the domain (nx*dx by ny*dy about ctrlat, ctrlon), for a
moving domain extended as CM1 extends its read window (extdata.F,
set_window:  the distance moved at umove, vmove over timax, and
ext_margin on every side), plus --pad km.  CM1 checks at start-up that
the file covers the read window and prints the latitudes and longitudes
it needs if not.

Needs numpy and netCDF4.  Examples:

    python3 dem_download.py --namelist namelist.input --out dem.nc
    python3 dem_download.py --box 38.5 41.0 -106.5 -103.5 --out dem.nc
"""

import argparse
import gzip
import math
import os
import re
import sys
import time
import urllib.error
import urllib.request

import numpy as np
import netCDF4

BASE = 'https://elevation-tiles-prod.s3.amazonaws.com/skadi'
N1 = 3601          # points per tile side (1 arc-second, edges shared)
R_EARTH = 6370000.0


def tile_name(lat, lon):
    ns = 'N' if lat >= 0 else 'S'
    ew = 'E' if lon >= 0 else 'W'
    return '%s%02d%s%03d' % (ns, abs(lat), ew, abs(lon))


def get_tile(lat, lon, cache):
    """3601 x 3601 int16, rows north to south, or None (no tile: sea)."""
    name = tile_name(lat, lon)
    path = os.path.join(cache, name + '.hgt.gz')
    nofile = os.path.join(cache, name + '.none')
    if os.path.exists(nofile):
        return None
    if not os.path.exists(path):
        url = '%s/%s/%s.hgt.gz' % (BASE, name[:3], name)
        req = urllib.request.Request(url, headers={'User-Agent': 'cm1-tools'})
        for attempt in range(4):
            try:
                with urllib.request.urlopen(req, timeout=120) as r:
                    data = r.read()
                break
            except urllib.error.HTTPError as e:
                if e.code in (403, 404):
                    open(nofile, 'w').close()
                    print('  %s:  no tile (sea level)' % name)
                    return None
                if attempt == 3:
                    raise
            except (urllib.error.URLError, TimeoutError):
                if attempt == 3:
                    raise
            time.sleep(5 * (attempt + 1))
        tmp = path + '.part'
        with open(tmp, 'wb') as f:
            f.write(data)
        os.replace(tmp, path)
        print('  %s:  %.1f MB' % (name, len(data) / 1e6))
    with gzip.open(path, 'rb') as f:
        a = np.frombuffer(f.read(), dtype='>i2')
    if a.size != N1 * N1:
        sys.exit('%s:  unexpected size %d (expected %d)' % (path, a.size, N1 * N1))
    return a.reshape(N1, N1)


def read_namelist(path):
    """The few CM1 namelist values needed (name = value, any group)."""
    txt = open(path).read()
    txt = re.sub(r'!.*', '', txt)
    want = ['nx', 'ny', 'dx', 'dy', 'ctrlat', 'ctrlon', 'imove', 'umove',
            'vmove', 'timax', 'ext_margin', 'automove']
    v = {}
    for name in want:
        m = re.search(r'(?im)^\s*' + name + r'\s*=\s*([-+0-9.eEdD]+)', txt)
        if m:
            v[name] = float(m.group(1).replace('d', 'e').replace('D', 'e'))
    for name in ['nx', 'ny', 'dx', 'dy', 'ctrlat', 'ctrlon']:
        if name not in v:
            sys.exit('%s:  %s not found' % (path, name))
    return v


def box_from_namelist(v, pad_km):
    """lat/lon box of the read window (extdata.F set_window) plus pad."""
    hx = 0.5 * v['nx'] * v['dx']
    hy = 0.5 * v['ny'] * v['dy']
    margin = max(0.0, v.get('ext_margin', 0.0))
    w = e = s = n = margin + 1000.0 * pad_km
    if v.get('imove', 0) == 1 and v.get('automove', 0) == 0:
        tr = v.get('timax', 0.0)
        um = v.get('umove', 0.0)
        vm = v.get('vmove', 0.0)
        w += max(0.0, -um * tr)
        e += max(0.0, um * tr)
        s += max(0.0, -vm * tr)
        n += max(0.0, vm * tr)
    elif v.get('imove', 0) == 1 and margin == 0.0:
        print('note:  automove with ext_margin = 0:  the box covers the starting domain only')
    lat0, lon0 = v['ctrlat'], v['ctrlon']
    dlat = 180.0 / (math.pi * R_EARTH)
    # longitude:  the widest (most poleward) latitude of the box
    latmin = lat0 - (hy + s) * dlat
    latmax = lat0 + (hy + n) * dlat
    cosl = math.cos(math.radians(max(abs(latmin), abs(latmax))))
    lonmin = lon0 - (hx + w) * dlat / cosl
    lonmax = lon0 + (hx + e) * dlat / cosl
    return latmin, latmax, lonmin, lonmax


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument('--namelist', help='CM1 namelist.input (area from the domain)')
    g.add_argument('--box', nargs=4, type=float,
                   metavar=('LATMIN', 'LATMAX', 'LONMIN', 'LONMAX'))
    ap.add_argument('--pad', type=float, default=30.0,
                    help='extra margin on every side, km (with --namelist; default 30)')
    ap.add_argument('--stride', type=int, default=1,
                    help='average blocks of stride x stride points (default 1:  30 m); '
                         'use for large areas when CM1\'s dx is several times larger')
    ap.add_argument('--cache', default='dem_tiles', help='tile directory (default dem_tiles)')
    ap.add_argument('--out', default='dem.nc', help='output file (default dem.nc)')
    a = ap.parse_args()

    if a.namelist:
        latmin, latmax, lonmin, lonmax = box_from_namelist(read_namelist(a.namelist), a.pad)
    else:
        latmin, latmax, lonmin, lonmax = a.box
    if not (latmin < latmax and lonmin < lonmax):
        sys.exit('empty box')
    os.makedirs(a.cache, exist_ok=True)

    # the points of the box on the 1 arc-second grid (integer arc-seconds)
    st = max(1, a.stride)
    j1 = math.floor(latmin * 3600.0)
    j2 = math.ceil(latmax * 3600.0)
    i1 = math.floor(lonmin * 3600.0)
    i2 = math.ceil(lonmax * 3600.0)
    nlat = (j2 - j1 + 1) // st
    nlon = (i2 - i1 + 1) // st
    tiles = [(la, lo) for la in range(math.floor(latmin), math.floor(latmax) + 1)
             for lo in range(math.floor(lonmin), math.floor(lonmax) + 1)]
    print('box:  lat %.4f to %.4f,  lon %.4f to %.4f;  %d tiles;  output %d x %d points (%.1f MB)'
          % (latmin, latmax, lonmin, lonmax, len(tiles), nlon, nlat, 2e-6 * nlon * nlat))

    nc = netCDF4.Dataset(a.out, 'w')
    nc.createDimension('lat', nlat)
    nc.createDimension('lon', nlon)
    vlat = nc.createVariable('lat', 'f8', ('lat',))
    vlon = nc.createVariable('lon', 'f8', ('lon',))
    vel = nc.createVariable('elevation', 'i2', ('lat', 'lon'), zlib=True, complevel=1,
                            chunksizes=(min(nlat, 512), min(nlon, 512)))
    vlat.units = 'degrees_north'
    vlon.units = 'degrees_east'
    vel.units = 'm'
    vel.long_name = 'elevation above mean sea level'
    # cell centres of the stride blocks
    off = 0.5 * (st - 1)
    vlat[:] = (j1 + off + st * np.arange(nlat)) / 3600.0
    vlon[:] = (i1 + off + st * np.arange(nlon)) / 3600.0
    nc.source = 'AWS Terrain Tiles (skadi), ' + BASE
    nc.stride = st

    # one band of tiles (1 degree of latitude) at a time;  a row is taken
    # from the tile that holds its latitude (the tiles share their edges)
    mem = {}

    def tile(la, lo):
        if (la, lo) not in mem:
            mem[(la, lo)] = get_tile(la, lo, a.cache)
        return mem[(la, lo)]

    for la in range(math.floor(latmin), math.floor(latmax) + 1):
        r0 = max(0, -(-(la * 3600 - j1) // st))
        r1 = min(nlat, -(-((la + 1) * 3600 - j1) // st))
        if r1 <= r0:
            continue
        rows = (r1 - r0) * st
        band = np.zeros((rows, nlon * st), dtype=np.int16)
        jj0 = j1 + r0 * st                       # arc-second of the first row
        for lo in range(math.floor(lonmin), math.floor(lonmax) + 1):
            c0 = max(0, lo * 3600 - i1)
            c1 = min(nlon * st, (lo + 1) * 3600 - i1)
            if c1 <= c0:
                continue
            for r in range(rows):
                js = jj0 + r
                lt = js // 3600                  # tile (latitude) of this row
                t = tile(lt, lo)
                if t is None:
                    continue
                band[r, c0:c1] = t[(lt + 1) * 3600 - js, (i1 + c0) - lo * 3600:(i1 + c1) - lo * 3600]
        for k in [k for k in mem if k[0] < la]:
            del mem[k]
        # voids (-32768) are kept:  CM1 takes them as sea level
        if st > 1:
            b = band.reshape(r1 - r0, st, nlon, st).astype(np.float32)
            b[b < -1000] = 0.0
            band_out = np.rint(b.mean(axis=(1, 3))).astype(np.int16)
        else:
            band_out = band
        vel[r0:r1, :] = band_out
        print('  rows %d-%d of %d written' % (r0 + 1, r1, nlat))
    nc.close()
    print('wrote %s' % a.out)


if __name__ == '__main__':
    main()
