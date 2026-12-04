#!/usr/bin/env python3
"""
Download the HRRR fields CM1 needs (ext_read = 1, ext_type = 'hrrr')
from the NOAA HRRR archive on AWS, using the .idx inventories to fetch
only the needed GRIB2 messages (byte ranges), not whole files.

For each forecast hour, one file is written:

    hrrr.YYYYMMDD.tHHz.fFF.grib2

holding, from the native-level file (wrfnat):
    every hybrid level of PRES HGT TMP SPFH UGRD VGRD VVEL TKE
    CLMR CIMIXR RWMR SNMR GRLE NCCICE SPNCR NCONCD
    surface HGT, PRES, TMP (skin), LAND, ICEC, SFCR, MSTAV, VGTYP,
    SHTFL, LHTFL, and 2 m TMP, SPFH (for ext_mavail = 2)
and, from the pressure-level file (wrfprs), soil temperature and soil
moisture at all soil levels (TSOIL, SOILW).

Standard library only.  Example:

    python3 hrrr_download.py --date 20240524 --cycle 18 --fhours 28-33 --outdir .

then list the files in the namelist (ext_files) in time order.
"""

import argparse
import os
import sys
import time
import urllib.request

BASE = 'https://noaa-hrrr-bdp-pds.s3.amazonaws.com'

HYBRID = {'PRES', 'HGT', 'TMP', 'SPFH', 'UGRD', 'VGRD', 'VVEL', 'TKE',
          'CLMR', 'CIMIXR', 'RWMR', 'SNMR', 'GRLE', 'NCCICE', 'SPNCR', 'NCONCD'}
SURFACE = {('HGT', 'surface'), ('PRES', 'surface'), ('TMP', 'surface'),
           ('LAND', 'surface'), ('ICEC', 'surface'), ('SFCR', 'surface'),
           ('MSTAV', '0 m underground'), ('VGTYP', 'surface'),
           ('SHTFL', 'surface'), ('LHTFL', 'surface'),
           ('TMP', '2 m above ground'), ('SPFH', '2 m above ground')}
SOIL = {'TSOIL', 'SOILW'}


def fetch(url, rng=None, tries=5):
    for n in range(tries):
        try:
            req = urllib.request.Request(url, headers={'User-Agent': 'cm1-hrrr-download'})
            if rng is not None:
                req.add_header('Range', 'bytes=%d-%s' % (rng[0], '' if rng[1] is None else rng[1]))
            with urllib.request.urlopen(req, timeout=120) as r:
                return r.read()
        except Exception as e:
            if n == tries - 1:
                raise
            print('    retry (%s)' % e, flush=True)
            time.sleep(2 * (n + 1))


def ranges(idxtext, keep):
    """byte ranges [start,end] (end None = to end of file) of the kept messages, merged"""
    lines = [l.split(':') for l in idxtext.strip().splitlines()]
    offs = [int(l[1]) for l in lines]
    out = []
    for n, l in enumerate(lines):
        name, level = l[3], l[4]
        if not keep(name, level):
            continue
        a = offs[n]
        b = offs[n + 1] - 1 if n + 1 < len(lines) else None
        if out and out[-1][1] is not None and out[-1][1] + 1 == a:
            out[-1][1] = b
        else:
            out.append([a, b])
    return out


def keep_nat(name, level):
    if name in HYBRID and level.endswith('hybrid level'):
        return True
    return (name, level) in SURFACE


def keep_prs(name, level):
    return name in SOIL and level.endswith('below ground')


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--date', required=True, help='cycle date YYYYMMDD')
    p.add_argument('--cycle', required=True, type=int, help='cycle hour (UTC)')
    p.add_argument('--fhours', required=True, help='forecast hours, eg 28-33 or 0,1,2')
    p.add_argument('--outdir', default='.')
    p.add_argument('--soil-every-hour', action='store_true',
                   help='add soil fields to every file (default: first file only; CM1 uses them at t=0, and a moving domain for the ground it uncovers later)')
    a = p.parse_args()

    if '-' in a.fhours:
        f1, f2 = a.fhours.split('-')
        fh = list(range(int(f1), int(f2) + 1))
    else:
        fh = [int(x) for x in a.fhours.split(',')]
    os.makedirs(a.outdir, exist_ok=True)

    for n, f in enumerate(fh):
        out = os.path.join(a.outdir, 'hrrr.%s.t%02dz.f%02d.grib2' % (a.date, a.cycle, f))
        if os.path.exists(out):
            print('exists, skipping: ', out)
            continue
        parts = []
        jobs = [('wrfnat', keep_nat)]
        if n == 0 or a.soil_every_hour:
            jobs.append(('wrfprs', keep_prs))
        for kind, keep in jobs:
            url = '%s/hrrr.%s/conus/hrrr.t%02dz.%sf%02d.grib2' % (BASE, a.date, a.cycle, kind, f)
            idx = fetch(url + '.idx').decode()
            rr = ranges(idx, keep)
            nb = sum((r[1] - r[0] + 1) for r in rr if r[1] is not None)
            print('%s  %s: %d ranges, ~%.0f MB' % (os.path.basename(out), kind, len(rr), nb / 1e6), flush=True)
            for r in rr:
                parts.append(fetch(url, r))
        tmp = out + '.part'
        with open(tmp, 'wb') as fo:
            for b in parts:
                fo.write(b)
        os.replace(tmp, out)
        print('  wrote ', out, flush=True)


if __name__ == '__main__':
    sys.exit(main())
