# CM1 r22.0 — extended fork

This is [CM1](https://www2.mmm.ucar.edu/people/bryan/cm1/) release 22.0
(George Bryan, NCAR), with additions for tornado, storm-following,
nested/real-data, and building-interaction research. Everything new is
**off by default**. With the new options off, results are the same as stock
cm1r22.0, with four exceptions:

- the `build.sh` compiler fix, described under [Building](#building);
- the removal of `umovesfc`/`vmovesfc` and `do_adapt_move`, described under
  [LQG storm-centering](#lqg-storm-centering-automove);
- binary restart files written before the LQG change can't be read;
- on a restart, `iinit = 12` (updraft nudging) is kept, so the nudging goes
  on. Stock CM1 sets `iinit = 0` on every restart, which silently stopped
  it (see [Super-droplet method](#super-droplet-microphysics-scale-sdm)).

The stock
documentation (`README`, `README.namelist`, `README.*`) still applies. New
namelist options are documented in `README.namelist`, and the larger
features have their own READMEs.

| Feature | Switch | Docs | Tests | Commit |
|---|---|---|---|---|
| [netCDF restart files](#netcdf-restart-files) | `restart_format = 2` | `README.restart_netcdf` | `tests/test_scenarios.py` | 2250076 |
| [RTE+RRTMGP radiation, slant-path shortwave](#rterrtmgp-radiation) | `radopt = 3`, `slant_sw = 1`; `rad_terrain = 1` over terrain | `README.namelist` (param11) | `tests/test_scenarios.py`, `tests/test_radter.py` | 27cc8e0 |
| [One-way nesting](#one-way-nesting) | `&nest_params` | `README.nest` | `tests/test_nest.py` | 9083c74 |
| [HRRR / WRF initial and boundary conditions](#hrrr--wrf-initial-and-boundary-conditions) | `&ext_params` | `README.extdata` | `tests/test_ext.py` | 3850574 |
| [LQG storm-centering (automove)](#lqg-storm-centering-automove) | `automove = 1–4` | `README.namelist` (param2) | `tests/test_lqg.py` | 32e8a00 |
| [Zarr output with ZFP compression](#zarr-output-with-zfp-compression) | `output_format = 3` | `README.namelist` (param9) | — | f0b62db |
| [Moving nests and moving real-data domains](#moving-nests-and-moving-real-data-domains) | `imove = 1` with a nest or `ext_read` | `README.nest`, `README.extdata` | `tests/test_movnest.py`, `tests/test_sfcmove.py` | 0a9a5b6 |
| [Tornado-chamber options](#tornado-chamber-fiedler-chamber-options) | `&torsim_params` | `README.namelist` | `tests/test_tornado.py` | 1f0e6bf |
| [Thin-boundary-layer model (TLM)](#thin-boundary-layer-model-tlm) | `&tlm_params`, `dotlm` | `README.namelist` | `tests/test_tlm.py` | 1f0e6bf |
| [Reproducible builds](#building) | `build.sh` | below | `tests/test_tlm.py` | d550f41 |
| [Buildings that move with the ground](#buildings-that-move-with-the-ground) | `ib_init = 7`, `&building_params` | `README.namelist`, `docs/ib7/README.md` | `tests/test_ib7.py` | dff8c15 |
| [Building damage](#building-damage) | `ib_damage = 1, 2` | `README.namelist` | `tests/test_ib7_damage.py` | c7f5a72 |
| [Parcel vorticity budget and pressure decomposition](#parcel-vorticity-budget-and-pressure-decomposition) | `prcl_vortbud`, `prcl_pdcomp` | `README.namelist` (param13) | `tests/test_parcel_vb.py` | 80a5dd3 |
| [Fast spectral bin microphysics (FSBM-2)](#fast-spectral-bin-microphysics-fsbm-2) | `ptype = 60`, `&sbm_params` | `README.namelist` (sbm_params) | `tests/test_fsbm.py` | 6014f14 |
| [Super-droplet microphysics (SCALE-SDM)](#super-droplet-microphysics-scale-sdm) | `ptype = 70`, `&sdm_params` | `README.namelist` (sdm_params) | `tests/test_sdm.py` | b3ea543 |
| [Prescribed heat sources (tendency nudging)](#prescribed-heat-sources) | `&heat_params`, `toy.input` | `README.namelist` (heat_params) | `tests/test_heat.py` | b3bde79 |
| [Ground-relative swaths of moving domains](#ground-relative-swaths-of-moving-domains) | `imove = 1` with `output_rain`, `output_sws`, … | `README.namelist` (param9) | `tests/test_swath.py` | 1f82b7c |
| [External terrain, fixed or moving domain](#hrrr--wrf-initial-and-boundary-conditions) | `ext_terrain = 1`, or `2` with a DEM (with `imove = 1` to move) | `README.extdata` | `tests/test_terrain.py` | 972590a, c6c2a40, a8de71c, 4469e4b |

**Reproducibility.** Every feature was tested to give bit-for-bit identical
results across processor counts and across restarts (binary and netCDF
restart files), and with the feature off it matches the previous code.

---

## Building

```bash
./build.sh serial        # -> build_serial/run/cm1.exe
./build.sh mpi           # -> build_mpi/run/cm1.exe
```

`build.sh` builds out of tree with gfortran and netCDF from a conda
environment called `cm1build`; the source tree is not modified. Incremental
rebuilds are fast. Optional libraries are used when the environment has them:

| Library | Enables | Turn off |
|---|---|---|
| RTE+RRTMGP 1.9.3 (built with the same gfortran) | `radopt = 3` | `RRTMGP_ROOT=none` (default `~/opt/rrtmgp-gnu/cpu`) |
| ecCodes | HRRR GRIB2 input (`ext_type = 'hrrr'`) | `EXTGRIB=none` |
| FFTW | `automove = 1` (supercell centering) | `FFTW=none` |
| zfp | Zarr output (`output_format = 3`) | `ZFP=none` |

**Processor-count independence.** gfortran normally pre-includes glibc's
vector-math header. Vectorized loops then call libmvec, whose results differ
in the last bit from scalar libm, and *which* points use which depends on the
subdomain width. Stock r22 therefore gave different answers on 2 and 4
processors. `build.sh` compiles with `-nostdinc` (and restores the
intrinsic-module path), so results no longer depend on the processor count.
Loops are still vectorized. The build warns if any object still calls
libmvec. After changing compiler options, delete `build_*/src/*.o` before
rebuilding.

**Large files.** The Thompson lookup tables `run/freezeH2O.dat` and
`run/qr_acr_qgV2.dat` exceed GitHub's file-size limit and are not in the
repository. Copy them from a stock cm1r22.0 download, or let the first
Thompson run (`ptype = 8`) create them.

## Tests

```bash
cd tests
python test_ib7_damage.py all       # or a list of test names, e.g.:  rst np
```

`tests/rt.py` is the small harness used by every test. It builds a run
directory under `tests/runs/<name>`, edits `namelist.input`, runs CM1
(optionally with `mpirun`), and compares netCDF output variable by variable.
The tests need Python with numpy and netCDF4. Some compare against an
earlier build, given through the `BASE` environment variable (see each test's
docstring). Each test script's docstring lists its tests and what "passing"
means.

---

## netCDF restart files

`restart_format = 2` (`&param16`, with `restart_filetype = 2`) writes one
netCDF file per restart time (`cm1rst_XXXXXX.nc`), with every field a named
variable. It supports everything binary restarts do: changing settings, the
number of processors, or the grid on restart. Restarting from netCDF and
from binary files gives identical results. See `README.restart_netcdf`.

## RTE+RRTMGP radiation

- **`radopt = 3`** (`&param11`): RTE+RRTMGP 1.9.3 (`src/rad_rrtmgp.F`),
  coupled like RRTMG, with the same inputs and outputs. The coefficient
  files are in `run/rrtmgp-*.nc`.
- **`slant_sw = 1`** (`radopt = 3` only): the shortwave is computed along
  the tilted column that points at the sun, and the heating is put back
  where it was computed. The sun's position is updated every `dtrad`. It
  works with MPI and on horizontally stretched grids. Requires
  `axisymm = 0`. Over terrain each tilted column samples the air at its
  own layer heights and keeps its own pressures.
- **`rad_terrain = 1`** (default; `radopt = 2` or `3` with terrain): slope
  and aspect of the ground and terrain shadows in the surface shortwave
  (the direct beam). See `README.namelist` (param11).

## One-way nesting

A parent run writes `cm1nest.nc` over a chosen region (`nest_write = 1`,
every `nest_wfrq` s). It holds the winds, θ′, π′, every moisture variable,
TKE, and the terms carried between time steps. A nest run reads it
(`nest_read = 1`):

- initial conditions come from the parent at `nest_t0`;
- the normal wind on the boundary faces is set every acoustic step;
- all lateral ghost points come from the parent (trilinear in space,
  linear in time);
- a relaxation zone `nest_nrelax` cells wide is added.

With `nest_sbc = 2` (the default), scalars are not set where the flow
leaves the nest, so the nest's own cold pool and precipitation leave
freely. Nudging toward the parent aloft is optional (`nest_znudge`). The
parent and nest base states may differ. See `README.nest`.

## HRRR / WRF initial and boundary conditions

`&ext_params`: `ext_read = 1`, `ext_type = 'hrrr'` or `'wrf'`,
`ext_files = ...`.

- **Reading:** processor 0 reads HRRR native-level GRIB2 (needs ecCodes) or
  WRF `wrfout` files and interpolates them to the CM1 grid (Lambert
  conformal projection; terrain flattened below `ext_zflat`).
- **Running:** it writes `cm1ext.nc` in the `cm1nest.nc` format, and the run
  becomes a one-way nest of the external model.
- **Base state:** the domain mean of the first time (`isnd = 7`).
- **Terrain:** `ext_terrain = 1` (with `terrain_flag = .true.`) uses the
  external terrain as CM1's terrain, on terrain-following levels. The
  domain may be fixed or moving (`imove`, `automove`). Over a moving domain
  the terrain moves through the grid, and the levels move with the ground
  (arbitrary Lagrangian–Eulerian, `src/terrmove.F`):
  - the grid velocity is taken out of the vertical advective fluxes;
  - the ground's motion enters the lower boundary condition
    (w = u·∇zs + ∂zs/∂t) and the divergence;
  - after each step each column's base state is set at its new heights,
    and θ′, π′ are split about it. Fields are never interpolated between
    levels.

  It requires `psolver = 3`, `cuparam = 0`, `ipbl <= 2`, and no horizontal
  stretching. It works with FSBM and SDM, and restarts and 1 vs 4
  processors are bit for bit. The default (`ext_terrain = 0`) flattens the
  terrain.
- **High-resolution terrain:** `ext_terrain = 2` uses a DEM inside the
  domain, blended to the external terrain at its edges. For example, SRTM
  at 30 m from `tools/dem_download.py`, averaged to CM1's grid spacing. The
  external data are interpolated in height to CM1's levels.
- **Hydrometeors:** matched by name.
- **Surface:** land and soil fields are taken from the external model.
  `ext_mavail = 2` (the default) sets the moisture availability so that
  CM1's surface layer reproduces the model's Bowen ratio.

`tools/hrrr_download.py` fetches only the GRIB2 fields needed from the
NOAA AWS archive. See `README.extdata`.

## LQG storm-centering (automove)

With `imove = 1`, `automove` (`&param2`) moves the domain with the storm
using a Kalman filter plus an LQR controller (`src/autotrans.F`), with
steady-state closed-form gains:

| `automove` | Follows |
|---|---|
| 1 | Supercell: updraft-helicity centroid (needs FFTW) |
| 2 | QLCS: cold-pool edge (fixed −4 K, or relative to the cold pool's strength with `lqg_cp_frac`) |
| 3 | Tornado: maximum azimuthal-mean wind near the pressure minimum |
| 4 | Hurricane (untested) |

Tuning is per mode, with `lqg_sigv2(4)` and `lqg_delta(4)`. The storm is
kept at the domain centre, or at `lqg_xoff`/`lqg_yoff` (m) from it: the
target slides there from the centre over `lqg_offramp` s (default 1800)
after tracking starts, so the storm can start at the centre (a warm
bubble, or `ctrlat`/`ctrlon` on the storm) and the domain changes speed
gently. The state is kept in restart files, and per-step diagnostics go to `cm1out_lqg.csv`.
`umovesfc`/`vmovesfc` and r22's `do_adapt_move` were removed.

## Zarr output with ZFP compression

`output_format = 3` (`&param9`) writes the 2-D and 3-D output as one Zarr
(v2) store per run (`cm1out.zarr`, and `cm1out_i.zarr` for interpolated
output).

- **Writing:** each MPI rank compresses its own subdomain with ZFP and
  writes it as a chunk, so nothing is gathered to one processor.
- **Reading:** names and coordinates match `cm1out.nc`, so
  `xarray.open_zarr` reads it like the netCDF output.
- **Compression:** set per variable through `&zfp_accuracy`; there are
  defaults for every r22 output variable, and lossless is an option.
- **Requirements:** `nx/nodex` and `ny/nodey` must divide evenly.

## Moving nests and moving real-data domains

A nest can move (`imove = 1` with its own `umove`/`vmove`, or `automove`)
over a stationary WRF/HRRR grid or a moving CM1 parent; the `ext_read` data
window is extended along the motion. With `sfcmodel >= 1`, surface fields
stay fixed to the ground (`sfc_shift`): they shift by whole cells once the
domain has moved a full cell, and uncovered cells are filled from the
parent's or the external model's surface. Requires unstretched horizontal
grids.

## Ground-relative swaths of moving domains

With `imove = 1`, the ground-relative swaths (`rain2`, `sws2`, `svs2`,
`sps2`, `srs2`, `sgs2`, `sus2`, `shs2`, `hail2`) follow the ground by
whole-cell shifts (`src/swath.F`), as the surface fields of moving nests
do. They replace CM1's advection of these fields (`movesfc`), which
smeared them, wore down their extremes, and lost everything that left the
domain.

- **Archive:** rows and columns that leave the domain are kept (on
  processor 0) and come back if the domain returns over them.
- **Whole track:** `cm1out_swath.nc`, rewritten at each output time, holds
  the track since t = 0 on a ground-fixed grid (`xh`, `yh`, and `lat`,
  `lon` with `ext_read`).
- **Restarts:** the archive goes to `cm1rst_swath_XXXXXX.dat` with each
  restart file. Restarts and 1 vs 4 processors are bit for bit.
- **Accuracy:** values lag the ground by up to half a cell between shifts.
  In the test (a supercell, domain moving 90 km on a 78 km domain), the
  track holds all of the rain, and its extremes equal those of the
  domain-relative swaths. The old scheme kept 83% of the rain and lowered
  the vorticity and helicity maxima by 36% and 11%.
- **Stretched grids:** with `stretch_x` or `stretch_y >= 1` the old
  advection is still used.

## Tornado-chamber ("Fiedler chamber") options

Ported from the r21 tornado trees, with every hard-coded setting now a
namelist option in `&torsim_params` (`src/tornado.F`):

- elliptical updraft forcing (`tor_sim`, `force`, `zctor`, `bhradtor`,
  `bvradtor`);
- random boundary θ perturbations (`rndm_bndry_prt`);
- a roughness step (`znt_het`);
- a land-use box (`initsfc = 5`);
- a building file for `ib_init = 6`;
- circular eddy recycling and random ring perturbations (`recycle_circ`,
  `randcirc`; `src/tor_recycle.F`), rewritten to fix decomposition,
  level-mismatch and restart problems.

The random numbers depend only on the global grid index and the time, so
they're the same for any processor count and after a restart.

## Thin-boundary-layer model (TLM)

`&tlm_params`, `dotlm = .true.`: a thin boundary-layer model (Cabot 2000;
`src/tlm.F`) on `nktlm` fine levels below the first model level. Its
surface stress replaces CM1's.

Compared with the r21 version, this one adds the missing
pressure-gradient forcing and fixes the time sub-stepping, Coriolis and
large-scale pressure gradient, and restarts. `tlm_output = 1` writes its
fields.

## Buildings that move with the ground

`&param20`: `do_ib = .true.`, `ib_init = 7`; `&building_params`
(`src/ib7.F`).

**Buildings.** Rectangular buildings come from a text file
(`ib_buildings_file`), one line per building:

```
# id  xc  yc  zbase  hx  hy  hz  [he  [ridge]]
  1  120.0  0.0  0.0  7.5  7.5  5.0  3.0  0
```

That is the centre, base height, half-widths and height (m), plus an
optional eave height `he` (a gable roof from `he` to `hz`) and ridge
direction. With `imove = 1` the buildings move with the ground at
(−`umove`, −`vmove`). Their position follows from the domain location, so
restarts need nothing extra.

**Cut cells** (`ib_smooth = 2`, the default; needs `psolver = 2` or `7`).
The flux through a partly covered cell face is a mix of the air velocity
and the building velocity, weighted by the covered fraction. This applies
in the pressure equation and in the advection of scalars and momentum. The
covered fractions are recomputed every acoustic step, so a moving wall
sweeps the air out of a cell smoothly. Wall drag (`side_cd`, `top_cd`) acts
on the velocity relative to the building. Subgrid TKE is removed inside
buildings, and TLM columns under buildings follow the ground.

**Accuracy.** A 50 × 50 × 30 m building moving at 10 m/s was compared with
the same building at rest in a 10 m/s wind, on a 5 m grid. The steady front
pressure agrees to about 2 Pa (4%), and the mean force to about 3%.

**Known limitation.** Each time a moving wall enters a new grid cell (at
frequency U/dx), a pressure pulse of about 8 Pa starts at the front face,
with zero mean. `docs/ib7/README.md` records the diagnosis, all the fixes
tried, and why none was adopted.

## Building damage

`&building_params`: `ib_damage = 1` (wind thresholds) or `2` (fragility
curves). Buildings are destroyed progressively, using the damage states of
Wienhoff (2021) for one- and two-family homes:

| DOD | Geometry |
|---|---|
| 0–5 | Intact |
| 6 | Roof removed; the four walls stand and air enters the building |
| 7–8 | Two adjacent walls removed (`ib_dod7_walls`: 1 windward pair, 2 leeward pair, 3 random pair) |
| 9–10 | Everything removed (slab) |

**Wind used.** The largest wind relative to the ground, at roof height, on
a ring just outside the walls; the ring moves with the building. Choose
instantaneous or averaged over `ib_dmg_tavg` (a 3-s gust) with
`ib_dmg_wind`.

**Thresholds** (`ib_damage = 1`). Wienhoff's Table 4.2 lower-bound,
expected or upper-bound values (`ib_dmg_bound`), or your own
(`ib_dmg_vthr`).

**Fragility curves** (`ib_damage = 2`). Lognormal curves, as in Lombardo
et al. (2023), with the Roueche et al. (2015) parameters by default
(`ib_frag_med`, `ib_frag_beta`):

- each building draws one random number at the start;
- its damage level is the highest level whose curve, at the strongest wind
  so far, exceeds that number;
- DOD 9 becomes 10 with probability `ib_frag_p10`.

**Start time.** `ib_dmg_tstart` blocks damage before a model time, for
example to let the flow settle after a restart. Buildings can even be added
on a restart of a run that had none; they start intact.

**Output and restarts.** Every change is listed in `ib7_damage.txt`. The
damage state is restarted from `cm1rst_XXXXXX_ib7.dat`.

## Parcel vorticity budget and pressure decomposition

`&param13` (with `iprcl = 1`):

- **`prcl_vortbud = 1`.** Along each parcel (after J. Dahl's cm1r19
  diagnostics):
  - the vorticity (`xi`, `eta`, `zeta`) and the nine velocity gradients;
  - for each component: tilting, stretching, and the curl of the momentum
    budget split by process: subgrid turbulence, numerical diffusion of the
    advection scheme, explicit diffusion, baroclinic (pressure gradient plus
    buoyancy), and Coriolis.

  The momentum budgets are computed at parcel times without being written
  to the 3-D files.
- **`prcl_pdcomp = 1`.** The buoyant, linear-dynamic, nonlinear-dynamic and
  Coriolis parts of π′ (`pipb`, `pipdl`, `pipdn`, `pipc`), and their
  vertical accelerations. They're computed at parcel times, which costs a
  few extra elliptic pressure solves.

**Notes.**

- The budget and pressure terms are 0 at the first parcel time of a run
  and at a restart time.
- With terrain, the derivatives are taken at constant height (the chain
  rule on CM1's terrain-following levels). Over a 1500 m hill, the parcel
  vorticity matches CM1's own terrain-following vorticity output to within
  0.2% above 500 m AGL (without the chain-rule terms, ζ is off by 19–72%
  over the slopes below 3.5 km). `prcl_pdcomp` is not available with terrain.
- On a 2 km supercell, the time-integrated budgets close with correlations
  of 0.64–0.93, and the main terms have regression coefficients near 1.
  Expect closer agreement on finer grids.

## Fast spectral bin microphysics (FSBM-2)

`ptype = 60`: WRF's fast spectral bin microphysics (`mp_physics = 30`;
Shpund et al. 2019, *JGR Atmos.* 124), ported from WRF 4.8.

- **What is predicted.** Size distributions of 33 mass-doubling bins for
  liquid drops, for ice crystals plus snow, and for hail (or graupel,
  `sbm_hail = 0`), and a 43-bin aerosol. All are advected as moisture
  variables (148 in total).
- **Bulk totals.** `qc`, `qr`, `qi`, `qs` and `qg` are sums over the bins,
  recomputed every step. CM1 uses them for condensate loading, radiation and
  output. Set `sbm_output_bins = 1` to write the bins as well.
- **Processes.** Aerosol activation, condensation and evaporation, ice
  nucleation, deposition and sublimation, collisions with
  pressure-dependent kernels, freezing, melting, raindrop and snow breakup,
  and sedimentation.
- **Reflectivity** (`output_dbz`) is computed from the bins (Rayleigh;
  ice, snow and hail as melted spheres times 0.224).
- **Lookup tables.** The scheme needs the tables in `run/SBM_input_33`, from
  [WRF](https://www2.mmm.ucar.edu/wrf/src/wrf_files/SBM_input_33.tgz).
  `tests/rt.py` links that directory into its run directories.

Start with continental aerosol (`sbm_aerosol = 1`, the default) or maritime
aerosol (`2`). `sbm_aero_bdy_nl = 1` resets the aerosol near the lateral
boundaries every step, as WRF does on its outer domain.

**Changes from WRF**, each marked `CM1:` in `src/module_mp_fast_sbm.F`:

- Every column computes surface precipitation from its own fall speeds. WRF
  uses the last column of the tile, so its rain depends on the domain
  decomposition.
- One-sided differences in the ice-nucleation advection terms are used only
  at true domain edges, not at processor boundaries.
- The radar tables are loaded only if the radar operator is on (it is off).
- A broadcast of the wrong size is fixed.

**Restarts and processors.** The previous step's θ and qv are stored in the
restart files. Results are bit-for-bit identical:

- across restarts, in both formats;
- between 1 and 4 processors.

**Cost.** About 7.5 times Morrison: 30 minutes of the default 2 km
supercell (60 × 60 × 40) take 0.155 core-hours, against 0.021 for
Morrison.

**Water conservation.** In a periodic domain with no surface fluxes, total
water (weighted by the base-state density) stays within 1×10⁻⁵ over 30
minutes. Morrison (`ptype = 5`) drifts by 6×10⁻⁵ in the same setup.

**Comparison with WRF.** WRF 4.8 (`em_quarter_ss`, 2 km, 160 km domain,
maritime aerosol) and CM1 (default supercell) were each run for 2 hours with
FSBM-2 and with Morrison. In both models FSBM-2 gives a much weaker cold pool
than Morrison, by about the same factor:

| At 2 h, FSBM-2 ÷ Morrison | WRF | CM1 |
|---|---|---|
| Surface rain | 0.65 | 0.60 |
| Cold-pool area (θρ′ < −1 K) | 0.41 | 0.46 |
| Coldest θρ′ near the surface | 0.50 (−5.1 / −10.3 K) | 0.44 (−4.0 / −9.0 K) |
| Mean cold-pool intensity C | 0.61 | 0.57 |

In both models the FSBM-2 cold pool is a thin −2 to −4 K pool behind the
rear-flank gust front. Much of the forward-flank rain falls into air that is
barely cooled. The weak cold pool is a property of the scheme, not of the
port: the rain has larger drops (median mean diameter 2.5–3 mm), which
evaporate less, and there is about 40% less of it.

---

## Super-droplet microphysics (SCALE-SDM)

`ptype = 70`: the super-droplet method with mixed-phase microphysics of
SCALE-SDM 0.2.5-2.2.2 (Shima et al. 2020, *Geosci. Model Dev.* 13, 4107;
Shima et al. 2009, *QJRMS* 135, 1307), ported to `src/mp_sdm.F`.

- **What is predicted.** Lagrangian super-droplets, each standing for *n*
  identical particles: an aerosol particle, a drop, or an ice particle (a
  porous spheroid with two radii, density, rime mass, number of monomers,
  and the freezing temperature of its ice nuclei). There are no
  hydrometeor categories.
- **Processes**, in SCALE's order of substeps: condensation and evaporation
  (Köhler), collision–coalescence, riming and aggregation (Monte Carlo),
  motion with the wind plus terminal velocity (Beard 1976 drops, Böhm 1992
  ice), immersion freezing (Niemand et al. 2012), homogeneous freezing at
  −38 °C, melting, and deposition and sublimation with habit.
- **Coupling.** θ and qv are CM1's. `qc`, `qr`, `qi`, `qs` and `qg` are
  diagnosed from the super-droplets every step, for condensate loading,
  radiation and output. Reflectivity (`output_dbz`) is computed from the
  super-droplets.
- **Grid.** A uniform horizontal grid; vertical stretching is allowed.
  With terrain the super-droplets' heights are in CM1's terrain-following
  coordinate: they move with its vertical velocity (sigma-dot, which
  includes the coordinate's own motion on a moving domain over terrain,
  so they keep their heights), fall at the terminal velocity times the
  metric, and cell volumes include it. Lateral boundaries are periodic, or open (super-droplets that
  leave are removed, none flow in).
- **Number of super-droplets.** `sdm_inisdnc` per `sdm_sdnmlvol` (default 8
  per 125 m cube), so thin layers of a stretched grid get fewer per cell.
  `sdm_seed` changes every random number, for ensembles; it does not set
  the number.
- **OpenACC.** The particle loops carry `!$acc` directives. A CPU build
  ignores them; there is no namelist switch.

**Changes from SCALE-SDM**, marked `CM1:` in the code: random numbers are
counter-based (from each super-droplet's identity, the step and the
purpose), and super-droplets are kept sorted by grid cell and identity, so
results do not depend on the number of processors. Initial super-droplets
are made per grid cell. Momentum coupling is through CM1's condensate
loading, and latent heating uses CM1's constants (`eqtset = 1`, set
automatically).

**Restarts and processors.** The super-droplets are written to
`cm1rst_sdm_XXXXXX.dat`, which any number of processors can read. Results
are bit-for-bit identical across restarts (both formats) and between 1 and
4 processors.

**`iinit = 12` on restarts.** Stock CM1 sets `iinit = 0` on every restart.
For updraft nudging (`iinit = 12`) this silently stopped the forcing, so a
restarted run differed from an uninterrupted one. `iinit = 12` is now kept
on a restart.

**Comparison with SCALE-SDM.** A [heat source](#prescribed-heat-sources)
gives the low-level heating of the 2-D cumulonimbus in Shima et al. (2020,
sect. 5; Khain et al. 2004): 10 K/h for 20 minutes. SCALE-SDM was built and run for that case, and CM1 was run
with the same grid (480 × 128, 125 m), the same super-droplet density,
no subgrid turbulence and a w sponge above 15 km (`python test_sdm.py
khain`). The two models have different dynamical cores, so this compares
the whole models, not the microphysics alone:

| 90 min | SCALE-SDM | CM1 |
|---|---|---|
| Max cloud water path (kg m⁻²) | 0.58 | 0.59 |
| Max rain water path (kg m⁻²) | 0.73 | 0.67 |
| Max ice path (kg m⁻²) | 0.80 | 0.77 |
| Time of max rain water path | 40 min | 38 min |
| Surface precipitation (mm, domain mean) | 1.45 | 1.35 |
| Max updraft (m/s) | 25.9 | 35.7 |

Precipitation falls in the same place. In CM1, ice and graupel decay about
30% faster after 50 minutes, and the second updraft pulse is stronger. Only
one CM1 realization has been run, so how much of this is sampling noise is
not known yet. Figures and the script are in `docs/sdm/`.

![water paths](docs/sdm/khain_series.png)
![sections](docs/sdm/khain_sections.png)

**Cost.** The Khain case took 5.7 core-hours in CM1 (serial) and 22
core-hours in SCALE-SDM, whose 2-D domain is two cells deep in y.

**Water conservation.** In the periodic 2-D test (`python test_sdm.py
water`), total water changes by 3×10⁻³ in 30 minutes, about the same as
Morrison (3.3×10⁻³) in the same setup.

## Prescribed heat sources

`&heat_params` adds up to 10 heat sources or sinks (`src/heatsrc.F`). Each
is a θ tendency with a fixed shape, switched on and off in time, that forces
the flow without responding to it: the "tendency nudging" of Flournoy and
Rasmussen (2023). The heating is added to the θ tendencies that are held fixed during the
Runge-Kutta steps (`thten1`, in `solve1.F`).

Flournoy, M. D., and E. N. Rasmussen, 2023: The influence of convection
initiation strength on subsequent simulated supercell evolution. *Mon.
Wea. Rev.*, **151**, 2179–2203,
[doi:10.1175/MWR-D-22-0069.1](https://doi.org/10.1175/MWR-D-22-0069.1).

- **Shape:** circular, or a line uniform in y, horizontally; a parabola, or
  an exponential above the ground, vertically.
- **Timing:** off, a linear ramp up, full strength, a linear ramp down, off
  (`heat_t1` … `heat_t4`).
- **Position:** fixed to the domain, or to the ground (`heat_frame = 1`),
  which matters when the domain moves (`imove`, `automove`).
- **Old setups:** a `toy.input` file in the run directory, with the
  `&toyparms` group of the earlier CM1 r19.5 code (sources `warm`,
  `warm0`, `warm1`, `cold`), is read as it is and added to the list.
- **Output:** `td_heat` with `output_thbudget = 1`. The azimuthally
  averaged θ budget (`doazimavg` with `output_thbudget = 1`) does not
  include it, so CM1 stops with a message if heat sources are used with
  it. Other azimuthal averages work as usual.

This replaces `iinit = 15` (the Khain et al. 2004 low-level heating), which
is now one `&heat_params` entry (see `README.namelist`); the replacement is
bit-for-bit identical to the old option (`python test_heat.py khain`).
Without heat sources, results are unchanged.

