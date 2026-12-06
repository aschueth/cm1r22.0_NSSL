# Moving buildings (ib_init = 7): the 2-Hz grid-crossing oscillation

Notes on the cut-cell buildings in `src/ib7.F` (`ib_smooth = 2`, the default).
They cover how well a moving building matches the same building at rest, the
pressure oscillation that remains when a moving wall crosses grid lines, and
what was tried to remove it. Nothing in the experiments section is in the
model code. The experimental code is kept as a patch (`experiments.patch`) so
the tests can be repeated.

**Summary.** The cut-cell scheme is committed as it stands.

- A moving building agrees with the same building at rest to about 2 Pa (4%)
  in the steady front pressure. The old volume-penalization method is off by
  5.5 Pa.
- Each time the moving wall enters a new grid cell (U/dx = 2 Hz for 10 m/s on
  a 5 m grid) a pressure pulse starts at the front face and travels upstream
  as a sound wave. It is about **8 Pa at the front probe (≈15% of the
  stagnation pressure), mean zero**. Beside and above the building it is
  1–2 Pa, and it is 7% of the mean force.
- Its cause is the momentum advection stencils, which reach up to 3 cells
  into the building and read velocities stored there that jump whenever a
  cell becomes covered.
- The fixes that reduce it (lower-order advection near walls, with or without
  extra diffusion) also change the flow around a *stationary* building: it
  becomes unsteady, or the wake loses its recirculation. So none was adopted.
  The oscillation is a documented limitation.

## 1. Test setup

`tests/test_ib7.py`: a building of 10 × 10 × 6 cells (50 × 50 × 30 m) on a
5 m grid, in a box of 384 × 64 × 40 cells (1920 × 320 × 200 m). The box is
periodic in x and open in y, with a Rayleigh damping layer above 120 m and a
dry-adiabatic sounding. There is no subgrid turbulence: the runs are laminar.

- **A**: stationary building in a uniform 10 m/s wind.
- **B**: the same building and the ground moving at −10 m/s through air at
  rest (`imove = 1`), cut cells.
- **Bbr**: as B with the old volume penalization (`ib_smooth = 1`).

B is shifted back into the building's frame and compared with A. Runs last
180 s, and statistics start at 60 s. The pressure probes are 1.5 cells
upstream of the front face, beside it, above the roof, in the wake, and far
away.

## 2. Results of the committed scheme (180 s)

Moving minus stationary (B − A), 60–180 s. Each cell gives the mean / the
2-Hz amplitude, in Pa:

| ground | scheme | front | side | roof | wake | force mean | force 2 Hz (m⁴ s⁻²) |
|---|---|---|---|---|---|---|---|
| free slip | cut cells | −2.0 / 7.9 | +0.3 / 1.6 | +0.1 / 0.7 | −2.1 / 2.2 | +3.1% | 5845 |
| free slip | penalization (old) | −5.6 / 10.5 | +1.2 / 4.5 | +1.0 / 5.6 | −0.7 / 3.2 | −1.1% | 5088 |

The front bias in each 30-s window, free slip, cut cells:

| window (s) | 0–30 | 30–60 | 60–90 | 90–120 | 120–150 | 150–180 |
|---|---|---|---|---|---|---|
| B − A front (Pa) | −2.4 | −2.1 | −2.3 | −2.0 | −1.7 | −1.8 |

- **The bias is steady.** It does not decay with time.
- **The ringing decays.** The startup ringing at the stationary building's
  front probe falls to 0.6–0.9 Pa (standard deviation) after 90 s.
- **The bias is local.** It is confined to the last two cells in front of the
  face. Mean p' along the centreline at 3, 2 and 1 cells from the face reads
  46.1, 50.4, 53.2 Pa for A, and 43.5, 46.4, 44.7 Pa for B.
- **Semi-slip ground and the TLM give the same front bias** (30–90 s, and
  for the semi-slip ground also 90–120 s): −1.8 to −2.5 Pa with cut cells,
  against −3.8 to −5.2 Pa with penalization. After about 90–120 s their
  wake reaches the building's periodic image,
  which then sits in a disturbed inflow. Their 180-s statistics are
  therefore not a clean Galilean test.

Figures (180-s runs, means over 60–120 s):

- `fig/cc_fs_series.png`: front-probe pressure and force, 100–104 s. The
  oscillation is phase-locked to the cell crossings.
- `fig/cc_pressure_mean.png`: mean p', A, B, Bbr, and differences.
- `fig/cc_fs_flow.png`, `fig/cc_tlm_flow.png`, `fig/cc_tlm_series.png`: the
  flow, and the TLM case.

![front probe and force](fig/cc_fs_series.png)
![mean pressure](fig/cc_pressure_mean.png)

## 3. What the 2-Hz oscillation is

Measured at every acoustic sub-step with an instrumented build
(`IB7_DBG=1` in the patch):

- **When it starts.** The pulse starts when the moving front wall enters a
  new cell. The pressure in the newly cut cell rises from 53 to 85 Pa in
  about 3 acoustic sub-steps, then propagates upstream.
- **What drives it.** The face velocities change smoothly. The pulse comes
  from a brief convergence (about 7 × 10⁻³ s⁻¹) in the new cut cell: its
  lateral w decelerates.
- **What makes no difference** when switched off:
  - the pressure relaxation inside the building;
  - the near-wall interpolation target;
  - the porosity weighting of the momentum transport flux;
  - subgrid turbulence (the flow is laminar; TKE stays 0).
- **What makes it much worse:** removing the mixture (porosity) flux, or
  hard-setting faces at 50% cover.
- **The cause.** In front of the moving wall the air moves with the wall, at
  about −10 m/s relative to the grid. The upwind-biased 5th-order stencils
  therefore point *into* the building and read the velocities stored there.
  Those values jump each time a cell is covered.
  - A stationary building does not see this. Its stored values never change,
    and near its walls the slow flow comes from the fluid side.
  - With buildings on (`do_ib`), CM1 limits momentum advection to 5th order.

Advection-order test: 2-Hz amplitude 1 cell upstream, short box (section 4).

| stencil reach into the building | with built-in damping (odd orders) | without (even orders) |
|---|---|---|
| 3 cells | 5th order: 9.1 Pa | — (6th order is reset to 5th by CM1) |
| 2 cells | 3rd order: 8.9 Pa | 4th order: 6.3 Pa |
| 1 cell | — | 2nd order: 4.4 Pa |

Both the reach and the upwind damping term contribute. The damping is the
larger part.

## 4. Fixes tried (short box)

All runs used the instrumented debug build (`experiments.patch`), with these
settings:

- a box of 128 × 64 × 40 cells, open in x as well (`wbc = ebc = 2`);
- the building starting at cell 100, run for 40 s;
- analysis over 20–40 s with `scripts/amp.py`: a 2-Hz/4-Hz harmonic fit of p'
  in the building's frame, 1–4 cells upstream of the cut cell. Stationary
  noise floor: 0.4–0.5 Pa.

A periodic short box is unsuitable because its 4th acoustic mode (about
2.2 Hz) resonates with the forcing.

"Bias" is the B − A mean p' at 1/2/3 cells, with A run under the same scheme.
For the baseline, A reads 50.5/47.6/43.1 Pa. In the table, "porosity values"
means the porosity-weighted velocity values read by the advection stencils.

| # | variant (env switches) | 2 Hz at 1/2/3/4 cells (Pa) | bias 1/2/3 (Pa) |
|---|---|---|---|
| 0 | baseline (committed scheme) | 9.1 / 5.6 / 4.0 / 3.1 | −4.4 / −3.5 / −3.9 |
| 1 | merge cut cells < 50% fluid with a neighbour (`IB7_MERGE=50`) | 6.9 / 5.3 / 3.6 / 2.7 | |
| 2 | pressure update of cut cells by fluid volume (`IB7_VF=50`) | 8.9 / 5.4 / 3.7 / 2.8 | |
| 3 | 1 + 2 | 9.8 / 7.5 / 7.0 / 7.0 | |
| 4 | fill covered faces from neighbours (`IB7_EXT=1`) | 11.8 / 11.2 / 9.9 / 8.7 | |
| 5 | 4 + 1 + 2 | 20.9 / 17.2 / 16.0 / 14.5 | |
| 6 | fill tangential components only (`IB7_EXT=2`) | 9.3 / 9.2 / 8.0 / 6.9 | |
| 7 | fill tangential, x-neighbours only (`IB7_EXT=3`) | 9.8 / 9.7 / 8.3 / 7.2 | |
| 8 | 7 + merge | 11.1 / 10.0 / 8.7 / 7.5 | |
| 9 | 2nd-order momentum advection everywhere | 4.4 / 3.2 / 2.8 / 2.6 | unreliable (A has 2Δx noise) |
| 10 | 9 + merge | 3.7 / 3.0 / 2.8 / 2.7 | |
| 11 | 3rd order everywhere | 8.9 / 5.6 / 3.9 / 2.9 | |
| 12 | 4th order everywhere | 6.3 / 4.0 / 3.0 / 2.5 | |
| 13 | porosity values in the advection stencils, (1−c)u + c·u_b (`IB7_EXT=4`) | 9.1 / 8.0 / 7.4 / 6.6 | −2.4 / −2.6 / −2.7 |
| 14 | 13 + merge | 8.8 / 6.9 / 6.6 / 6.0 | −1.0 / −2.4 / −2.4 |
| 15 | 14 + 2nd order | 8.4 / 6.4 / 5.9 / 5.3 | |
| 16 | 14 + 3rd order | 10.0 / 7.7 / 7.2 / 6.4 | −1.2 / −2.8 / −2.6 |
| 17 | 2nd-order band: tendencies blended to 2nd order within 3 cells, ramp to 5 cells (`IB7_BAND=3`) | 4.6 / 3.4 / 3.0 / 2.7 | −1.6 / −2.3 / −2.6 |
| 18 | as 17, 2 cells (`IB7_BAND=2`) | 4.7 / 3.5 / 3.0 / 2.8 | −1.5 / −2.2 / −2.6 |
| 19 | cut-cell fluxes: flux blended 5th → 2nd by stencil cover, covered face part carries the building's momentum (`IB7_CC=1`) | 6.7 / 5.7 / 5.0 / 4.5 | −0.7 / −2.0 / −2.0 |
| 20 | 19 without the building share (`IB7_CCNOAP=1`) | 5.0 / 3.7 / 3.2 / 2.9 | −2.1 / −3.1 / −3.2 |
| 21 | 19, half share (`IB7_CCAP=50`) | 5.6 / 4.7 / 4.1 / 3.7 | −1.3 / −2.5 / −2.5 |
| 22 | 20, stencil 2 cells wider (`IB7_CCW=2`) | 5.2 / 4.0 / 3.5 / 3.2 | −2.2 / −3.2 / −3.5 |
| 23 | 19, blend weighted by distance to the building, as 17 (`IB7_CCBAND=1`), no share | **4.5 / 3.3 / 2.8 / 2.6** | −2.5 / −2.3 / −2.8 |
| 24 | 23, half share | 5.2 / 4.3 / 3.8 / 3.4 | −1.8 / −1.8 / −2.2 |
| 25 | 23, full share | 6.5 / 5.5 / 4.9 / 4.3 | −1.6 / −1.7 / −2.2 |

Lessons:

- **Field extension makes it worse** (rows 4–8). The extended values inside
  the building themselves jump when the cell they copy from changes.
- **Merging and fluid-volume pressure do little** (rows 1–3), so the pulse is
  not a small-cell pressure problem.
- **Everything that improves the steady bias carries more 2 Hz upstream**
  (rows 13–16, 19, 21, 24–25). This covers both porosity values in the
  stencils and the building's share of the face flux. Both sharpen the flow
  at the face, so each kick leaves as a sound wave.
- **Only removing the long, damped stencil near the walls halves the 2 Hz**
  (rows 9, 17, 23). The flux-level version (row 23) conserves momentum and
  is cheap.
- **Porosity values in the stencils (row 13) leave a stationary building
  unchanged.** Its walls lie on grid faces, so it has no partly covered
  faces, and its runs were identical byte for byte. Row 14 is the only
  candidate that improves the bias without touching the stationary
  solution. It was not run for 180 s.

## 5. Full domain, 180 s: the 2nd-order band

Row 23 (flux-level band, 3 cells + 2-cell ramp), alone and with explicit
Laplacian diffusion inside the band (`IB7_BDIFF`, in units of 0.1 m²/s).
Run with `scripts/big.py`.

Moving minus stationary, 60–180 s. Each cell gives the mean / the 2-Hz
amplitude, in Pa:

| | baseline | band | band + 2.5 m²/s | band + 10 m²/s |
|---|---|---|---|---|
| front | −2.0 / 7.9 | +3.5 / 3.0 | −1.8 / 3.8 | −1.3 / 6.1 |
| side | +0.3 / 1.6 | −3.8 / 2.1 | −1.0 / 2.2 | −1.5 / 2.0 |
| roof | +0.1 / 0.7 | −2.5 / 2.4 | −0.8 / 2.5 | −0.6 / 2.5 |
| force: mean / 2 Hz (m⁴ s⁻²) | +3.1% / 5845 | +10.7% / 9943 | +3.9% / 5837 | +3.1% / 1745 |
| rms difference at 180 s, u / p' | 0.52 m/s / 2.1 Pa | 0.46 / 1.2 | 0.33 / 0.70 | 0.31 / 0.69 |

How the stationary building's flow changes, 120–180 s:

| | baseline | band | band + 2.5 m²/s | band + 10 m²/s |
|---|---|---|---|---|
| p' std at side / roof, 150–180 s (Pa) | 1.7 / 0.5 | 8.3 / 13.6 | 0.4 / 0.3 | 0.3 / 0.3 |
| mean p' front / side / roof / wake (Pa) | 51 / −25 / −24 / −24 | wanders 41–48 at front | 50 / −26 / −24 / −10 | 53 / −22 / −22 / −5 |
| mean force (10³ m⁴ s⁻²) | 83 (swings 73–92) | — | 68 (−19%) | 87 (+4%) |
| reverse flow behind the building, z = 2.5 m | to −5 m/s, about 2 widths long | — | none at the centreline (+3 m/s) | none |

- **Band alone.** The 2 Hz at the front falls from 7.9 to 3.0 Pa. But the
  stationary flow becomes unsteady after about 30 s: the shear layers that
  the 5th-order damping held steady roll up. The moving and stationary runs
  then become chaotic and drift apart, so their comparison is meaningless.
- **Band + diffusion.** The flow is steady, and the moving and stationary
  runs agree three times better. But the agreement is easier only because
  the flow is changed. The ground-level recirculation behind the building
  disappears, the back-face suction collapses, and the stationary drag moves
  by −19% or +4% depending on the viscosity. That is not a realistic
  bluff-body wake.

**The band was therefore not adopted.**

![force](fig/bd_force.png)
![wake](fig/bd_wake_u.png)
![centreline](fig/bd_centreline.png)
![pressure](fig/bd_pressure.png)
![galilean](fig/bd_galilean.png)

## 6. Open options

1. **Porosity values in the stencils + merging (row 14), run for 180 s.**
   This leaves a building on grid faces unchanged and cut the front bias
   from about 4 to about 1–2.5 Pa in the short box. Its cost is a 2-Hz wave
   that carries further upstream (about 6 Pa 4 cells out, against 3).
2. **A true cut-cell momentum discretization**, with face apertures and
   fluid-only reconstruction near moving walls. Before any moving-vs-
   stationary comparison, its stationary wake must be validated against a
   reference: a finer grid, or measurements of surface-mounted blocks.
3. **Finer grids.** The pulse scales with the jump in stored values per
   crossing. An earlier 2.5 m test gave the same pressure oscillation in Pa,
   so refinement alone does not remove it.

## 7. Reproducing

```
git apply docs/ib7/experiments.patch       # on a copy of the tree, not for commits
./build.sh serial                          # the debug build
export EXE=$PWD/build_serial/run/cm1.exe
cd docs/ib7/scripts
TMAX=40 XCELL=100 IB7_EXT=4 python t7.py O_Bmx B wbc=2 ebc=2   # a short-box run (row 13)
TMAX=40 XCELL=100 python amp.py O_Bmx B 20 40                   # its 2-Hz amplitudes
IB7_CC=1 IB7_CCBAND=1 IB7_BAND=3 IB7_CCNOAP=1 IB7_BDIFF=25 python big.py run ib7_fs_Bcbd25 B
python big.py report                       # 180-s comparison (needs the A and B runs)
python mk3.py                              # section-5 figures (OUT=dir to redirect)
```

Debug switches (environment variables, all off by default; with all off the
debug build is identical to the committed code):

- `IB7_DBG`: per-sub-step trace to `ib7dbg.bin`, with row `IB7_DBGJ` and
  level `IB7_DBGK`.
- `IB7_NOPRESS`, `IB7_NOTARGET`, `IB7_NOMIXFLUX`, `IB7_NOMIX`: switch parts
  of the scheme off.
- `IB7_CFULL`: the hard-set threshold, in %.
- `IB7_MERGE`, `IB7_VF`: cut-cell pressure merging and fluid-volume pressure
  (%).
- `IB7_EXT` 1–4: the field extensions; 4 is the porosity stencil values.
- `IB7_BAND`, `IB7_BANDR`: band width and ramp (cells). The band blends
  tendencies unless `IB7_CCBAND=1`.
- `IB7_CC`, `IB7_CCK`, `IB7_CCW`, `IB7_CCAP`, `IB7_CCNOAP`, `IB7_CCBAND`:
  the cut-cell flux variants.
- `IB7_BDIFF`: Laplacian diffusion in the band (0.1 m²/s).
