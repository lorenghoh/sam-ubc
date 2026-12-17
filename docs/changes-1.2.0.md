# Changes in 1.2.0

Released 2026-12-17. Changes since `v1.1.1` (2025-08-15). The version of SAM is still 6.11.8.

This version repairs the entrainment module and the restart, and can be built with Meson. It adds no new output. **If you have used entrainment output from a run on more than one MPI rank, read the first entry.**

## Fixed: entrainment

- **Data from neighbouring MPI ranks never arrived.** The messages carried wrong field numbers, so the fields that define cloud and core stayed zero beyond each subdomain edge, and the messages landed in other model fields. The exchange is now also as deep as the calculation needs and includes the tracers.
  Affects: entrainment output of every run on more than one rank, in the cells next to subdomain edges. There the errors can be as large as the rates themselves. In a small test on 4 ranks, 1 to 3 per cent of the cloudy cells and 5 to 18 per cent of the core cells were wrong. In larger subdomains the share is smaller.
- **Vertical velocity was taken from the advection scheme's scaled mass flux** (`w1`) instead of the velocity itself (`w`).
  Affects: entrainment and detrainment of vertical velocity. The edge of the core can also shift slightly.
- **The resolved fluxes of vertical velocity were wrong in three ways.** They were taken one level too high for the horizontal faces, left out at the last face of every subdomain in x and y, and computed past the end of their arrays. On stretched vertical grids they also kept a factor of the layer thickness.
  Affects: entrainment and detrainment of vertical velocity, in every run.
- **The sub-grid tendency used by the Romps (2010) method was scaled wrongly**, and left out the fluxes at the surface and the model top.
  Affects: the Romps rates of total water, static energy and vertical velocity. Its mass rates are not affected.
- **The top level of the wetted fractions of `u` and `v` faces was never set**, and zeros were written out of bounds instead.
  Affects: the highest model level.
- **`ent3Dbin` had no effect.** The entrainment files followed `save3Dbin`.
- Wrong or uneven unit labels in the 3D entrainment files.

## Fixed: model

- **Pressure could turn to noise without an error** in runs with more subdomains in x than in y, and spread to all fields. It was seen on an elongated domain with 24 by 8 subdomains. Two MPI buffers in `pressure_big` shared memory, and they now have their own.
- **The initial noise could not be reproduced** with gfortran, which seeds its generator from the operating system. It now follows the new namelist variable `perturb_seed` and does not depend on the number of ranks.
- **The Thompson and P3 lookup tables** were read from `./RUNDATA` whatever `rundatadir` said.
- **A new run stopped** when its directory held a statistics file of an earlier attempt. That file is now renamed.

## Fixed: restart

- **Tracers were reset to zero.**
- **Entrainment fields were not saved**, so entrainment output after a restart started from wrong values.
- **A branch run (`nrestart = 2`) with RRTM** and without separate restart files looked for the wrong radiation file.
- **A run that died while writing could destroy its last good restart set.** The files of the model and of RRTM are now written under a temporary name and renamed together.

## Fixed: build

- **`Build` left out the entrainment module**, so the model could not be compiled with it.

## Changed

- **Sub-grid fluxes are no longer part of entrainment and detrainment.** The tetrahedral method follows the resolved fluxes only, as in Dawe and Austin (2011). Earlier versions added the sub-grid fluxes, and in other units.
  Affects: entrainment and detrainment of total water, static energy and vertical velocity. Mass is not affected.
- **The model can be built with Meson**, which replaces CMake. Schemes, grid and case are chosen at setup, and each build directory gets its own copy of the case. Like the CMake build, it compiles in double precision. See `README.md`.
- `Build` and `Makefile` are still there. To use them, edit `SRC/domain.f90` and `CaseName`, and copy or link the case directory from `case/` to the directory the model runs in. `Makefile` is written for the Intel compiler `ifort`. Its flags do not ask for double precision, so results differ from a Meson build.
- `CASE/` is now `case/`, and the case names are lowercase. `DOC/` is now `docs/`, and `UTIL/` is now `util/`.

## Before you upgrade

- **Restart files of earlier versions cannot be read.** Finish running jobs with the version they started with. With entrainment on, the new files are also about three times larger.
- Entrainment output is not comparable with earlier versions, because of the changes above.
