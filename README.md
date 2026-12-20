# UBC Repository for System for Atmospheric Modelling (SAM-UBC)

This is an actively maintained repository for the UBC version of the System for Atmospheric Modelling (SAM; Khairoutdinov and Randall, 2003).

This repository includes the `entrainment` module used for the direct calculation of entrainment and detrainment rates. The `entrainment` module was initially developed by Dawe and Austin (2011) and there have been a number of improvements, most notably a fix for calculations of advective fluxes, and saturation vapour pressure (Oh and Austin, 2024).

The main goal of this repository is to keep track of the changes made to the original model (Khairoutdinov and Randall, 2003). The repository is based on version 6.11.8 of SAM, but starting with version 1.3.0, we are making changes to SAM's internals. Changes are now listed for each version in `docs/`.

The [SAM User's Guide](docs/guide.md) describes how to set up and run a case, and [all namelist variables](docs/namelist.md) are listed separately.

## Citation

If you use this repository in your work, do not forget to reference Oh and Austin (2024):

> Oh, G., & Austin, P. H. (2024). Direct Entrainment as a Measure of Dilution. *Journal of the Atmospheric Sciences*, **81(10)**, 1783-1797, **[https://doi.org/10.1175/JAS-D-24-0018.1](https://doi.org/10.1175/JAS-D-24-0018.1)**

## Building with Meson

[Meson](https://mesonbuild.com) is the program that finds the compiler and the libraries and builds the model. Building takes two steps. `meson setup` makes a new directory, the build directory, for one configuration of the model, and `meson compile` compiles the model in it. The model then also runs in that directory.

### What you need

- a Fortran compiler (tested with gfortran),
- MPI,
- NetCDF with its Fortran bindings (often a separate package called `netcdf-fortran`),
- Meson 1.1 or later, and Ninja. Both can be installed with `pip install meson ninja`.

### A first build

These commands build and run a very small BOMEX case on one processor, to see that everything works. Run them in the directory of this repository:

```sh
meson setup build --native-file meson/default.ini   # make the directory build/
meson compile -C build                              # compile the model in it
cd build
mpiexec -n 1 ./SAM                                  # run the model
```

The case runs for 9 hours of model time (32400 steps), so you may want to stop it early. To make it shorter, change `nstop` in `build/bomex/prm` before you run it.

### Choosing the case, the domain and the schemes

These are fixed when the model is compiled, so they are chosen at `meson setup`. The easiest way is a configuration file. Copy one from `meson/` and edit it:

```ini
[project options]
case = 'bomex'            # a directory in case/
micro_scheme = 'M2005'    # microphysics: M2005, SAM1MOM, THOM, DRIZZLE or P3
rad_scheme = 'RRTM'       # radiation: RRTM, CAM or DUMMY
adv_scheme = 'MPDATA'     # scalar advection: MPDATA or UM5
sgs_scheme = 'TKE'        # sub-grid turbulence

nx_gl = 1536              # grid points of the whole domain in x, y and z
ny_gl = 512
nz_gl = 256
nsubdomains_x = 48        # the domain is split into 48 x 8 parts,
nsubdomains_y = 8         # one for each MPI process
```

Then give your file to `meson setup`, with a name for the new build directory:

```sh
meson setup build-large --native-file meson/my-run.ini
meson compile -C build-large
cd build-large
mpiexec -n 384 ./SAM      # 48 x 8 = 384 processes
```

The number of processes has to be `nsubdomains_x` times `nsubdomains_y`. `nx_gl` and `ny_gl` have to be divisible by `nsubdomains_x` and `nsubdomains_y`. Since version 1.3.0 the pressure solver sets no other limit in practice: `nsubdomains_x` may not exceed `ny_gl`, and `nsubdomains_y` may not exceed the number of levels. All options are described in `meson.options`. To change one later, use `meson configure` and compile again, for example `meson configure build -Dnx_gl=64`. The configuration file is only read when the directory is made.

### What is in the build directory

- `SAM`, the model.
- A copy of the case, for example `bomex/`. **Edit the settings of your run there**, in `bomex/prm`. The original in `case/` does not change, and each build directory can have its own settings.
- `OUT_STAT/`, `OUT_2D/`, `OUT_3D/` and `RESTART/`, where the model writes its output.

The output can be large. The build directory does not have to be inside the repository, so you can put it on a scratch disk. Give `meson setup` the new directory first and the repository second:

```sh
meson setup /scratch/me/my-run ~/sam-ubc --native-file ~/sam-ubc/meson/my-run.ini
```

### If something goes wrong

- **NetCDF is not found.** Meson looks for it with `pkg-config` and `nf-config`. If both fail, say where it is installed: `-Dnetcdf_dir=/path/to/netcdf -Dnetcdf_fortran_dir=/path/to/netcdf-fortran`.
- **The last step of the build fails with "relocation" errors.** The part of the domain on one process needs more than 2 GB. Use more processes or a smaller domain.

## References

Dawe, J. T., & Austin, P. H. (2011). Interpolation of LES cloud surfaces for use in direct calculations of entrainment and detrainment. *Monthly weather review*, **139(2)**, 444-456, **[https://doi.org/10.1175/2010MWR3473.1](https://doi.org/10.1175/2010MWR3473.1)**

Khairoutdinov, M. F., & Randall, D. A. (2003). Cloud Resolving Modeling of the ARM Summer 1997 IOP: Model Formulation, Results, Uncertainties, and Sensitivities. *Journal of the Atmospheric Sciences*, **60(4)**, 607–625, **[https://doi.org/10.1175/1520-0469(2003)060&lt;0607:CRMOTA&gt;2.0.CO;2](https://doi.org/10.1175/1520-0469(2003)060%3C0607:CRMOTA%3E2.0.CO;2)**

Oh, G., & Austin, P. H. (2024). Direct Entrainment as a Measure of Dilution. *Journal of the Atmospheric Sciences*, **81(10)**, 1783-1797, **[https://doi.org/10.1175/JAS-D-24-0018.1](https://doi.org/10.1175/JAS-D-24-0018.1)**
