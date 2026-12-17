# UBC Repository for System for Atmospheric Modelling (SAM)

This repository contains the source code for the UBC-maintained version 6.11.8 of the System for Atmospheric Modelling (SAM; Kharioudinov and Randall, 2003), which includes the (updated) `entrainment` module from Dawe and Austin (2011a) and a number of updates and improvements. The `entrainment` module itself also includes a few changes and fixes from the original paper, most notably a fix for calculations of advective fluxes, and saturation vapour pressure.

The main goal of this repository is to keep track of the changes made to the original model (Kharioudinov and Randall, 2003). Furthermore, future changes will be better documented and maintained. This is useful as we plan to add a number of helper scripts that can streamline the model use, which will be frequently updated.

## Citation

If you use this repository in your work, you must cite Oh and Austin (2024):

> Oh, G., & Austin, P. H. (2024). Direct Entrainment as a Measure of Dilution. *Journal of the Atmospheric Sciences*, **81(10)**, 1783-1797, **[https://doi.org/10.1175/JAS-D-24-0018.1](https://doi.org/10.1175/JAS-D-24-0018.1)**

## Building with Meson

You need a Fortran compiler, MPI, NetCDF with its Fortran bindings, and Meson 1.1 or later.

```sh
meson setup build --native-file meson/default.ini
meson compile -C build
cd build && mpiexec -n 1 ./SAM
```

The schemes, the domain, the number of ranks and the case are options of the build (see `meson.options`). Put them in a file like `meson/bomex.ini`, or give them one by one, for example `-Dcase=rico`. The number of ranks for `mpiexec` is `nsubdomains_x` times `nsubdomains_y`.

The build directory is also where the model runs. It gets its own copy of the case, so edit the `prm` there, and the output directories. It can be anywhere, for example on scratch: `meson setup /scratch/run1 ~/sam-ubc --native-file ~/sam-ubc/meson/bomex.ini`.

NetCDF is found with `pkg-config` or `nf-config`. If neither works, give the install directories with `-Dnetcdf_dir=` and `-Dnetcdf_fortran_dir=`. On the clusters of the Digital Research Alliance of Canada, `module load gcc openmpi netcdf-fortran` is enough.

## Building with `Build` and `Makefile`

1. Set the domain in `SRC/domain.f90` and the name of the case in `CaseName`.
2. Choose the schemes and the scratch directory in `Build`, and the compiler and the NetCDF paths in `Makefile`.
3. Run `./Build`.
4. Copy or link the directory of the case to where the model runs, for example `ln -s case/bomex bomex`.

## References

Dawe, J. T., & Austin, P. H. (2011). Interpolation of LES cloud surfaces for use in direct calculations of entrainment and detrainment. *Monthly weather review*, **139(2)**, 444-456, **[https://doi.org/10.1175/2010MWR3473.1](https://doi.org/10.1175/2010MWR3473.1)**

Khairoutdinov, M. F., & Randall, D. A. (2003). Cloud Resolving Modeling of the ARM Summer 1997 IOP: Model Formulation, Results, Uncertainties, and Sensitivities. *Journal of the Atmospheric Sciences*, **60(4)**, 607–625, **[https://doi.org/10.1175/1520-0469(2003)060%3C);0607:crmota>2.0.co;2](https://doi.org/10.1175/1520-0469(2003)060<0607:CRMOTA>2.0.CO;2)**

Oh, G., & Austin, P. H. (2024). Direct Entrainment as a Measure of Dilution. *Journal of the Atmospheric Sciences*, **81(10)**, 1783-1797, **[https://doi.org/10.1175/JAS-D-24-0018.1](https://doi.org/10.1175/JAS-D-24-0018.1)**
