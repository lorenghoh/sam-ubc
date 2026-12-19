# System for Atmospheric Modeling (SAM), User's Guide

Version 6.11.8

Marat Khairoutdinov, marat.khairoutdinov@stonybrook.edu

Updated: August 5, 2022

> This is the guide to SAM 6.11.8 by Marat Khairoutdinov (copyright 1997-2022, see [`License`](../License)), converted from the original Word file and updated for the UBC version. The original is in [`v1.2.0`](https://github.com/lorenghoh/sam-ubc/tree/v1.2.0/docs). To see what was changed, compare this file with its first version in git.

The namelist variables are in [namelist.md](namelist.md).

**Versions.** The model carries three strings, all in `SRC/grid.f90`. `version` is the version of this repository, SAM-UBC: the header of the log prints it and every `.stat` file carries it. `sam_base_version` is the version of SAM the code is based on, 6.11.8. `restart_format` names the layout of the model's own records in the restart files. A run refuses restart files with another `restart_format`, and the string changes only when that layout changes, so a run can continue across versions that leave it alone.

**How a run ends.** A run that stops as asked, at `nstop` or when `nelapse` has run out, prints which of the two it was, then the line "Finished with SAM", and exits with code 0. A run that aborts ends on every processor at once and exits with code 1.

- [Introduction](#introduction)
- [Files and Directories](#files-and-directories)
- [Building executable](#building-executable)
  - [Step 1: Editing Build script](#step-1-editing-build-script)
  - [Step 2: Editing Makefile](#step-2-editing-makefile)
  - [Step 3: Editing SRC/domain.f90](#step-3-editing-srcdomainf90)
  - [Step 4: Compiling SAM](#step-4-compiling-sam)
- [Setting up a Case](#setting-up-a-case)
- [Tracers](#tracers)
- [Simplified Land Model (SLM)](#simplified-land-model-slm)

## Introduction

The System for Atmospheric Modeling (SAM) is a non-hydrostatic anelastic model that can be used to simulate cloudy atmospheres in a wide range of scales, from boundary-layer turbulence to hurricanes. It can be configured as a Large-Eddy Simulation (LES) model to study cloudy or cloud-free boundary layers, or as a Cloud-Resolving Model (CRM) to study deep convective clouds and meso-scale cloud systems. The SAM has been successfully ported to many different computing platforms including massively parallel supercomputers. This document provides a brief, but, hopefully, sufficient guide for a new user to compile, set-up a case, and run SAM. The details of theoretical formulation are given by Khairoutdinov and Randall (2003, *J. Atmos. Sci*., pp. 607-625). The SAM’s Fortran code, especially its dynamical core, mostly follows the paper, although there have been a few changes, bug fixes, and extensions introduced to the code over the years, most are not yet formally documented.

## Files and Directories

The directory SRC contains all the source-files of the model. The directories in `case/` (`arm0003`, `arm9707`, `bomex`, `gate`, `astex209`, `toga`, etc.) are so-called case-directories. Each case-directory contains files with initial and forcing data necessary to run a particular simulation case. A user can easily create new case-directories. The model looks for the case-directory in the directory it runs in. The file `CaseName`, also in that directory, sets the name of the current (run-time) case-directory.

There are two ways to build the model. With Meson, the model is built in and run from a build directory, which gets its own copy of the case-directory and its own `CaseName`. With Build, SAM executable is usually built in and run from the root directory with the output usually written elsewhere using symbolic links, and the case-directory has to be copied or linked to the root directory, for example with `ln -s case/bomex bomex`.

The file Build is the C-shell script used to build the SAM executable and create additional output directories as well as symbolic links. It sets up several environmental variables and calls a suitable version of the make-utility to compile the code. Note that despite presence of a Makefile, the make or gmake utility should not be directly used to compile SAM.

The `util` directory contains the source files to build utilities that convert the model output files into the netcdf files among other things. Unlike SAM, the make or gmake utilities should be used to compile many conversion utilities found in the `util/SRC` directory. Note that all SAM’s output produces files that can easily be converted to netcdf format using these utilities.

## Building executable

Building with Meson is described in the [README](../README.md#building-with-meson). In that case, the schemes, the domain and the case are options of the build, and the steps below are not needed.

In order to build the SAM executable with the Build script, the following steps are taken:

### Step 1: Editing Build script

If SAM is compiled for the first time on a particular computer, you need to edit the Build script to set a few environmental variables required for the compilation process.

First, the variable `SAM_SCR` should be defined. The SAM executable is always run from in the SAM root directory, which is usually located in a user’s home directory where it cannot be accidently erased by a scratch-disk sweeper. However, user home directories usually have quite limited disk space. Typically, on supercomputer systems, a user has access to a much larger ‘scratch’ disk space where the output is typically stored. The `SAM_SCR` variable points to that remote directory where all the output files generated by the model will be written. For example, the following line defines a directory with the same name as the SAM root directory in the scratch-disk directory /scratch/marat:

```sh
setenv SAM_SCR /scratch/marat/SAM6.9.1
```

It is always a good practice to use different output directories for different SAM home directories. When running on a personal computer or UNIX-cluster, the root directory can reside on a personal disk with sufficiently large space to write the model output. In that case, a user can set the `SAM_SCR` variable to point to the SAM root directory. Generally, an explicit path like ./ could be used; to be safe, the following line can be used to generate a full path (note the difference between Unix command-execution back-quote \` and strings quote ‘):

```sh
setenv SAM_SCR `pwd`
```

When the Build script is executed, the directory defined by the `SAM_SCR` variable is created, unless, of course, it already exists. Several subdirectories are also created. These subdirectories are OBJ, `OUT_STAT`, `OUT_2D`, `OUT_3D`, `OUT_MOMENTS`, `OUT_MOVIES`, and RESTART. In the case when the `SAM_SCR` variable points to a directory different from the SAM root directory, the corresponding symbolic links to the above subdirectories are created in the root directory.

The RESTART directory is used to store the files necessary for the model continuation of a previous run or a new branch run using earlier run. The OBJ is the directory where all the object files and dependency files are written. The `OUT_*` are the directories where the model output files are written. Each output directory contains specific groups of files:

- `OUT_STAT`: time-height horizontally averaged statistics;
- `OUT_2D`: 2D x-y fields;
- `OUT_3D`: 3D snapshots of various fields;
- `OUT_MOMENTS`: 3D fields of various statistics on degraded grid;
- `OUT_MOVIES`: files used for visualization and movies.

The variable `ADV_DIR` defines at the compile time which monotonic and positive definite scheme is used for advection of all scalars in the model. There are currently two choices, the original SAM’s advection scheme based on Smolarkiewicz’ MPDATA scheme with monotonic corrector, and a recently developed by one of the SAM users flux-corrected transport scheme ULTIMATE-MACHO based on 5<sup>th</sup>-order advection scheme (*Yamaguchi et al. 2011, Mon. Wea. Rev., pp 3248–3264*). The later scheme is expected to be less numerically diffusive than MPDATA, although there has been relatively little experience running SAM with that scheme since it became available starting with version 6.9. The computation expense of using either scheme is quite similar.

The variable `RAD_DIR` defines a specific radiation package that will be used at compile time. Currently, two radiation packages are supplied with SAM. These are the CAM3 radiation (directory `SRC/RAD_CAM`) and RRTM (directory `SRC/RAD_RRTM`) radiation packages. Both packages are exported from the NCAR Community Climate System Model (CCSM).

The variable `MICRO_DIR` defines a specific cloud-microphysics package that will be used at compile time. There are currently three choices for the cloud microphysics: 1) the original SAM’s single-moment microphysics (directory `SRC/MICRO_SAM1MOM`), 2) double-moment microphysics (Morrison et al. 2005; directory `SRC/MICRO_M2005`), directory `SRC/MICRO_THOM` (WRF’s Thompson microphysics), and 4) simple drizzle microphysics (directory `MICRO_DRIZZLE`), which is a simplified (drizzle only) version of Khairoutdinov and Kogan (2000) microphysics. Note that a user can easily develop his/her own or port some existing microphysics package using a microphysics-template directory `MICRO_TEMPLATE`. The choice of microphysics can significantly affect the wall-clock computer time because of different number of the microphysics prognostic variables. Transporting the microphysics variables using positive definite monotonic schemes can constitute main cost of running the model. The standard SAM1MOM microphysics is the least expensive option. The M2005 microphysics is the most comprehensive.

The variable `SGS_DIR` defines a subgrid-scale (unresolved) model used by SAM. The original SAM’s SGS closure based on 1.5-order closure (prognostic SGS turbulent kinetic energy (TKE) and the stationary form of it called the Smagorinsky scheme is in the `SRC/SGS_TKE` directory. Hopefully, in the future there will be more choices for the SGS model. Note that any user can easily develop his/her own or port some existing SGS package to SAM. The procedure is described in the template directory `SGS_TEMPLATE`.

Finally, the GNU-make utility command (gmake or gnumake) should be specified. It is also possible to use any make-utility other than GNU-make as long as it supports the VPATH environmental variable.

### Step 2: Editing Makefile

The Makefile supplied with the model has already been setup to compile on several platforms. If your platform is already supported, you would still need to check the corresponding subsection of the Makefile to see if the compiler names, options and library paths are correct.

If you don't see your platform in the Makefile, you would have to create your own subsection. Use other subsections as templates. To find out the name of your system that should be used in ifeq ($(PLATFORM),... statement, execute the `uname` command at the command prompt (if using UNIX-like system).

The Makefile doesn’t have any source-file names and dependencies hardcoded (imaging, people still do that even for well-known operational models!). Instead, all the file dependencies needed by the make are generated automatically using the scripts written in perl, which I shamelessly borrowed from the CCSM distribution and adopted for SAM (CCSM programmers are amazing!). Therefore, compilation process requires that your system has the Perl scripting enabled. By default, it is assumed that the Perl executable perl is located in the /usr/bin directory. If a directory other than /usr/bin is used in your system, you would need to edit the first lines of each perl-script to set the correct path. The scripts are located in `SRC/SCRIPT` directory. The automatic generation of file-dependencies means that you can add your own source files to SAM and they will be compiled and linked automatically!

If you successfully added a new platform subsection that compiles the model, please email your Makefile to the author, so that your platform’s Makefile additions are included in the future releases of the model, which would make life of future SAM users a bit easier.

### Step 3: Editing SRC/domain.f90

Before compiling SAM by running the Build script, you should set the dimensions of the computational grid set in the file `SRC/domain.f90`. The variables `nx_gl`, `ny_gl`, and `nz_gl` specify the domain sizes in x, y, and vertical z directions, respectively. When developing SAM, I consciously avoided dynamical allocation of arrays (I forgot the exact reason why, probably to aid compiler optimization of the code), so each SAM executable can run on a predefined grid only.

Because of particular Fast-Fourier-Transform subroutines, the horizontal domain dimensions `nx_gl` and `ny_gl` can only be the factors of 2, 3, and 5. For example, `nx_gl=240` is allowed (`240=2*2*2*2*3*5`), but `nx_gl=168` is not because of of the factors is 7 (`168=2*2*2*7*3`). The performance of the model may strongly depend on the choice of the domain dimensions because of issues like cache memory sizes, etc. It is, therefore, a good idea to test the model efficiency using several dimensions in a narrow range. Usually, the power-of-two dimensions, like 64, 128, 512, are the safest bet. If you set the YES3D variable to 0, the model will run as a 2-D model (x-z domain). In that case, you still need to set `ny_gl` and `nsubdomains_y` explicitly to 1. Don’t also forget to use high levels of compiler optimization, although carefully as compilers are notorious for inserting incorrectly optimized code. If the model crashes for unexplained reason or produces strange looking results, one of the first thing to do before plunging into debugging mode is to reduce optimization level or switch it off altogether to see if the model run normal. If it does, then compiler optimization bug is the likely culprit (it happens more often than you think).

The SAM uses the Message-Passing Interface (MPI) protocol to run on parallel computers. If your system has multiple processors or cores, and MPI library is available, the model is easily set up to run on multiple processors. Currently, there is no OpenMP support for multithreading, so SAM is a pure MPI model. For parallel runs, the model domain is divided into equally sized subdomains of the same height as the global domain, one subdomain per processor. The number of subdomains in x and y directions are given by the `nsubdomains_x` and `nsubdomains_y`, respectively, so that the total number of MPI processes equals to `nsubdomains_x`*`nsubdomains_y`. Of course, we assume one MPI process per each compute core.

The global domain dimensions `nx_gl` and `ny_gl` should be divisible without remainder by `nsubdomains_x` and `nsubdomains_y`, respectively. In a 3D run the pressure solver adds two rules, which are rarely a limit:

1. `nsubdomains_x` should not exceed `ny_gl`.
2. `nsubdomains_y` should not exceed the number of pressure levels.

This is the solver in `SRC/pressure_pencil.f90` (UBC), the default since version 1.3.0. It gives the same pressure as SAM's `pressure_big`, to the last bit, without that solver's rules. SAM's two solvers are kept and can be chosen with `pressure_solver` in the namelist. `pressure_big` needs a number of processors that divides `nx_gl` and does not exceed it, `nx_gl` divisible by `ny_gl`, and `nz_gl` divisible by (`nx_gl`/`ny_gl`): for a 512 x 512 x 64 grid it takes at most 512 processors. `pressure_orig` needs a number of pressure levels divisible by the number of processors. The 2-D version of SAM (don’t forget to set `yes3d` to 0 in that case) always uses `pressure_orig`, so there the number of levels should always be divisible by the total number of processors. For example, for 64 levels, you can use 4, 8, 32, and 64 processors, but not 20.

If `nsubdomains_x` and `nsubdomains_y` are *both* set to 1, the compiled code can be run as a serial job that is using a single processor (back to 80s!). The MPI is not used in this case, but the MPI libraries would still be linked as the model doesn’t use the C-preprocessor code-brackets and, therefore, there is no direct way to remove all the MPI related code during compilation. If a single-processor set-up is used and there are no MPI libraries installed, you could avoid that compilation problem by replacing `task_util_MPI.f90` with `task_util_NOMPI.f90` (both files found in SRC directory). (The automated dependency-builder script for the make procedure looks only at the files that end with .f, .f90,.f95, and .c. Therefore, to avoid compilation of `task_util_MPI.f90` together with `task_util_NOMPI.f90`, you should change its extension .f90 to, for instance .f9000, like `task_util_MPI`.f9000, while `task_util_NOMPI`.f9000 should be renamed to `task_util_NOMPI.f90`.)

Finally, `domain.f90` also sets the number of tracer arrays `ntracers`. If you don’t want to transport any tracers around, just leave `ntracers = 0` .

### Step 4: Compiling SAM

After the first three steps are completed, it is time to compile the code. Just run the edited Build script by executing

```sh
> Build
```

or, if failed and using csh or tcsh, by

```sh
> csh Build
```

The long name of the executable is to provide an easy way of making sure that the desirable advection scheme, radiation and microphysics packages are used at the run-time.

By default, Build compiles SAM as a single-precision (4-byte real), while Meson compiles it in double precision; however, it can be safely run in double precision mode (8-byte real) by specifying compiler option to set the default size of real to 8 bytes. Regardless of the choice, all the output files will still be written using real 4-byte numbers.

The executable should be run using exactly the number of processors implied by the `SRC/domain.f90` file. For example, if `nsubdomains_x = 2` and `nsubdomains_y = 4`, then the number of the requested processors should always be equal to 8. On a system that uses mpirun to launch parallel jobs, the command would be similar to

```sh
> mpirun -np 8 SAM_RAD_CAM_MICRO_SAM1MOM
```

To run in the background rather than interactively and using a file for the printout (e.g., with the name out) instead of a terminal, you could use a slightly expanded command:

```sh
> mpirun -np 8 SAM_RAD_CAM_MICRO_SAM1MOM < dev/null > out &
```

There are other ways of launching parallel jobs, for example batch systems. However, these issues are system dependent and, therefore, are beyond the scope of this document.

We are almost done. But before you run the model, you need to specify the CASE!

## Setting up a Case

To choose a case, you need to edit the `CaseName` file, which simply contains the name of the corresponding case-directory. Each case-directory should always contain the following files in ASCII format:

- `prm`: the file containing the namelists for the model parameters. The namelist variables are listed in [namelist.md](namelist.md).
- `snd`: the file containing the soundings that are used to specify initial sounding, and, in the absence of the `lsf` file, the soundings that the model solution can be nudged to. The `snd` file contains soundings for several time points. The variables are height and/or pressure, potential temperature, water vapor mixing ratio, and zonal and meridional velocity components. The model will use linear interpolation in time and in the vertical to produce the initial sounding; therefore, minimum two time samples are needed. If only one sounding is available, still, the `snd` file should contain at least two identical soundings separated in time for the model to initialize correctly (see the BOMEX case, for example).

While the files above are absolutely essential to run SAM, the following files are optional in the sense that, in principle, the model can be configured to run without them:

- `grd`: specifies the vertical grid unless `doconstdz=.true.`, in which case the constant `dz` vertical grid step is set by the namelist PARAMETERS. The model uses Arakawa –C staggered grid. The file contains the height of scalar mid-levels (in meters), not interface levels, starting from the levels near the surface. The surface is the first interface level; hence, the first mid-level scalar level is between the surface and second interface levels. Note that `grd` file specifies mid-levels only. The interface levels will be computed automatically. If you want to specify vertical grid that consists of the layers of the same thickness, say, 10 m, then the `grd` file would contain the following heights:

```
5.
15.
25.
```

You don’t have to specify all levels implied by the `nz_gl`. though. The algorithm will continue building the grid levels above the last one specified in the `grd` file assuming the grid spacing between two last specified levels to be the spacing between all the grid levels above.

- `lsf`: large-scale forcing file. It specifies the large-scale temperature and vapor tendencies, as well as large-scale wind that simulated mean wind may be nudged (relaxed) to. To use that file, the `prm` file should set `dolargescale=.true.`
- `sfc`: contains the time evolution of prescribed SST, and surface fluxes. To use that file, the `prm` file should set `dosfcforcing=.true.`
- `rad`: prescribed radiation heating rates. To use that file, the `prm` file should set `doradforcing=.true.`

> **Important note**: starting from SAM 6.7, there is an alternative way of setting the case, that is using a standard NCAR SCAM’s (CAM single-column model) input file in netcdf format. See `doscamiopdata` namelist parameter. Also, note that starting from version 10, lst data file has been moved to RUNDATA directory and should not be edited.

## Tracers

Starting from version 6.4, one can add arbitrary number of tracers to be transported in the domain. The tracer physics can also be added. First, one needs to specify the number of tracers `ntracers` in `domain.f90`. A minimal tracer interface can be found in module `tracers.f90` . What is guaranteed by the code is that the tracers will be advected and mixed around the domain automatically. The user only needs to supply initialization code, surface fluxes if different than zero, and physics code that describes the change in tracers due to some processes. The code also will output the horizontally averaged statistics with the names of tracers as TR01, TR02, etc. Again, only a generic interface is provided, and it is a user who should insert a specific code except for advection and SGS diffusion which is done automatically. In order to do tracers, don’t forget to set `dotracers = .true.` in the namelist-file `prm`.

## Simplified Land Model (SLM)

The theoretical formulation of SLM follows the paper by Lee and Khairoutdinov, 2015: Simplified Land Model (SLM) for use in cloud resolving models: Formulation and evaluation. *J. Adv. Model. Earth Syst*., 07, doi: 10.1002/2014MS000419. SLM files can be found in the directory `SRC/SLM`.

The model uses one layer of vegetation over interactive soil. It supports 17 classes of land cover or landtypes as defined by the International Geosphere–Biosphere Programme (IGBP) classification. The landtypes are

- 0: water
- 1: evergreen needleaf forest
- 2: evergreen broadleaf forest
- 3: deciduous needleaf forest
- 4: deciduous broadleaf forest
- 5: mixed forest
- 6: closed shrublands
- 7: open shrublands
- 8: woody savannas
- 9: savannas
- 10: grasslands
- 11: permanent wetlands
- 12: croplands
- 13: urban
- 14: croplands/natural mozaics
- 15: snow/ice
- 16: baresoil

Here is the link to details of landtypes: http://www.eomf.ou.edu/static/IGBP.pdf

A landtype index in each surface grid point automatically defines the parameters of vegetation, such as visible and near-infrared albedos, canopy roughness length, root parameters, stomata resistance parameters, basal area index, IR emissivity, displacement height, etc. None of these parameters need to be specified by hand. The only vegetation parameter that needs to be specified in addition to the landtype is the Leaf Area Index (LAI). Note that some landtypes do not require LAI, such as landtypes 0, 11, 13, 15 and 16. Other landtypes do require explicit specification of LAI to work correctly. The LAI cannot be generally defined by the choice of landtype as it depends on place and season.

In order to activate the SLM, both flags, LAND and SLM, need to be set to true in the namelist PARAMETERS. In the case when SLM flag is not set to true, a simple land model, similar to the one found in previous versions of SAM, will be used.

The land surface can be set-up using two methods. When the whole model domain is covered by land with a single landtype, that landtype can be set by a namelist variable `landtype0` in [namelist SLM](namelist.md#namelist-slm). Also, when the chosen landtype needs a value of LAI (see above), the horizontally uniform LAI can be set by the namelist parameter `LAI0`.

The second method is a bit more elaborate, but it allows one to setup a horizontally inhomogeneous surface, with different landtypes in any arbitrary configuration, and also islands and lakes. For example, one can set patches of evergreen broadleaf forest surrounded by croplands, lakes, etc, and even glaciers. All it takes is to supply a binary landtype-map file. The file should be prepared using fortran and the following statements:

```fortran
integer landtypemap(nx_gl,ny_gl)
open(1,file=landtype-map-filename, form='unformatted')
write(1) nx_gl
write(1) ny_gl
write(1) landtypemap(1:nx_gl,1:ny_gl)
close (1)
```

where landtypemap is an integer array with values from 0 to 16 corresponding to IGBP landtypes, and `nx_gl`, `ny_gl` are the global horizontal grid sizes consistent with sizes set in `domain.f90`. The corresponding LAI map should be consistent with the landtype map in terms of position in space. It can be specified similarly to the landtype map using the following statements:

```fortran
real(4) LAImap(nx_gl,ny_gl)
open(1,file=LAImap-filename, form='unformatted')
write(1) nx_gl
write(1) ny_gl
write(1) LAImap(1:nx_gl,1:ny_gl)
close (1)
```

Note that the type of LAImap array should be of fortran type real(4), while the landtypemask array should be of fortran type integer.

If one needs an island or islands with one specific landtype and a single LAI, then the namelist parameter `LAI0` can be used rather than the LAI map file.

In order to tell SAM that landtype and LAI map files should be read instead of simple parameters `landtype0` and `LAI0`, the corresponding `readlandtype` and `readLAI` namelist flags should be set to true.

The SLM is driven by the incoming radiation; therefore, the SLM needs the interactive radiation activated by `dolongwave` and `doshortwave` set to true in namelist PARAMETERS. Also, no perpetual sun (`doperpetual=.true.`) is allowed in that case.

The SLM also has an interactive soil model. The soil is composed of `nsoil` layers. The `nsoil` is hardcoded in the file `slm_vars.f90` (currently 9). However, the vertical soil layer thicknesses are not hardcoded, but need to be specified by the file `soil`, which should be present in any case-directory, which uses SLM. Besides the soil layer thicknesses (in the order from soil surface to bottom), the file `soil` specifies initial profiles of soil temperature, soil wetness (from 0 to 1, with 1 corresponding to the maximum moisture holding capacity, or field capacity of soil), sand and clay content in percent, and also the soil relaxation factor, which controls the nudging of the soil prognostic temperature and wetness to initial profile if one wants to minimize the ‘climate drift’ from desired state. The clay and send contents are needed to compute the soil hydrological properties. A sample of the soil file can be found in RCELAND directory.

There is a way to overwrite the initial soil temperature and wetness profiles set in file `soil` by using `st0` and `sw0` namelist parameters. The profiles will be uniform with height. Note that the ocean temperature is set separately, as before, that is outside of SLM.

While the soil layer thicknesses are defined only by the file `soil`, and cannot be overwritten by any other method, the other parameters (except for forcing factors) in that file can be overwritten using the variables in namelist SLM. Note though that in that case, the soil parameters will be constant with depth. See the [namelist SLM](namelist.md#namelist-slm) for further details.

In the current version, the SLM does not write any statistics to `*.stat` files. The only output is written to 2D files in `OUT_2D` directory. Note that the temperature and wetness of all soil layers are also written to the 2D output file as separate fields for each layer. As the result, the SLM writes quite a few 2D fields to the ouput, so expect the size of 2D output files written by SAM run with SLM to increase significantly compared to a SAM run without SLM.
