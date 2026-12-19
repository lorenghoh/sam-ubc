# Namelist variables

> Converted from the SAM 6.11.8 User's Guide by Marat Khairoutdinov and updated for the UBC version (see the note in [guide.md](guide.md)). Variables marked "UBC" are not in the original model.

File `prm` contains the namelist variables that control the model execution and also set some physical parameters. The parameters in PARAMETERS namelist as well as their default values can be found in `SRC/params.f90` and `SRC/grid.f90` files. There are also separate namelists in microphysics modules.

- [Namelist PARAMETERS](#namelist-parameters)
  - [Run controls](#run-controls)
  - [Output controls](#output-controls)
  - [Physics controls](#physics-controls)
  - [Initialization of motion](#initialization-of-motion)
  - [Entrainment (UBC)](#entrainment-ubc)
- [Namelist MICRO_M2005](#namelist-micro_m2005)
- [Namelist MICRO_THOMPSON](#namelist-micro_thompson)
- [Namelist SGS_TKE](#namelist-sgs_tke)
- [Namelist MICRO_P3](#namelist-micro_p3)
- [Namelist MICRO_DRIZZLE](#namelist-micro_drizzle)
- [Namelist MOVIES](#namelist-movies)
- [Namelist SLM](#namelist-slm)

## Namelist PARAMETERS

### Run controls

- `caseid`: the run identifying name. All the names of output files will contain this string. Put as much information as possible into this string for easy identification of output files later.

  Example: `caseid ='128x128x112_80m_40m_2s_LES'`

- `nrestart`: run type
  - `nrestart = 0`: initial run
  - `nrestart = 1`: restart (continue) previous run; the namelist parameters will be ignored except for `nstop`, `nprint`, `nstat`, and `nstatfrq`, and 2D and 3D output parameters
  - `nrestart = 2`: branch restart; the run will restart using restart files from another run. You need to specify both the `case_restart` and `caseid_restart`. The namelist parameters and forcing fields will be overwritten. Basically, this is a way to start a new run from already spun-up model run.

Freshly written restart files will overwrite older restart-files. They are written under a temporary name first and then renamed, so a run that dies while writing leaves the older files as they were. For very expensive long runs, it is still advisable to back-up the restart files before each restart. If a new run (`nrestart=0`) finds a `*.stat` file with the same name, that file is renamed with the date and time. Existing files in `OUT_2D` can still stop a new run, and existing 3D snapshots in `OUT_3D` with the same name are overwritten, so use a new `caseid` for a new run.

- `caseid_restart`: the branch-root identification `caseid` for branch restart
- `case_restart`: the branch-root identification case (case directory name) for branch restart. Note that both `case_restart` and `caseid_restart` should be specified
- `restart_sep`: if `.true.`, a separate restart file for each MPI task will be written. By default (`restart_sep=.false.`), the serial restart files are written (as if he model is run on a serial computer rather than parallel). If very large domain is chosen to run using massive number of processors, and the size of the serial restart files could be too for a file system or mass-storage systems. Also, writing one large restart file from the MPI task 0 when many processors are used can be quite a communication bottleneck in the overall performance and hence should be avoided. Writing a separate restart file for each MPI task is the solution.
- `nrestart_skip`: skip writing restart files `nrestart_skip` times. By default (`nrestart_skip=0`), the restart files will be written every time the horizontally mean statistics file is updated (see `nstat` parameter); however, it may be inefficient (slow) if the statistics file (written to `OUT_STAT` directory) is written often and the domain is large. Therefore, this parameters allows one to skip writing the restart files. For example, `nrestart_skip=11` will write the restart every 12<sup>th</sup> time the statistics file is written. At the end of the run, the restart will be always written regardless of the value of this parameter.
- `nstop`: maximum number of time steps to complete the case. This is a required parameter. Note that `nstop` is not written to the restart file, so it can be changed before each restart. Therefore, this parameter should always be present in the namelist.
- `nelapse`: optional parameter to set the elapsed time (in time steps) to run before stopping (optional parameter). Convenient for automatic job resubmission on computers that have CPU time limit. After computing `nelapse` time steps, the model stops gracefully after saving the restart files.
- `nelapsemin`: stops the run cleanly before the time limit of its job. At the end of each statistics interval (every `nstat` steps) the model compares the wall time since its start with `nelapsemin` minutes. If another interval would not fit, taking twice the time of the last one, the run writes its restart files and ends with exit code 0. Continue it with `nrestart = 1`. The writing of the restart files is not counted, so leave room for it: for a job limit of 12 hours, 690 or less. The run stops only at the end of a statistics interval. (From the University of Washington version of SAM. Before version 1.3.0 it was read here and had no effect.)
- `day0`: The initial calendar day of the run. This time will be used for interpolation of the initial sounding read from `snd` file. Also, the current model time during the run will be computed using `day0`. Remember that the solar radiation depends on the current calendar day. If solar radiation is prescribed, `day0` can be set to 0 as the absolute value of the calendar day becomes in that case unimportant.
- `ncycle_max`: number of maximum divisions of main timestep (see `dt`)

### Output controls

The following set of namelist parameters control the way the output files are written. Remember that they all will be written into the appropriate `OUT_*` directory.

In addition to the horizontally averaged statistics, the model can optionally output the snapshots of 3-D fields (2-D fields in the case of 2-D model), as well as the snapshots of 2-D x-y fields (1-D x fields in the case of 2-D model). For the list of the variables written in these files check the `SRC/write_fields3D.f90` and `SRC/write_fields2D.f90` files.

By default, to save storage space, since some of the files can be quite bulky, the data is written in compressed form using 2-byte integers. However, there is an option to write using floating point format, which would take 4 bytes per each element of the output. In either case, the datasets can be converted into the NETCDF files using the conversion utilities found in `util` directory.

- `nprint`: frequency of short printouts (in time steps) performed during the execution. By default, the printing is done to the standard output. The printouts contain minimum and maximum values of various fields among some other information. The important number to watch here is the max and min values of the mass divergence (variable div), which is theoretically zero for anelastic model. As long as the absolute maximum of the divergence doesn’t exceed 1e-7, there is no reason for concern. However, if that number is larger, or significantly larger than, say, 1.e-4, something is wrong and the model should not be running. Check the correctness of the domain dimensions to see if they have legal size. Also, sometimes, certain set of compiler options can produce erroneous code, try to compile with other smaller optimization or with no optimization at all, and see if the divergence in a new run is within the acceptable limits.
- `nstat`: number of time steps used for averaging the statistics output. Note that the restart files will be written every `nstat` steps unless `nrestart_skip` is set.
- `nstatfrq`: number of samples collected over the `nstat` steps.

Example: you use 10 sec time step, and the statistics should be computed and averaged over one hour intervals, collecting samples separated by 2 minutes. Then, you will need to set

```
nstat = 360
nstatfrq = 30
```

- `doSAMconditionals`: if `.true.`, core (suffix: COR) and downdraft core (suffix: CDN) averages will be outputted to `*.stat` file. Note that the number of fields can be quite large and would increase the stat-file size considerably.
- `dosatupdnconditionals`: if `.true.`, cloudy updraft (suffix: SUP), cloudy downdraft (suffix: SDN) and cloud-free (suffix: ENV for environment) averages will also be output tp `*.stat` file. The threshold for cloud is 10^(-5) kg/kg, so that there may be small amounts of cloud water and ice in the environmental air. Note that the number of fields can be quite large and would increase the stat-file size considerably.
- `doisccp`: if `.true.`, ISCCP satellite simulator will be on and a `*.isccp` file containing the isccp histograms (if `dosimfilesout=.true.`) will be written in `OUT_STAT` directory as well as several bulk statistics into the `*.stat` file. The file can be converted into netcdf format with `isccp2nc` utility found in `util`.
- `domodis`: if `.true.`, MODIS satellite simulator will be on and a `*.modis` file containing the isccp histograms (if `dosimfilesout=.true.`) will be written in `OUT_STAT` directory as well as several bulk statistics into the `*.stat` file
- `domisr`: if `.true.`, MISR satellite simulator will be on and a `*.misr` file containing the isccp histograms (if `dosimfilesout=.true.`) will be written in `OUT_STAT` directory as well as several bulk statistics into the `*.stat` file
- `dosimfilesout`: if `.true.`, the satellite simulators’ histograms will be outputted into separate files written in `OUT_STAT` directory.
- `output_sep`: if `.true.`, all the 2D and 3D output will be written separately for each MPI process, that is separately for each subdomain. This is done for speed when massively parallel computers are used to avoid communication bottleneck. Each 2D and 3D file for each subdomain will be appended with the underscore and the rank (index) of the subdomain that wrote it. So, if running on 2048 processors, 2048 times as many files will be written. The files should be glued together after the run using some a suitable utility found in `util` directory (for example, `com3D_sep2one` for `*.com3D` files).

The following parameters control writing 2-D information (1-D in case of 2-D model). Those are horizontal fields (x,y). Note that by default the time samples will be appended to each other in the same file. In the case of compressed data, the file extension will be `.2Dcom`, in the case of binary output - `.2Dbin`. By default, the compressed 2-byte output will be used. You could postprocess these files into netcdf format using 2Dcom2nc and 2Dbin2nc utilities, respectively, found in `util` directory.

- `nsave2D`: sampling period of 2D fields in model steps. The fields will be averaged over that sampling period if `save2Davg=.true.`; otherwise, the saved fields will be snapshots at the end of each sampling period
- `nsave2Dstart`: the time step to start sampling 2D data data. If this time step is larger than the `nstop` parameter, 2-D output files will never be written.
- `nsave2Dend`: the time step to finish sampling 2-D data. No 2D data will be sampled after the time step larger than `nsave2Dend`.
- `save2Dbin`: if `.true.`, the output will be saved as floating-point binary.
- `save2Dsep`: if `.true.`, each 2-D horizonatal snapshot or sampling period average will be saved into a separate file.
- `save2Davg`: if `.true.`, each 2-D field will be averaged over sampling period. Otherwise, the snapshots collected at the very end of the sampling period will be written.
- `dogzip2D`: if true, the output file will be further compressed using gzip utility (can be very slow for very big files; the model will be standing by waiting for the compression to finish)

The following parameters control writing the snapshots of the 3-D fields. They are similar to 2-D parameters with the exception that the 3-D data will always be written as a snapshot, one per file, so no time averaging is done. The files will contain the time-step stamp in their name. In the case of 2-byte compressed data, the file extension will be `.com3D`, in the case of binary output - `.bin3D`. The files can be postprocessed into netcdf format using com3D2nc (com2D2nc) and bin3D2nc (bin2D2nc) utilities, respectively, found in `util` directory. By default, the 2-byte compression will be used.

- `nsave3D`: frequency of writing 3D snapshots in time steps.
- `nsave3Dstart`: the time step to start writing 3D snapshots. If this timestep is larger than the `nstop` parameter, no 3-D output will be written.
- `nsave3Dend`: the time step to finish writing 3-D snapshots. No data will be written after the time step larger than `nsave3Dend`.
- `save3Dbin`: if `.true.`, the output will be saved in the binary format.
- `qnsave3D`: 3D snapshots are written only if the largest cloud water or cloud ice in the domain is at least this value (kg/kg). Default is 0.
- `rad3Dout`: if `.true.`, the effective radii of cloud water and cloud ice are added to the 3D snapshots when the radiation uses them.
- `save3Dsep`: if `.true.`, each 3-D snapshot will be saved into separate file. Always true for 3-D model output; however, for 2D runs, the x-z snapshots will be saved to a single file unless using this parameter.
- `dogzip3D`: if true the output file will be further compressed using gzip utility (can be very slow for very big files)

The following parameters control saving the 3-D moment-statistics fields. The fields will be averaged to a coarser grid as specified by the `navgmom_x` and `navgmom_y` variables set in `domain.f90`.

The data will represent snapshots of fields, so no time averaging is done. The files will contain the time step stamp in their name. In the case of compressed data, the file extension will be `.com3D`, in the case of binary output - `.bin3D`. If the 2-D snapshots are appended into one file, the extensions will be .com2D and bin2D respectively. You could postprocess the files into the NETCDF file using com3D2nc (com2D2nc) and bin3D2nc (bin2D2nc) utilities, respectively, found in `util` directory.

- `nstatmom`: frequency of writing (steps).
- `nstatmomstart`: the time step to start sampling moment statistics. If this timestep is larger than the `nstop` parameter, no stat-moment output file will be written.
- `nstatmomend`: the time step to finish saving stat-moment data. No data will be written after the time step larger than `nstatmomend`.
- `savemombin`: if `.true.`, the output will not be compressed, but rather will be saved in the binary format.
- `savemomsep`: each 3-D snapshot will be saved into separate file. Always true for 3-D model output; however, for 2D runs, the x-z snapshots can be saved to a single file using this parameter.

The following parameters control saving 1-byte data used for animations (movies). All movie files for separately for several 2-D (x-y) fields are written into `OUT_MOVIES` directory. The code can be found in `movies.f90`. The compression uses the field limits set by namelist MOVIES. Note that each processor writes its own movie file, which then need to be glued together. There is a utility called `glue_movie_raw` in `util` directory that can glue together all these files and produces a single RAW format `*.raw` file for each 2-D field. One can convert the `*.raw` file into animated gif-movie using Image Magick convert command like:

```sh
convert  -depth 8 -size nx_gl x ny_gl file.raw file.gif
```

where `nx_gl` and `ny_gl` are the domain sizes in x and y. You could also convert the raw file into video file in some format rather than to animated-gif, but it is beyond the scope of this document and vast internet resources on the subject exist.

The movie creation is controlled by the following namelist parameters:

- `nmovie`: frequency of saving (time steps).
- `nmoviestart`: the time step to start saving moment statistics. If this timestep is large than the `nstop` parameter, no stat-moment output file will be written.
- `nmovieend`: the time step to finish saving stat-moment data. No data will be appended after the time step larger than `nmovieend`.

### Physics controls

- `dx`: constant horizontal grid spacing (in m) in the x direction (West-East).
- `dy`: constant horizontal grid spacing (in m) in the y direction (South-North).
- `ug`, `vg`: velocity of the domain’s drift in x and y direction (m/s). The model computes the winds relative to it. Default is 0.
- `dz`: constant vertical grid spacing (in m). Works only in pair with the `doconstdz=.true.`; Otherwise, the vertical grid is set by the `grd` file.
- `doconstdz`: if `.true.`, the vertical grid step is constant and set by the variable `dz`; no `grd` file is then needed to run the case.
- `dt`: time step (in seconds). When setting `dt`, try to set it such that the anticipated maximum advective Courant number is not above 0.5. The dynamical core uses Adams-Bashforth time scheme with variable time step, so in the event of high Courant number the time step will be automatically divided by 2, so the time step will be subcycled twice, which adds to the expense. If halving the time step is still not enough to keep the model linearly stable, the time step will be further divided by two. This process will be repeated until maximum set by `ncycle_max` parameter. At that point, the model is likely unstable, and the run will abort. It is also possible that rather than blaming the model, it is you who chose `dt` to be too large, so the model easily ends up dividing it more than `ncycle_max` times when strong updrafts or hurricane winds develop.
- `LES` (retired starting from v 6.11.3): if `.true.`, the model is run as a traditional LES (Large-Eddy Simulation Mode), that is the surface fluxes will be computed assuming the horizontally average values of velocity and scalars, that is the same value of the surface flux is applied everywhere in the domain. Also, unlike CRM, in LES mode, the cloud is diagnosed as cloud condensate higher than 0. Also, the updraft core is diagnosed as being positively buoyant.
- `CRM` (retired starting from v 6.11.3): if `.true.`, the model is run as a CRM (Cloud-Resolving Model), so that the surface fluxes computed using local values of wind and scalars. Also, unlike LES, in CRM model the cloud is diagnosed as cloud condensate higher than 1% of local supersaturation with respect to water. Also, the updraft core is diagnosed differently as vertical velocity exceeding 1 m/s regardless of buoyancy.
- `LES_S`: if `.true.` collect cloud and core statistics typical for GCSS PBL cloud cases, that is ql>0 and updraft core is defined not using vertical velocity. If `.false.`, use criteria typical for deep convection cases, such as cloud cell when qc+qi>0.01*qsat, and core requires w>1m/s. Default `.true.`
- `LAND`: if `.true.`, the surface is the land. The soilwetness parameter can also be set (it is swamp by default). Starting from SAM6.11, there is a comprehensive land model, SLM, which is activated by setting `SLM=.true.` flag (see a corresponding section of this Guide fro more details.) The value of prescribed effective radius over the land is about 8 mkm.
- `SLM`: flag to switch on the Simplified Land Model (SLM). Note that LAND has also to be set to `.true.`
- `soil_wetness`: parameter that controls the relative ‘wetness’ of the soil with 0 meaning bare soil (no moisture) and 1 completely saturated soil (swamp). Used only when `SLM=.false.`
- `z0`: surface roughness length for the land (m). Used only when `SLM=.false.`
- `OCEAN`: if `.true.`, the surface is the ocean. The value of prescribed effective radius over the ocean is about 14 mkm.
- `dowallx`: if `.true.`, solid walls will be used as domain boundaries in x direction rather than periodical boundaries.
- `dowally`: if `.true.`, solid walls will be used as domain boundaries in y direction rather than periodical boundaries. Useful when varying Coriolis parameter in meridional direction (in y) is used as periodical conditions in that case don’t make sense (see `dofplane` and dobetaplane).
- `rundatadir`: path to the directory that contains the internal data necessary for running SAM; by default, these datasets are found in RUNDATA directory in SAM’s root directory.
- `dosgs`: if `.true.`, do subgrid-scale (SGS) parameterization.
- `dodamping`: if `.true.`, damp gravity waves at the domain top
- `doupperbound`: if `.true.`, maintain the temp and vapor gradient at the domain top
- `docloud`: if `.true.`, allow cloud formation
- `docolumn`: if `.true.`, buoyancy, pressure and the advection of momentum are switched off, so each column runs on its own motion.
- `doprecip`: if `.true.`, allow precipitation
- `longitude0`: longituide (degrees); negative for west and positive for east from the Greenwich meridian
- `latitude0`: latitude (degrees); positive for North, negative for South.
- `docoriolis`: if `.true.`, the Coriolis force is applied
- `docoriolisz`: if `.true.`, the vertical Coriolis parameter is also applied
- `dofplane`: if `.true.`, the Coriolis parameter is constant everywhere (f-plane approximation); otherwise, it will vary in y direction. The center of the domain is set by `latitude0`. In the case when `dofplane=.false.` and `docoriolis=.true.`, the `dowally` will be automatically set to `.true.`, as periodic boundary conditions in y direction won’t make sense. Don’t forget to set `docoriolis` flag to `.true.` to have the Coriolis force on.
- `fcor`: Coriolis parameter (1/s) in the case when `dofplane=.true.`. Don’t forget to set `docoriolis` flag to `.true.` to have the Coriolis force on.
- `dolongwave`: if `.true.`, compute longwave radiation
- `doshortwave`: if `.true.`, compute shortwave radiation
- `nrad`: frequency (in time steps) of updating the radiation heating rates by computing radiative transfer. For example, `nrad = 20` means that radiation will be called every 20 model time steps. Computations of radiative heating rates is expensive; therefore, they should not be updated every time step. Generally, for deep convection, 3-5 minutes frequency is adequate.
- `doperpetual`: if `.true.`, sun is perpetual with the total incoming radiation that matches the normal (moving) sun's input for the day defined by `day0` parameter.
- `dosolarconstant`: used together with the `doperpetual` flag set to `.true.`.
- `solar_constant`: value of the sun solar input when `doperpetual = .true.` Generally, it is not equal to the actual solar constant as for perpertual run, there is averaging over the whole day.
- `zenith_angle`: average value of the zenith angle when `doperpetual = .true.`
- `doseasons`: if `.true.`, the solar incoming radiation change according to current calendar day, that is there is seasonal and diurnal cycle. If `.false.`, then solar diurnal cycle is always the same as during the initial day defined by the `day0` parameter
- `doradforcing`: if `.true.`, prescribed radiation from the rad file will be applied
- `doradsimple`: if `.true.`, use the simple longwave radiation of the DYCOMS-II intercomparison (`SRC/rad_simple.f90`) instead of the full radiation package. Needs `dolongwave=.true.` With `dosmoke=.true.`, the version for smoke clouds is used.
- `doradhomo`: if `.true.`, homogenization the radiative heating rates will be performed that the rates computed for each column separately will then be horizontally averaged and the average profile will be applied in each grid column.
- `doradlon`: if `.true.`, the solar zenith angle depends on the exact longitude of a grid point; otherwise, the solar angle is the same everywhere as if longitude = longitute0 at the center of the domain.
- `doradlat`: if `.true.`, the solar zenith angle depends on the exact latitude of a grid point; otherwise, the solar angle is the same everywhere as if latitude = `latitude0` at the center of the domain.
- `nxco2`: factor of increase of CO2 relative the present as set by the radiation data files; for example, `nxco2=2` means double-CO2 run.
- `notracegases`: if `.true.`, the trace gases in the radiation are reduced to 1 per cent (with RRTM) or removed except for 1 per cent of the ozone (with CAM).
- `dotracers`: if `.true.`, tracers will be transported if `ntracers` > 0 (set in `domain.f90`)
- `dosmoke`: smoke-cloud case. Optically thick smoke is considered instead of water vapor, so `docloud` should be set to `.false.` Initialize smoke concentration in sounding file `snd` in place of q field. If doradsimple is `.true.`, then `rad_simple_smoke`() subroutine will be called; it is an error however to call conventional radiation. Note that to work correctly, `MICRO_SAM1MOM` microphysics should be chosen at compilation. (SAM6.7.4 or later)
- `dosurface`: if `.true.`, compute surface fluxes
- `dosfchomo`: if `.true.`, the computed surface fluxes will be horizontally homogenized (averaged)
- `dolargescale`: if `.true.`, the large-scale forcing from the `lsf` file will be applied
- `timelargescale`: time (s) after which the forcings from the `lsf`, `rad` and `sfc` files are applied. Default is 0.
- `dosfcforcing`: if `.true.`, the surface forcing will be read from `sfc` file
- `ocean_type`: integer parameter that controls the initialization of SST. If =0 (default) SST is constant everywhere; =1 or =2 - sinusoidal distribution in x, and y directions, respectively, with mean `tabs_s` and amplitude `delta_sst` as set in the `simple_ocean.f90` (`set_sst` procedure). If you want to set your own SST distribution, or read it from file, you need to create a new entry in `set_sst` subroutine under `ocean_type=4` or larger. Never rewrite the default code as that may lead to some unexpected results, just extend it.
- `doseawater`: if `.true.`, compute surface fluxes taking into account lowering of the saturation vapor pressure over salt water (by a factor 0.981). `default=.false.`
- `tabs_s`: set SST in K; works when `dosfcforcing=.false.` and `ocean_type` is set to 0 (default). If `ocean_type=1`, or `ocean_type=2`, then `tabs_s` is the mean SST. With SLM active, use this parameter to specify water temperature.
- `delta_sst`: is the amplitude of sinusoidal SST about `tabs_s` when ocean type=1 or ocean type=2, so that the maximum SST is at the domain center, minimum value is `tabs_s`–`delta_sst`, maximum `tabs_s`+`delta_sst`.
- `dodynamicocean`: if `.true.`, the SST will be interactive using a simple mixed-layer model. To take advantage of this option, the `dosfcforcing` flag should be set to `.false.`. The ocean model is implemented in `simple_ocean.f90` file, so you must edit that file to change the mixed-layer parameters. (See also `ocean_type`).
- `timesimpleocean`: day to start using slab-ocean model
- `depth_slab_ocean`: depth of the slab ocean in meters; works with `dodynamicocean=.true.`
- `dossthomo`: if `.true.`, the interactive SST is replaced by its horizontal mean.
- `Szero`: mean ocean transport (away) for the slab ocean model (W/m2)
- `deltas`: amplitude of the linear variation of ocean transport (away) along the x direction for the slab ocean model (W/m2), so the total transport is `Szero + deltas*|2x/L - 1|`, where L is domain width.
- `donudging_uv`: if `.true.`, nudge horizontal mean u and v to the specified in `lsf` (if `dolargescale=.true.`) or `snd` files
- `donudging_tq`: if `.true.`, nudge both horizontal mean t and q to specified in `snd` file
- `donudging_t`: if `.true.`, nudge horizontal mean t to specified in `snd` file
- `donudging_q`: if `.true.`, nudge horizontal mean q to specified in `snd` file
- `nudging_uv_z1`, `nudging_uv_z2`: nudging height boundaries (z2>z1) for uv, meters. Default – nudge at all levels.
- `nudging_t_z1`, `nudging_t_z2`: nudging height boundaries (z2>z1) for t, meters. Default – nudge at all levels.
- `nudging_q_z1`, `nudging_q_z2`: nudging height boundaries (z2>z1) for q, meters. Default – nudge at all levels.
- `tauls`: nudging time-scale for uv and for tq if tautqls is not set
- `tautqls`: nudging time-scale for tq
- `doensemble`: if `.true.`, run ensemble member (`nensemble` must then be specified) generated by slight perturbation of the initial sounding using the tqpert file in RUNDATA
- `nensemble`: ensemble member index needed for run initialization
- `SFC_FLX_FXD`: latent heat, sensible heat, and momentum (unless `SFC_TAU_FXD=.false.`) fluxes are prescribed (`.true.`) or computed.(`.false.`) If `.true.`, the prescribed fluxes will be read from `sfc` file if `dosfcforcing=.true.`, or set by `fluxt0` (sensible flux) `fluxq0` (latent) in W/m2, and `tau0` in m2/s2.
- `SFC_TAU_FXD`: momentum fluxes are prescribed (`.true.`) or computed.(`.false.`) If `.true.`, the prescribed flux will be read from `sfc` file if `dosfcforcing=.true.`, or set by `tau0` namelist parameter otherwise in m2/s2.
- `tau0`: prescribed surface momentum flux (m2/s2) when `SFC_TAU_FXD=.true.` and `dosfcforcing=.false.`
- `fluxt0`: prescribed surface sensible heat flux (W/m2) when `SFC_FLX_FXD=.true.` and `dosfcforcing=.false.`
- `fluxq0`: prescribed surface latent heat flux (W/m2) when `SFC_FLX_FXD=.true.` and `dosfcforcing=.false.`

The following parameters control the case setup using CAM’s single-column model’s SCAM netcdf input file. Note that no `snd`, `lsf`, and `sfc` files are needed then.

- `doscamiopdata`: if `.true.`, then the case setup is done using a SCAM file
- `dozero_out_day0`: if `.true.`, forces the initial calendar day be 0
- `iopfile`: specify the path and name of the SCAP input file

### Initialization of motion

There are two ways to initialize the fluid motion in a new run. One is by specifying some initial random noise in the boundary layer, and the other is to specify a ‘warm bubble’. The first way is preferred when using the model to study evolution of turbulent statistics, the second when one wants to study evolution of an explosively developing single cloud (for example, supercell). The following namelist variables control initialization of the fluid motion.

- `perturb_type`: type of perturbation that can be set to integer values (default 0 – initial white noise in temperature field near the surface). You can look at specific initializations for different values of this parameter in `setperturb.f90` file. For example, value 2 would create a warm bubble. The bubble is controlled by the following parameters:
- `perturb_seed` (UBC): seed of the initial noise, from 0 to 999. Runs with the same value start from the same noise, for any number of processors. Default is 0.
- `pressure_solver` (UBC): the pressure solver of a 3D run. `'pencil'` (default) is the UBC solver in `SRC/pressure_pencil.f90`. `'big'` and `'orig'` are SAM's solvers, which stop on the grids and numbers of processors they cannot do (see the guide, The domain). `'pencil'` gives the same results as `'big'` to the last bit. 2D runs always use `'orig'`.
- `dotimerbarrier` (UBC): if `.true.`, every timer calls `MPI_Barrier` when it starts and stops, as SAM always did before. Every processor then waits for the slowest one after each timed part, so the table of timers at the end of the run shows the slowest processor's times, with the mean wait in each part and before it. This costs run time. If `.false.` (default), the times in the table are those of the first processor alone. Results are the same either way. The time spent inside `MPI_Barrier` is printed under the table in both cases.
- `bubble_x0`, `bubble_y0`, `bubble_z0`: coordinate of the bubble center in meters;
- `bubble_radius_hor`: horizontal radius in meters;
- `bubble_radius_ver`: vertical radius in meters;
- `bubble_dtemp`: bubble temperature perturbation in K with respect to the environment. Temperature perturbation is varying as cosine squared with maximum at the center and zero at the bubble edges.
- `bubble_dq`: bubble water vapor perturbation in kg/kg with respect to the environment. Also changes as a cosine-squared function with zero perturbation at the bubble edges.

### Entrainment (UBC)

These variables control the entrainment module, which computes entrainment and detrainment rates directly. The rates of the clouds and of the cloud cores are written to separate files in `OUT_3D`, with `CLOUD_ENTRAIN` and `CORE_ENTRAIN` in their names, and their horizontal means to the `*.stat` file.

- `doentrainment`: if `.true.`, compute entrainment and detrainment. Default is `.false.`
- `nent3D`: frequency of writing the entrainment files in time steps. Default is 60.
- `nent3Dstart`: the time step to start writing them. By default, they are not written.
- `nent3Dend`: the time step to finish writing them.
- `ent3Dbin`: if `.true.`, the files will be saved in the binary format rather than as compressed 2-byte integers.
- `ent3Dsep`: not used at present.

## Namelist MICRO_M2005

The `MICRO_M2005` microphysics package has its own namelist variables. The namelist and default values are described in `SRC/MICRO_M2005/microphysics.f90` file.

- `doicemicro`: if `.true.`, use ice species (snow/cloud ice/graupel)
- `dograupel`: if `.true.`, graupel is used for falling ice rather than hail
- `dohail`: if `.true.`, graupel species has qualities of hail
- `dosb_warm_rain`: if `.true.`, use Seifert & Beheng (2001) warm rain parameterization in place of Khairoutdinov and Kogan (2000)
- `dopredictNc`: if `.true.`, predict cloud drop number based on CCN concentration
- `dospecifyaerosol`: if `.true.`, specify two modes of (sulfate) aerosol (see `aer_rm1`, `aer_rm2`)
- `dosubgridw`: if `.true.`, use estimate of subgrid w in microphysics
- `doarcticicenucl`: if `.true.`, use arctic parameter values for ice nucleation
- `docloudedgeactivation`: if `.true.`, activate droplets at cloud edges as well as base
- `Nc0`: prescribed droplet number concentration (#/cm3)
- `ccnconst`, `ccnexpnt`: CCN power activation spectrum (N=C S^k) parameters, #/cm3
- `aer_rm1`, `aer_rm2`: two modes of aerosol spectrum used when `dospecifyaerosol`=T
- `aer_n1`, `aer_n2`: aerosol number concentration of the two modes (#/cm3)
- `aer_sig1`, `aer_sig2`: geom standard deviation of aerosol size distribution
- `dofix_pgam`: if `.true.`, specify the gamma in gamma distribution for cloud droplets
- `pgam_fixed`: gamma-parameter
- `dosnow_radiatively_active`: self-explanatory
- `douse_reffc`: if `.true.`, compute cloud water effective radius for radiation
- `douse_reffi`: if `.true.`, compute ice-crystal effective size for radiation
- `dorrtm_cloud_optics_from_effrad_LegacyOption`
- `dosnow_radiatively_active`: self-explanatory
- `do_scale_dependence_of_autoconv`: allow heuristic scaling based on `dx`
- `do_scale_dependence_of_activation`: allow heuristic scaling based on `dx`
- `do_output_micro_process_rates`

## Namelist MICRO_THOMPSON

The `MICRO_THOM` (WRF-Thompson) microphysics package has its own namelist variables. Note that the namelist is called MICRO_THOMPSON, unlike the package. The namelist values is described in `SRC/MICRO_THOM/microphysics.f90` file. Defaults are set in `SRC/MICRO_THOM/micro_params.f90`

- `doicemicro`: if `.true.`, use ice species (snow/cloud ice/graupel)
- `doaerosols`: if `.true.`, use Thompson-Eidhammer scheme with water- and ice-friendly aerosols.
- `Nc0`: prescribed droplet number concentration (#/cm3)
- `fixed_mu_r`, `fixed_mu_i`, `fixed_mu_g`: gamma exponents for rain, cloud ice, graupel.
- `dofix_mu_c`, `fixed_mu_c`: option to specify pgam (exponent of cloud water's gamma distn)
- `BrownEtAl2017_pnr_sml_fix`: option to use a backported fix for the rain number from melting snow. Default is `.true.`
- `doFieldEtAl2007Snow`: if `.true.`, use the snow moment relationships of Field et al. (2007) instead of Field et al. (2005). Default is `.false.`
- `TropicalSnow`: if `.true.`, use the tropical rather than the mid-latitude snow size distribution in the Field et al. (2007) parameterization. Default is `.true.`
- `lookup_table_location`: path to the lookup tables. By default, they are read from `rundatadir`.
- `do_output_process_rates`: self-explanatory
- `dosnow_radiatively_active`: self-explanatory
- `dorrtm_cloud_optics_from_effrad_legacyoption`: self-explanatory
- `douse_reffc`: if `.true.`, compute cloud water effective radius for radiation
- `douse_reffi`: if `.true.`, compute ice-crystal effective size for radiation

## Namelist SGS_TKE

- `dosmagor`: if `.true.`, do the Smagorinsky-type SGS closure rather than prognostic TKE 1.5 order closure. Default is `.true.`

## Namelist MICRO_P3

The `MICRO_P3` microphysics package has its own namelist variables. The namelist are described in `SRC/MICRO_P3/microphysics.f90` file. Defaults are set in `SRC/MICRO_P3/micro_params.f90`.

- `iWarmRainScheme`: choice of warm rain microphysics
- `log_predictNc`: logic variable, .T. (.F.) for prediction
- `aerosol_mode1_radius`, `aerosol_mode1_sigmag`, `aerosol_mode1_number`, `aerosol_mode2_radius`, `aerosol_mode2_sigmag`, `aerosol_mode2_number`: if `log_predictNc`==true, the cloud droplets will be activated from one aerosol mode whose properties can be input here. If the activation code is extended, a second mode will be used as well. radius in m, sigmag dimensionless, number in kg^(-1).
- `Nc0`: initial/specified cloud droplet number conc (#/cm3)
- `dofix_pgam`: fix value of gamma exponent for cloud DSD
- `pgam_fixed`: value of gamma exponent for cloud DSD
- `nCat`: number of free ice categories
- `MaxTotalIceNumber`: maximum number concentration for all ice categories combined
- `typeDiags_ON`: logic variable, for diagnostic hydrometeor/precip
- `model`: type of model that is used in `P3_MAIN` subroutine
- `n_diag_2d`: the number of 2-D diagnositic variables output in `P3_MAIN` subroutine
- `n_diag_3d`: the number of 3-D diagnositic variables output in `P3_MAIN` subroutine
- `douse_reffc`: if `.true.`, compute cloud water effective radius for radiation (be careful with changing this; better just leave it `.true.` except for testing)
- `douse_reffi`: if `.true.`, compute ice-crystal effective size for radiation (be careful with changing this; better just leave it `.true.` except for testing)
- `do_output_micro_process_rates`: logical parameter

## Namelist MICRO_DRIZZLE

The `MICRO_DRIZZLE` microphysics used the drizzle water parameterization based on Khairoutdinov and Kogan (2000) microphysics. It is a warm-rain microphysics with no ice; therefore, it is only suitable for the shallow clouds, preferably stratocumulus-topped boundary layers. There is only one parameter in the namelist `MICRO_DRIZZLE`:

- `Nc0`: prescribed droplet number concentration (#/cm3)
- `sigmag`: geometric standard deviation of the cloud drop size distribution. Default is 1.5.
- `douse_reffc`: if `.true.`, compute cloud water effective radius for radiation. Default is `.true.`

## Namelist MOVIES

The movies `*.raw` files store several fields as compressed 1-byte data. For that, the maximum and minimum values should be defined. The default values are defined in `movies.f90` file. The limits can be also defined using the namelist MOVIES:

- `u_min`, `u_max`: surface velocity in x
- `v_min`, `v_max`: surface velocity in x
- `cldtop_min`, `cldtop_max`: cloud-top temperature
- `sst_min`, `sst_max`: surface temperature
- `tasfc_min`, `tasfc_max`: surface air temperature
- `qvsfc_min`, `qvsfc_max`: surface vapor mixing ratio
- `prec_min`, `prec_max`: surface precipitation (will convert to log scale)
- `cwp_min`, `cwp_max`: cloud water path (will convert to log)
- `iwp_min`, `iwp_max`: ice water path

## Namelist SLM

- `landtype0`: specify a single landtype across all land points. Should be in the range from 0 to 16. To specify different landtypes, use landtype-map file. If set to any nonzero value, will overwrite the landtypes-map values read from a file. Default: 0
- `LAI0`: specify a unique LAI (m2/m2) across all land points. To specified non-uniform LAIs, use LAI-map file. If set to any nonzero value, will overwrite the landtypes-map values read from a file. (default 0)
- `clay0`: specify uniform clay content of soil in percent. Will overwrite the content specified by file `soil`.
- `sand0`: specify uniform sand content of soil in percent. Will overwrite the content specified by file `soil`.
- `dosoiltnudging`: nudge the soil temperature profile to initial profile using the forcing factor profile, defined also in file `soil` (last column). The nudging term at each soil level is multiplied by the forcing factor, so 1 at some soil level means full nudging, and 0 would bean no nudging at all. (default false)
- `dosoilwnudging`: nudge the soil wetness profile to initial profile using the forcing factor profile, defined also in file `soil` (last column). The nudging term at each soil level is multiplied by the forcing factor, so 1 at some soil level means full nudging, 0 would bean no nudging at all, and 0.5 would mean nudging time-scale twice as long as set by `tausoil`. (defalt false)
- `tausoil`: the time-scale (s) of nudging the soil profiles to the initial profiles (defined in `soil` file). (default 86400)
- `st0`: initial uniform soil temperature (all levels) in K. Will overwrite the initial profiles set by file `soil`.
- `sw0`: initial uniform soil wetness (all levels), from 0 (bone dry) to 1 (saturated). Will overwrite the initial profiles set by file `soil`.
- `readlandtype`: logical flag to read landtype map from the file defined by namelist variable `landtypefile`.
- `readLAI`: logical flag to read LAI map from the file defined by namelist variable `LAIfile`.
- `landtypefile`: a string containing a path to the file with landtype map read when `readlandtype` is set to true.
- `LAIfile`: a string containing a path to a file with LAI map read when `readLAI` is set to true.
