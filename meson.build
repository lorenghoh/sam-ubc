project('sam', 'fortran',
    version: '1.3.0',
    default_options: [
        'buildtype=release',
        'optimization=2',
        'warning_level=0',
    ],
)

# ---- Compiler setup ----
fc = meson.get_compiler('fortran')
fc_id = fc.get_id()

fortran_args = []
f77_args = []

if fc_id == 'intel' or fc_id == 'intel-cl'
    fortran_args += ['-free', '-extend-source', '132', '-r8']
    f77_args += ['-fixed', '-extend-source', '132', '-r8']
elif fc_id == 'gcc'
    fortran_args += ['-ffree-form', '-ffree-line-length-none',
                     '-fdefault-real-8', '-fdefault-double-8']
    f77_args += ['-ffixed-form', '-ffixed-line-length-none',
                 '-fdefault-real-8', '-fdefault-double-8']
else
    fortran_args += ['-ffree-form', '-ffree-line-length-none',
                     '-fdefault-real-8', '-fdefault-double-8']
    f77_args += ['-ffixed-form', '-ffixed-line-length-none',
                 '-fdefault-real-8', '-fdefault-double-8']
endif

add_project_arguments(fortran_args, language: 'fortran')

# ---- Dependencies ----

mpi_dep = dependency('mpi', language: 'fortran', required: true)

# NetCDF: SAM needs the Fortran bindings (netcdf.mod + libnetcdff), so every
# discovered dependency is verified with a `use netcdf` compile probe before
# it is accepted.  pkg-config can report success while providing no usable
# include path (Easybuild/Alliance .pc files ship empty Cflags), which would
# otherwise surface deep into the build as "Cannot open module file
# 'netcdf.mod'".
netcdf_dir = get_option('netcdf_dir')
netcdf_fortran_dir = get_option('netcdf_fortran_dir')

netcdf_probe = 'program p\nuse netcdf\nend program p'

if netcdf_dir == '' and netcdf_fortran_dir == ''
    # 1. Try pkg-config.  C-only NetCDF (netcdf.pc without netcdf-fortran.pc)
    # is useless here and falls through to nf-config.
    netcdf_c_dep = dependency('netcdf', required: false)
    netcdf_f_dep = dependency('netcdf-fortran', required: false)

    if netcdf_c_dep.found() and netcdf_f_dep.found()
        pkgconfig_candidate = declare_dependency(
            dependencies: [netcdf_c_dep, netcdf_f_dep],
        )
        if fc.compiles(netcdf_probe, name: 'netcdf.mod via pkg-config',
                       dependencies: pkgconfig_candidate)
            netcdf_dep = pkgconfig_candidate
        else
            message('pkg-config found NetCDF but its flags do not locate ' +
                    'netcdf.mod (empty Cflags?); trying nc-config/nf-config.')
        endif
    endif

    if not is_variable('netcdf_dep')
        # 2. Fall back to nc-config / nf-config.  Use --libs/--flibs and
        # --cflags/--fflags directly so we don't have to guess lib vs lib64
        # or whether HDF5/curl flags need to be appended.
        nc_config = find_program('nc-config', required: false)
        nf_config = find_program('nf-config', required: false)

        if nf_config.found()
            netcdf_link_args = []
            netcdf_compile_args = []

            if nc_config.found()
                netcdf_link_args += run_command(nc_config, '--libs',
                    check: true).stdout().strip().split()
                netcdf_compile_args += run_command(nc_config, '--cflags',
                    check: true).stdout().strip().split()
            endif
            netcdf_link_args += run_command(nf_config, '--flibs',
                check: true).stdout().strip().split()
            netcdf_compile_args += run_command(nf_config, '--fflags',
                check: true).stdout().strip().split()

            message('NetCDF link args:    ' + ' '.join(netcdf_link_args))
            message('NetCDF compile args: ' + ' '.join(netcdf_compile_args))

            netcdf_dep = declare_dependency(
                compile_args: netcdf_compile_args,
                link_args: netcdf_link_args,
            )
        endif
    endif

    if not is_variable('netcdf_dep')
        error('NetCDF Fortran bindings not found via pkg-config or ' +
              'nc-config/nf-config. Set -Dnetcdf_dir and ' +
              '-Dnetcdf_fortran_dir manually (on Alliance/Easybuild ' +
              'clusters: -Dnetcdf_dir=$EBROOTNETCDF ' +
              '-Dnetcdf_fortran_dir=$EBROOTNETCDFMINFORTRAN).')
    endif
endif

if not is_variable('netcdf_dep')
    # Build dependency from prefix paths (manual or nc-config/nf-config)
    if netcdf_fortran_dir == ''
        netcdf_fortran_dir = netcdf_dir
    endif

    netcdf_inc = []
    netcdf_libs = []

    # Raw -I flags rather than include_directories(): older meson does not
    # propagate a dependency's include_directories into compiler.compiles(),
    # which would false-negative the probe below.  Easybuild prefixes put
    # the C library in lib64/, not lib/.
    if netcdf_dir != ''
        netcdf_inc += '-I' + netcdf_dir / 'include'
        netcdf_libs += fc.find_library('netcdf',
            dirs: [netcdf_dir / 'lib', netcdf_dir / 'lib64'],
            required: true)
    endif

    if netcdf_fortran_dir != ''
        netcdf_inc += '-I' + netcdf_fortran_dir / 'include'
        netcdf_libs += fc.find_library('netcdff',
            dirs: [netcdf_fortran_dir / 'lib', netcdf_fortran_dir / 'lib64'],
            required: true)
    endif

    netcdf_dep = declare_dependency(
        compile_args: netcdf_inc,
        dependencies: netcdf_libs,
    )
endif

if not fc.compiles(netcdf_probe, name: 'netcdf.mod usable',
                   dependencies: netcdf_dep)
    error('NetCDF was found but netcdf.mod is not usable with ' +
          fc.get_id() + '. Point the build at the Fortran bindings: ' +
          '-Dnetcdf_dir=<prefix> -Dnetcdf_fortran_dir=<prefix> ' +
          '(on Alliance/Easybuild clusters: -Dnetcdf_dir=$EBROOTNETCDF ' +
          '-Dnetcdf_fortran_dir=$EBROOTNETCDFMINFORTRAN).')
endif

all_deps = [mpi_dep, netcdf_dep]

# ---- Physics scheme selection ----
micro_scheme = get_option('micro_scheme')
rad_scheme = get_option('rad_scheme')
adv_scheme = get_option('adv_scheme')
sgs_scheme = get_option('sgs_scheme')

case_name = get_option('case')
fs = import('fs')
# The version is also in SRC/grid.f90, which the model prints and writes.
if not fs.read('SRC/grid.f90').contains('version = \'' + meson.project_version())
    error('The version in meson.build (' + meson.project_version() + ') is not the one in SRC/grid.f90.')
endif
if not fs.is_dir(meson.project_source_root() / 'case' / case_name)
    error('No case directory case/' + case_name + '. The option case takes the name of a directory in case/.')
endif

# Generate domain.f90 from build options
domain_f90 = configure_file(
    input: 'SRC/domain.f90.in',
    output: 'domain.f90',
    configuration: {
        'YES3D':          get_option('yes3d').to_string(),
        'NX_GL':          get_option('nx_gl').to_string(),
        'NY_GL':          get_option('ny_gl').to_string(),
        'NZ_GL':          get_option('nz_gl').to_string(),
        'NSUBDOMAINS_X':  get_option('nsubdomains_x').to_string(),
        'NSUBDOMAINS_Y':  get_option('nsubdomains_y').to_string(),
        'NTRACERS':       get_option('ntracers').to_string(),
    },
)

# The model reads the name of its case from the file CaseName in the directory it
# runs in, here the build directory (the Makefile build uses the one in the source).
configure_file(
    input: 'meson/CaseName.in',
    output: 'CaseName',
    configuration: {'CASE_NAME': case_name},
)

message('Configuration:')
message('  Case:         ' + case_name)
message('  Microphysics: ' + micro_scheme)
message('  Radiation:    ' + rad_scheme)
message('  Advection:    ' + adv_scheme)
message('  SGS:          ' + sgs_scheme)

# ---- Source file lists ----

# Foundational modules (compilation order matters)
first_pass_src = files(
    'SRC/grid.f90',
    'SRC/params.f90',
    'SRC/vars.f90',
    'SRC/sat.f90',
    'SRC/tracers.f90',
    'SRC/restart_atomic.f90',
    'SRC/hbuffer.f90',
    'SRC/stat_sw2.f90',
    'SRC/stat_varscalar.f90',
)

# Core SAM sources (SRC/*.f90 minus first_pass and main)
sam_src = files(
    'SRC/abcoefs.f90',
    'SRC/adams.f90',
    'SRC/advect_all_scalars.f90',
    'SRC/advect_mom.f90',
    'SRC/advect2_mom_xy.f90',
    'SRC/advect2_mom_z.f90',
    'SRC/atmosphere.f90',
    'SRC/bound_duvdt.f90',
    'SRC/bound_exchange.f90',
    'SRC/boundaries.f90',
    'SRC/buoyancy.f90',
    'SRC/compress3D.f90',
    'SRC/coriolis.f90',
    'SRC/damping.f90',
    'SRC/diagnose.f90',
    'SRC/elapse.f90',
    'SRC/fft.f90',
    'SRC/forcing.f90',
    'SRC/hbuf_conditionals_init.f90',
    'SRC/hbuf_ent_init.f90',
    'SRC/hbuf_micro_init.f90',
    'SRC/hbuf_sgs_init.f90',
    'SRC/header.f90',
    'SRC/ice_fall.f90',
    'SRC/init.f90',
    'SRC/kurant.f90',
    'SRC/landflx.f90',
    'SRC/movies.f90',
    'SRC/nudging.f90',
    'SRC/oceflx.f90',
    'SRC/periodic.f90',
    'SRC/precip_fall.f90',
    'SRC/press_grad.f90',
    'SRC/press_rhs.f90',
    'SRC/pressure.f90',
    'SRC/pressure_big.f90',
    'SRC/pressure_orig.f90',
    'SRC/pressure_pencil.f90',
    'SRC/pressz.f90',
    'SRC/printout.f90',
    'SRC/rad_simple.f90',
    'SRC/rad_simple_smoke.f90',
    'SRC/radiation.f90',
    'SRC/random.f90',
    'SRC/readiopdata.f90',
    'SRC/restart.f90',
    'SRC/setdata.f90',
    'SRC/setforcing.f90',
    'SRC/setgrid.f90',
    'SRC/setparm.f90',
    'SRC/setperturb.f90',
    'SRC/simple_ocean.f90',
    'SRC/stat_2Dinit.f90',
    'SRC/stat_mom.f90',
    'SRC/stat_moments.f90',
    'SRC/stat_sw1.f90',
    'SRC/stat_tke.f90',
    'SRC/statistics.f90',
    'SRC/stepout.f90',
    'SRC/subsidence.f90',
    'SRC/surface.f90',
    'SRC/task_assign_bnd.f90',
    'SRC/task_bound_duvdt.f90',
    'SRC/task_boundaries.f90',
    'SRC/task_dispatch.f90',
    'SRC/task_exchange.f90',
    'SRC/task_init.f90',
    'SRC/task_rank_to_index.f90',
    'SRC/task_ranks.f90',
    'SRC/task_util_MPI.f90',
    'SRC/timer.f90',
    'SRC/timer_util.f90',
    'SRC/upperbound.f90',
    'SRC/utils.f90',
    'SRC/write_fields2D.f90',
    'SRC/write_fields3D.f90',
    'SRC/zero.f90',
)

# -- Advection --
adv_mpdata_src = files(
    'SRC/ADV_MPDATA/advect_scalar.f90',
    'SRC/ADV_MPDATA/advect_scalar2D.f90',
    'SRC/ADV_MPDATA/advect_scalar3D.f90',
    'SRC/ADV_MPDATA/advection.f90',
)
adv_um5_src = files(
    'SRC/ADV_UM5/advect_scalar.f90',
    'SRC/ADV_UM5/advect_scalar2D.f90',
    'SRC/ADV_UM5/advect_scalar3D.f90',
    'SRC/ADV_UM5/advect_um_lib.f90',
    'SRC/ADV_UM5/advection.f90',
)

# -- Microphysics --
micro_m2005_src = files(
    'SRC/MICRO_M2005/micro_params.f90',
    'SRC/MICRO_M2005/microphysics.f90',
    'SRC/MICRO_M2005/module_mp_graupel.f90',
    'SRC/MICRO_M2005/wrf_debug.f90',
)
micro_sam1mom_src = files(
    'SRC/MICRO_SAM1MOM/cloud.f90',
    'SRC/MICRO_SAM1MOM/micro_params.f90',
    'SRC/MICRO_SAM1MOM/microphysics.f90',
    'SRC/MICRO_SAM1MOM/precip_init.f90',
    'SRC/MICRO_SAM1MOM/precip_proc.f90',
)
micro_thom_src = files(
    'SRC/MICRO_THOM/micro_params.f90',
    'SRC/MICRO_THOM/microphysics.f90',
    'SRC/MICRO_THOM/module_mp_radar.f90',
    'SRC/MICRO_THOM/module_mp_thompson.f90',
    'SRC/MICRO_THOM/module_wrf_error.f90',
)
micro_drizzle_src = files(
    'SRC/MICRO_DRIZZLE/cloud.f90',
    'SRC/MICRO_DRIZZLE/micro_params.f90',
    'SRC/MICRO_DRIZZLE/microphysics.f90',
    'SRC/MICRO_DRIZZLE/precip_init.f90',
    'SRC/MICRO_DRIZZLE/precip_proc.f90',
)
micro_p3_src = files(
    'SRC/MICRO_P3/micro_params.f90',
    'SRC/MICRO_P3/microphysics.f90',
    'SRC/MICRO_P3/module_mp_p3.f90',
)

# -- Radiation (F90) --
rad_rrtm_src = files(
    'SRC/RAD_RRTM/cam_rad_parameterizations.f90',
    'SRC/RAD_RRTM/cldefrint.f90',
    'SRC/RAD_RRTM/m2005_cloud_optics.f90',
    'SRC/RAD_RRTM/parkind.f90',
    'SRC/RAD_RRTM/parrrsw.f90',
    'SRC/RAD_RRTM/parrrtm.f90',
    'SRC/RAD_RRTM/rad.f90',
    'SRC/RAD_RRTM/rad_full.f90',
    'SRC/RAD_RRTM/rad_utils.f90',
    'SRC/RAD_RRTM/rrlw_cld.f90',
    'SRC/RAD_RRTM/rrlw_con.f90',
    'SRC/RAD_RRTM/rrlw_kg01.f90',
    'SRC/RAD_RRTM/rrlw_kg02.f90',
    'SRC/RAD_RRTM/rrlw_kg03.f90',
    'SRC/RAD_RRTM/rrlw_kg04.f90',
    'SRC/RAD_RRTM/rrlw_kg05.f90',
    'SRC/RAD_RRTM/rrlw_kg06.f90',
    'SRC/RAD_RRTM/rrlw_kg07.f90',
    'SRC/RAD_RRTM/rrlw_kg08.f90',
    'SRC/RAD_RRTM/rrlw_kg09.f90',
    'SRC/RAD_RRTM/rrlw_kg10.f90',
    'SRC/RAD_RRTM/rrlw_kg11.f90',
    'SRC/RAD_RRTM/rrlw_kg12.f90',
    'SRC/RAD_RRTM/rrlw_kg13.f90',
    'SRC/RAD_RRTM/rrlw_kg14.f90',
    'SRC/RAD_RRTM/rrlw_kg15.f90',
    'SRC/RAD_RRTM/rrlw_kg16.f90',
    'SRC/RAD_RRTM/rrlw_ncpar.f90',
    'SRC/RAD_RRTM/rrlw_ref.f90',
    'SRC/RAD_RRTM/rrlw_tbl.f90',
    'SRC/RAD_RRTM/rrlw_vsn.f90',
    'SRC/RAD_RRTM/rrlw_wvn.f90',
    'SRC/RAD_RRTM/rrsw_aer.f90',
    'SRC/RAD_RRTM/rrsw_cld.f90',
    'SRC/RAD_RRTM/rrsw_con.f90',
    'SRC/RAD_RRTM/rrsw_kg16.f90',
    'SRC/RAD_RRTM/rrsw_kg17.f90',
    'SRC/RAD_RRTM/rrsw_kg18.f90',
    'SRC/RAD_RRTM/rrsw_kg19.f90',
    'SRC/RAD_RRTM/rrsw_kg20.f90',
    'SRC/RAD_RRTM/rrsw_kg21.f90',
    'SRC/RAD_RRTM/rrsw_kg22.f90',
    'SRC/RAD_RRTM/rrsw_kg23.f90',
    'SRC/RAD_RRTM/rrsw_kg24.f90',
    'SRC/RAD_RRTM/rrsw_kg25.f90',
    'SRC/RAD_RRTM/rrsw_kg26.f90',
    'SRC/RAD_RRTM/rrsw_kg27.f90',
    'SRC/RAD_RRTM/rrsw_kg28.f90',
    'SRC/RAD_RRTM/rrsw_kg29.f90',
    'SRC/RAD_RRTM/rrsw_ncpar.f90',
    'SRC/RAD_RRTM/rrsw_ref.f90',
    'SRC/RAD_RRTM/rrsw_tbl.f90',
    'SRC/RAD_RRTM/rrsw_vsn.f90',
    'SRC/RAD_RRTM/rrsw_wvn.f90',
    'SRC/RAD_RRTM/rrtmg_lw_cldprmc.f90',
    'SRC/RAD_RRTM/rrtmg_lw_cldprop.f90',
    'SRC/RAD_RRTM/rrtmg_lw_init.f90',
    'SRC/RAD_RRTM/rrtmg_lw_rad.f90',
    'SRC/RAD_RRTM/rrtmg_lw_read_nc.f90',
    'SRC/RAD_RRTM/rrtmg_lw_rtrn.f90',
    'SRC/RAD_RRTM/rrtmg_lw_rtrnmc.f90',
    'SRC/RAD_RRTM/rrtmg_lw_rtrnmr.f90',
    'SRC/RAD_RRTM/rrtmg_lw_setcoef.f90',
    'SRC/RAD_RRTM/rrtmg_lw_taumol.f90',
    'SRC/RAD_RRTM/rrtmg_sw_cldprmc.f90',
    'SRC/RAD_RRTM/rrtmg_sw_cldprop.f90',
    'SRC/RAD_RRTM/rrtmg_sw_init.f90',
    'SRC/RAD_RRTM/rrtmg_sw_rad.f90',
    'SRC/RAD_RRTM/rrtmg_sw_read_nc.f90',
    'SRC/RAD_RRTM/rrtmg_sw_reftra.f90',
    'SRC/RAD_RRTM/rrtmg_sw_setcoef.f90',
    'SRC/RAD_RRTM/rrtmg_sw_spcvmc.f90',
    'SRC/RAD_RRTM/rrtmg_sw_spcvrt.f90',
    'SRC/RAD_RRTM/rrtmg_sw_taumol.f90',
    'SRC/RAD_RRTM/rrtmg_sw_vrtqdr.f90',
    'SRC/RAD_RRTM/shr_kind_mod.f90',
    'SRC/RAD_RRTM/shr_orb_mod.f90',
    'SRC/RAD_RRTM/thompson_cloud_optics.f90',
)
rad_cam_src = files(
    'SRC/RAD_CAM/abortutils.f90',
    'SRC/RAD_CAM/aer_optics.f90',
    'SRC/RAD_CAM/albedo.f90',
    'SRC/RAD_CAM/cam_rad_parameterizations.f90',
    'SRC/RAD_CAM/cldefrint.f90',
    'SRC/RAD_CAM/gffgch.f90',
    'SRC/RAD_CAM/pkg_cldoptics.f90',
    'SRC/RAD_CAM/ppgrid.f90',
    'SRC/RAD_CAM/quicksort.f90',
    'SRC/RAD_CAM/rad.f90',
    'SRC/RAD_CAM/rad_full.f90',
    'SRC/RAD_CAM/rad_restart.f90',
    'SRC/RAD_CAM/radae.f90',
    'SRC/RAD_CAM/radclwmx.f90',
    'SRC/RAD_CAM/radcswmx.f90',
    'SRC/RAD_CAM/raddedmx.f90',
    'SRC/RAD_CAM/radini.f90',
    'SRC/RAD_CAM/radinp.f90',
    'SRC/RAD_CAM/radoz2.f90',
    'SRC/RAD_CAM/shr_kind_mod.f90',
    'SRC/RAD_CAM/shr_orb_mod.f90',
    'SRC/RAD_CAM/traceini.f90',
    'SRC/RAD_CAM/trcab.f90',
    'SRC/RAD_CAM/trcabn.f90',
    'SRC/RAD_CAM/trcems.f90',
    'SRC/RAD_CAM/trcplk.f90',
    'SRC/RAD_CAM/trcpth.f90',
    'SRC/RAD_CAM/volcrad.f90',
    'SRC/RAD_CAM/wrap_nf.f90',
    'SRC/RAD_CAM/zenith.f90',
)
rad_dummy_f90_src = files(
    'SRC/RAD_DUMMY/rad.f90',
)
rad_dummy_f77_src = files(
    'SRC/RAD_DUMMY/cldefr.f',
    'SRC/RAD_DUMMY/cldefrint.f',
    'SRC/RAD_DUMMY/dummy.f',
    'SRC/RAD_DUMMY/rad_full.f',
)

# -- SGS --
sgs_tke_src = files(
    'SRC/SGS_TKE/diffuse_mom.f90',
    'SRC/SGS_TKE/diffuse_mom2D.f90',
    'SRC/SGS_TKE/diffuse_mom3D.f90',
    'SRC/SGS_TKE/diffuse_scalar.f90',
    'SRC/SGS_TKE/diffuse_scalar2D.f90',
    'SRC/SGS_TKE/diffuse_scalar3D.f90',
    'SRC/SGS_TKE/sgs.f90',
    'SRC/SGS_TKE/shear_prod2D.f90',
    'SRC/SGS_TKE/shear_prod3D.f90',
    'SRC/SGS_TKE/tke_full.f90',
)

# -- Entrainment --
ent_src = files(
    'SRC/ENTRAINMENT/calculate_advective_momentum_fluxes.f90',
    'SRC/ENTRAINMENT/calculate_diffusive_momentum_fluxes.f90',
    'SRC/ENTRAINMENT/entrainment.f90',
    'SRC/ENTRAINMENT/romps.f90',
    'SRC/ENTRAINMENT/tetrahedral_entrainment.f90',
    'SRC/ENTRAINMENT/tetrahedral_interpolation.f90',
    'SRC/ENTRAINMENT/tracer_advective_flux3d.f90',
    'SRC/ENTRAINMENT/tracer_diffusive_flux3d.f90',
    'SRC/ENTRAINMENT/write_cloud_entrainment_3D.f90',
    'SRC/ENTRAINMENT/write_core_entrainment_3D.f90',
)

# -- SLM (land surface) --
slm_src = files(
    'SRC/SLM/radiative_fluxes.f90',
    'SRC/SLM/resistances.f90',
    'SRC/SLM/run_slm.f90',
    'SRC/SLM/slm_restart.f90',
    'SRC/SLM/slm_vars.f90',
    'SRC/SLM/slm_write2D.f90',
    'SRC/SLM/soil_proc.f90',
    'SRC/SLM/transfer_coef.f90',
    'SRC/SLM/vapor_fluxes.f90',
)

# -- Simulators --
sim_f90_src = files(
    'SRC/SIMULATORS/instrument_diagnostics.f90',
    'SRC/SIMULATORS/modis_simulator.f90',
)
sim_f77_src = files(
    'SRC/SIMULATORS/icarus.f',
    'SRC/SIMULATORS/MISR_simulator.f',
)

# ---- Select active physics sources based on options ----

if adv_scheme == 'MPDATA'
    adv_src = adv_mpdata_src
elif adv_scheme == 'UM5'
    adv_src = adv_um5_src
endif

if micro_scheme == 'M2005'
    micro_src = micro_m2005_src
elif micro_scheme == 'SAM1MOM'
    micro_src = micro_sam1mom_src
elif micro_scheme == 'THOM'
    micro_src = micro_thom_src
elif micro_scheme == 'DRIZZLE'
    micro_src = micro_drizzle_src
elif micro_scheme == 'P3'
    micro_src = micro_p3_src
endif

rad_f90_src = []
rad_f77_src = []
if rad_scheme == 'RRTM'
    rad_f90_src = rad_rrtm_src
elif rad_scheme == 'CAM'
    rad_f90_src = rad_cam_src
elif rad_scheme == 'DUMMY'
    rad_f90_src = rad_dummy_f90_src
    rad_f77_src = rad_dummy_f77_src
endif

if sgs_scheme == 'TKE'
    sgs_src = sgs_tke_src
endif

# ---- Build libraries (respecting dependency order) ----

# 1. first_pass: foundational modules + advection
lib_first_pass = static_library('first_pass',
    [domain_f90] + first_pass_src + adv_src,
    fortran_args: fortran_args,
    dependencies: all_deps,
)

first_pass_dep = declare_dependency(
    link_with: lib_first_pass,
    include_directories: lib_first_pass.private_dir_include(),
)

# 2. dyn_src: pluggable physics modules
dyn_f90_src = micro_src + rad_f90_src + ent_src + sgs_src + slm_src

# F77 sources need fixed-form flags — build as a separate static library
dyn_f77_libs = []
if rad_f77_src.length() > 0
    lib_dyn_f77 = static_library('dyn_f77',
        rad_f77_src,
        fortran_args: f77_args,
        dependencies: [first_pass_dep] + all_deps,
    )
    dyn_f77_libs += lib_dyn_f77
endif

lib_dyn = static_library('dyn_src',
    dyn_f90_src,
    fortran_args: fortran_args,
    dependencies: [first_pass_dep] + all_deps,
    link_with: dyn_f77_libs,
)

dyn_dep = declare_dependency(
    link_with: lib_dyn,
    include_directories: lib_dyn.private_dir_include(),
    dependencies: first_pass_dep,
)

# 3. sim_src: satellite simulators (mixed F90 + F77)
lib_sim_f77 = static_library('sim_f77',
    sim_f77_src,
    fortran_args: f77_args,
    dependencies: [first_pass_dep, dyn_dep] + all_deps,
)

lib_sim = static_library('sim_src',
    sim_f90_src,
    fortran_args: fortran_args,
    dependencies: [first_pass_dep, dyn_dep] + all_deps,
    link_with: [lib_sim_f77],
)

sim_dep = declare_dependency(
    link_with: lib_sim,
    include_directories: lib_sim.private_dir_include(),
    dependencies: [first_pass_dep, dyn_dep],
)

# 4. sam_src: core SAM modules
lib_sam = static_library('sam_src',
    sam_src,
    fortran_args: fortran_args,
    dependencies: [first_pass_dep, dyn_dep, sim_dep] + all_deps,
)

sam_dep = declare_dependency(
    link_with: lib_sam,
    include_directories: lib_sam.private_dir_include(),
    dependencies: [first_pass_dep, dyn_dep, sim_dep],
)

# ---- Main executable ----
sam_exe = executable('SAM',
    'SRC/main.f90',
    fortran_args: fortran_args,
    dependencies: [sam_dep, dyn_dep, sim_dep, first_pass_dep] + all_deps,
    link_with: [lib_sam, lib_sim, lib_sim_f77, lib_dyn] + dyn_f77_libs + [lib_first_pass],
    install: true,
)

# ---- Set up build directory for running ----

# Each build directory gets its own copy of the case, so that its prm and
# soundings can be edited without changing the source or another build.  An
# existing copy is left alone, also by `meson setup --reconfigure`.  Use
# `meson setup --wipe` for a fresh one.
case_dir = meson.project_source_root() / 'case' / case_name
run_command('sh', '-c',
    'target=$1; src=$2; ' +
    '[ -e "$target" ] || cp -R "$src" "$target"',
    '_',
    meson.project_build_root() / case_name,
    case_dir,
    check: true)

# Symlink RUNDATA into build root.  rundatadir defaults to './RUNDATA' in
# grid.f90; a prm can override it to an absolute path, but the symlink makes
# the default work for out-of-source builds without per-case configuration.
run_command('ln', '-sfn',
    meson.project_source_root() / 'RUNDATA',
    meson.project_build_root() / 'RUNDATA',
    check: true)

# Create output directories
run_command('mkdir', '-p',
    meson.project_build_root() / 'OUT_STAT',
    meson.project_build_root() / 'OUT_2D',
    meson.project_build_root() / 'OUT_3D',
    meson.project_build_root() / 'OUT_MOMENTS',
    meson.project_build_root() / 'OUT_MOVIES',
    meson.project_build_root() / 'RESTART',
    check: false)
