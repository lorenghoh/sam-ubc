# Changes in 1.3.0

Released RELEASE_DATE. Changes since `v1.2.0` (2026-12-17). The version of SAM is still 6.11.8.

This version changes SAM itself and leaves the entrainment module alone. It adds a pressure solver that drops SAM's limits on the number of processors, makes a failed run end at once, lets a run stop cleanly before the time limit of its job, and gives the model its own version number. **The results of an existing configuration do not change. If your job scripts read the exit code of the model, read "Before you upgrade".**

## New

- **A pressure solver without the limits on the number of processors** (`SRC/pressure_pencil.f90`), the default for 3D runs. SAM's `pressure_big` gives each processor a full plane of the domain, so the processors cannot outnumber the grid points in x, their number has to divide `nx_gl`, and `nx_gl` has to be a multiple of `ny_gl`. The new solver gives each processor a block that is whole in one direction only, and moves the data between three such layouts. What is left as a limit: `nsubdomains_x` at most `ny_gl`, and `nsubdomains_y` at most the number of levels.
  It uses the same Fourier transforms on the same lines and the same vertical solve as `pressure_big`, so the pressure is the same to the last bit. In tests the restart files, statistics and 3D output were identical on 1 to 16 processors in eight layouts, and on 256 processors after 600 steps. It also ran on a grid and on a number of processors that neither of SAM's solvers accepts. At its first step every run checks that the moves between the layouts return their input.
  SAM's solvers are still there: `pressure_solver = 'big'` or `'orig'` in the namelist. 2D runs use `pressure_orig` as before.
- **The model knows the version of this repository.** The header of the log reads "SAM-UBC version 1.3.0, based on SAM 6.11.8", and the version in the `.stat` files is now that of SAM-UBC. `meson.build` carries the same number, and the setup stops if the two differ.
- **`nelapsemin` works.** A run stops cleanly before the time limit of its job: at the end of a statistics interval, when another one would not fit before `nelapsemin` minutes, it writes its restart files and exits with code 0. The variable was read before and had no effect. See `docs/namelist.md`.
- **The time spent waiting in `MPI_Barrier` is printed** below the table of timers: for the first processor, and the mean and the maximum over all of them.

## Fixed: model

- **A run that failed could hang until the time limit of its job.** The processor that found the error stopped, and the others went on waiting for it. A failed run now ends on every processor at once, after a moment in which the message of the error reaches the log.
- **Some errors stopped one processor only.** A wrong grid in the `snd`, `lsf` or `rad` file and an error in the timers ended with a bare `stop`, which left the other processors waiting. They now end the whole run. The checks at start-up that run before MPI starts exit with code 1, where they gave 0.
- **`pressure_big` did not check the width of its slabs in x.** A grid of 72 x 36 on 8 processors passed its three checks although 36 does not divide by 8. It now stops with a message. This is not known to have affected a run.
- **The first printout read the radiative heating before radiation had set it**, with RRTM and with CAM. It was zero only because the memory starts at zero.

## Changed

- **Exit codes.** A run that stops as asked exits with code 0, whether it reached `nstop` or ran out of `nelapse`, and prints which of the two it was before the line "Finished with SAM". A run that aborts exits with code 1. Before, a run that reached `nstop` exited with code 9, which schedulers record as a failed job, and an abort could exit with 9 or 0.
- **The timers no longer call `MPI_Barrier`.** With the barrier every processor waited for the slowest one after each timed part of a step. Without it a run is faster, the more so the more unevenly the work is spread over the processors. The table of timers now shows the times of the first processor alone. `dotimerbarrier = .true.` brings the barrier back, and with it the slowest processor's times and the mean wait in each part. Results are the same either way.
- **Restart files are checked by a format tag and no longer by the version.** The tag (`restart_format` in `SRC/grid.f90`) changes only when the layout of the model's records in the restart files changes. So a run can continue with a newer version as long as the tag is the same, and files with another tag are refused.
- **The `case` option of the Meson build takes the name of any directory in `case/`.** A new case no longer needs a line in `meson.options`.
- `implicit none` in the source files that lacked it. No undeclared variable was found.
- Two editor swap files are no longer in the repository.

## Before you upgrade

- **Scripts that read the exit code.** A finished run now returns 0 where it returned 9. SAM's own resubmission scripts took 0 to mean "submit again" and 9 to mean "done". Read the line that says whether the run reached `nstop`, or compare the step in the log with `nstop`.
- **Restart files of 1.2.0 can be read.** Their layout has not changed.
- **The table of timers** shows the first processor's times unless `dotimerbarrier = .true.`.
- `Build` and `Makefile` need no change. They find the new solver themselves.
