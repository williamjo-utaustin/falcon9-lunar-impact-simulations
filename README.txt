Falcon 9 Lunar Impact - Simulation Pipeline (07/23/2026)
=========================================================

A total of 16 iSALE-2D simulations of the Falcon 9 upper stage impact are
used in this paper. The raw jdata.dat files are approximately 1 to 2 GB each
and are therefore not included in this repository. Simulated jdata.dat
files are available upon request.

Workflow
--------

0. (Optional) If you have a jdata.dat file and pySALEPlot installed, run
   collect_tracers_in_probe.py, located in the PySALEPlot codes directory.
   These tracers have already been extracted and are provided in
   falcon_9_tracer_files/, so this step may be skipped.

1. Run compute_jitter_and_trajectories.m. This produces four files in
   output_trajectories/:
      traj_target_spike_combined.mat
      traj_target_curtain_combined.mat
      traj_impactor_spike_combined.mat
      traj_impactor_curtain_combined.mat

2. Run compute_column_density_target_only.m to compute the column density
   of the plume over time. Outputs are stored in
   output_column_density_target/.

3. Run compute_phase_function_from_mie.m to obtain the phase function as a
   function of scattering angle. Ten size bins are used for ten categories
   of particles.Outputs are stored in output_mie_scattering_files/.


4. Run compute_IF_of_target_plume.m, which takes the column density and
   phase function outputs as inputs. Figures for the main text are produced, and are stored in raw_plots/.

5. Once compute_IF_of_target_plume.m has finished, the figure scripts, titled "plot_* can
   be run as-is.