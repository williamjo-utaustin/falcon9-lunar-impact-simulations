clc;
clear all;
%% 

% Add src functions to path
addpath(genpath('src'));
rehash;

%==========================================================================
% FMMC Four Components
% Handles: target_spike, target_curtain, impactor_spike, impactor_curtain
%
% Target material  -> Apollo 16 lunar regolith PSD
% Impactor material -> NASA Standard Breakup Model (Johnson et al. 2001)
%                     spherical Al fragments, rho = 2700 kg/m^3
%                     size range 1-100 mm, N(>Lc) ~ Lc^(-1.71)
%
% CSV filename format:
%   falcon_9_upright_nominal_layers_case_X_[component]_YY.csv
%
% CSV columns:
%   col 1 : x position (m)
%   col 2 : y position (m)
%   col 3 : vx  horizontal velocity (m/s)
%   col 4 : vy  vertical velocity   (m/s)
%   col 5 : path length (m)
%   col 6 : mass (kg)
%   col 7 : y0  initial depth (m)    [target only — negative = below surface]
%   col 8 : m_ice (kg)               [target only]
%   col 9 : m_reg (kg)               [target only]
%   col 10: angle_deg                [all]
%==========================================================================

%% -------------------- Configuration ------------------------------------

% --- RNG ---
rngSeed = 123;
if ~isempty(rngSeed), rng(rngSeed); end

% --- Dataset ---
file_prefix = 'falcon_9_layeredsim_nompor';
csv_dir     = 'falcon_9_tracer_files';%
cases       = 1:18;
%cases       = setdiff(1:18, [4 21]);
timesteps   = 1:250;

% --- Ejecta velocity gate (vertical component) ---
min_ejecta_velocity = 40.25;    % m/s  (clears 500 m on Moon)
max_ejecta_velocity = 1000;   % m/s  (clears 100 km on Moon)
max_path_length     = 2500;     % m

% --- Slice geometry ---
slice_width  = pi/16;
slice_offset = 0;

% --- Cloning & jitter ---
clonesPer    = 10;
pct_radial   = 5;
pct_vertical = 5;
angJitterDeg = 3;
phiUniform   = false;
keep_in_slice = true;

% --- Dynamics ---
dt    = 0.1;    % s
steps = 9000;
g     = 1.62;   % m/s^2

% --- Recording ---
times_list = unique([0:5:1000]);
recordTraj = true;
pe         = 100;

% --- Impactor grain model (NASA SBM) ---
rho_al   = 2700;    % kg/m^3  aluminium
v_impact = 2430;    % m/s

%% -------------------- Load CSVs for all four components ----------------
fprintf('Loading CSVs from %s ...\n', csv_dir);

raw_target_spike     = [];
raw_target_curtain   = [];
raw_impactor_spike   = [];
raw_impactor_curtain = [];

components = {'target_spike','target_curtain','impactor_spike','impactor_curtain'};

for c = cases
    fprintf('  Loading case %d ...\n', c);
    for t = timesteps
        for comp = components
            fn = fullfile(csv_dir, sprintf('%s_case_%d_%s_%d.csv', ...
                          file_prefix, c, comp{1}, t));
            if isfile(fn)
                raw = readmatrix(fn, 'Delimiter', ',');
                if ~isempty(raw) && size(raw,2) >= 6
                    switch comp{1}
                        case 'target_spike'
                            raw_target_spike     = [raw_target_spike;     raw]; %#ok<AGROW>
                        case 'target_curtain'
                            raw_target_curtain   = [raw_target_curtain;   raw]; %#ok<AGROW>
                        case 'impactor_spike'
                            raw_impactor_spike   = [raw_impactor_spike;   raw]; %#ok<AGROW>
                        case 'impactor_curtain'
                            raw_impactor_curtain = [raw_impactor_curtain; raw]; %#ok<AGROW>
                    end
                end
            end
        end
    end
end

fprintf('Loaded rows:\n');
fprintf('  target_spike:     %d\n', size(raw_target_spike,    1));
fprintf('  target_curtain:   %d\n', size(raw_target_curtain,  1));
fprintf('  impactor_spike:   %d\n', size(raw_impactor_spike,  1));
fprintf('  impactor_curtain: %d\n', size(raw_impactor_curtain,1));

if isempty(raw_target_spike) && isempty(raw_target_curtain) && ...
   isempty(raw_impactor_spike) && isempty(raw_impactor_curtain)
    error('No data found. Check csv_dir and file_prefix.');
end

% --- Extract y0 for target components (col 7, initial depth in metres) ---
% Negative values = below surface. Only target CSVs have this column.
y0_raw_target_spike   = [];
y0_raw_target_curtain = [];

if size(raw_target_spike,   2) >= 7
    y0_raw_target_spike   = raw_target_spike(:,   7);
else
    warning('target_spike CSVs missing col 7 (y0). Filling with NaN.');
    y0_raw_target_spike   = nan(size(raw_target_spike,   1), 1);
end

if size(raw_target_curtain, 2) >= 7
    y0_raw_target_curtain = raw_target_curtain(:, 7);
else
    warning('target_curtain CSVs missing col 7 (y0). Filling with NaN.');
    y0_raw_target_curtain = nan(size(raw_target_curtain, 1), 1);
end

%% -------------------- Build all four components ------------------------
fprintf('\nBuilding TARGET SPIKE...\n');
[traj_target_spike, mass_target_spike, y0_target_spike] = build_component( ...
    raw_target_spike, y0_raw_target_spike, ...
    min_ejecta_velocity, max_ejecta_velocity, max_path_length, ...
    clonesPer, pct_radial, pct_vertical, rngSeed, angJitterDeg, phiUniform, ...
    slice_width, slice_offset, keep_in_slice, ...
    dt, steps, g, recordTraj, times_list, pe, 'target_spike');

fprintf('\nBuilding TARGET CURTAIN...\n');
[traj_target_curtain, mass_target_curtain, y0_target_curtain] = build_component( ...
    raw_target_curtain, y0_raw_target_curtain, ...
    min_ejecta_velocity, max_ejecta_velocity, max_path_length, ...
    clonesPer, pct_radial, pct_vertical, rngSeed, angJitterDeg, phiUniform, ...
    slice_width, slice_offset, keep_in_slice, ...
    dt, steps, g, recordTraj, times_list, pe, 'target_curtain');

fprintf('\nBuilding IMPACTOR SPIKE...\n');
[traj_impactor_spike, mass_impactor_spike, ~] = build_component( ...
    raw_impactor_spike, [], ...
    min_ejecta_velocity, max_ejecta_velocity, max_path_length, ...
    clonesPer, pct_radial, pct_vertical, rngSeed, angJitterDeg, phiUniform, ...
    slice_width, slice_offset, keep_in_slice, ...
    dt, steps, g, recordTraj, times_list, pe, 'impactor_spike');

fprintf('\nBuilding IMPACTOR CURTAIN...\n');
[traj_impactor_curtain, mass_impactor_curtain, ~] = build_component( ...
    raw_impactor_curtain, [], ...
    min_ejecta_velocity, max_ejecta_velocity, max_path_length, ...
    clonesPer, pct_radial, pct_vertical, rngSeed, angJitterDeg, phiUniform, ...
    slice_width, slice_offset, keep_in_slice, ...
    dt, steps, g, recordTraj, times_list, pe, 'impactor_curtain');

% -------------------- Sanity check y0 alignment -----------------------
fprintf('\nSanity check y0 alignment:\n');
fprintf('  target_spike   particles: %d,  y0 entries: %d\n', ...
    numel(mass_target_spike),   numel(y0_target_spike));
fprintf('  target_curtain particles: %d,  y0 entries: %d\n', ...
    numel(mass_target_curtain), numel(y0_target_curtain));

assert(numel(y0_target_spike)   == numel(mass_target_spike), ...
    'y0_target_spike length mismatch after cloning.');
assert(numel(y0_target_curtain) == numel(mass_target_curtain), ...
    'y0_target_curtain length mismatch after cloning.');
%% 

% -------------------- Save trajectories --------------------------------
fprintf('\nSaving trajectories...\n');

save('output_trajectories/traj_target_spike_combined.mat', ...
     'traj_target_spike', 'mass_target_spike', ...
     'y0_target_spike', 'times_list', '-v7.3');

save('output_trajectories/traj_target_curtain_combined.mat', ...
     'traj_target_curtain', 'mass_target_curtain', ...
     'y0_target_curtain', 'times_list', '-v7.3');

save('output_trajectories/traj_impactor_spike_combined.mat', ...
     'traj_impactor_spike', 'mass_impactor_spike', ...
     'times_list', '-v7.3');

save('output_trajectories/traj_impactor_curtain_combined.mat', ...
     'traj_impactor_curtain', 'mass_impactor_curtain', ...
     'times_list', '-v7.3');

fprintf('Trajectories saved to output/.\n');
fprintf('  traj_target_spike_combined.mat    -> includes y0_target_spike\n');
fprintf('  traj_target_curtain_combined.mat  -> includes y0_target_curtain\n');
fprintf('  traj_impactor_spike_combined.mat  -> no y0 (impactor has no source depth)\n');
fprintf('  traj_impactor_curtain_combined.mat-> no y0 (impactor has no source depth)\n');

%% -------------------- Reload (optional clean section) ------------------
%%{
clc; clear all;

load('output/traj_target_spike_combined.mat');
load('output/traj_target_curtain_combined.mat');
load('output/traj_impactor_spike_combined.mat');
load('output/traj_impactor_curtain_combined.mat');
%}

%% -------------------- 3D Plume snapshots --------------------------------

col_target_spike     = [0.80  0.47  0.65];
col_target_curtain   = [0.94  0.89  0.26];
col_impactor_spike   = [0.00  0.62  0.45];
col_impactor_curtain = [0.34  0.71  0.91];

snap.sz        = 4;
snap.alpha     = 0.12;
snap.fig_w     = 1200;
snap.fig_h     = 600;
snap.dpi       = 150;
snap.font_size = 12;
snap.out_dir   = 'output';
snap.prefix    = 'plume_four_t';
snap.xlim      = [-5e5  5e5];
snap.ylim      = [-5e5  5e5];
snap.zlim      = [-5e5  5e5];

views = struct( ...
    'name', {'side', 'top'}, ...
    'az',   { 90,      0  }, ...
    'el',   {  0,     90  });

fig = figure('Visible','off', 'Color','w', ...
             'Position', [100 100 snap.fig_w snap.fig_h]);

fprintf('\nRendering plume snapshots...\n');

for frame = 1:numel(times_list)
    time = times_list(frame);

    TS = squeeze(traj_target_spike(frame,    :, :));
    TC = squeeze(traj_target_curtain(frame,  :, :));
    IS = squeeze(traj_impactor_spike(frame,  :, :));
    IC = squeeze(traj_impactor_curtain(frame,:, :));

    clf(fig);

    for v = 1:2
        ax = subplot(1, 2, v, 'Parent', fig);
        hold(ax, 'on');

        scatter3(ax, TS(:,1), TS(:,3), TS(:,2), snap.sz, 'filled', ...
            'MarkerFaceColor', col_target_spike,    'MarkerFaceAlpha', snap.alpha);
        scatter3(ax, TC(:,1), TC(:,3), TC(:,2), snap.sz, 'filled', ...
            'MarkerFaceColor', col_target_curtain,  'MarkerFaceAlpha', snap.alpha);
        scatter3(ax, IS(:,1), IS(:,3), IS(:,2), snap.sz, 'filled', ...
            'MarkerFaceColor', col_impactor_spike,  'MarkerFaceAlpha', snap.alpha);
        scatter3(ax, IC(:,1), IC(:,3), IC(:,2), snap.sz, 'filled', ...
            'MarkerFaceColor', col_impactor_curtain,'MarkerFaceAlpha', snap.alpha);

        view(ax, views(v).az, views(v).el);
        axis(ax, 'equal');
        grid(ax, 'on');
        xlim(ax, snap.xlim); ylim(ax, snap.ylim); zlim(ax, snap.zlim);
        xlabel(ax, 'x (m)'); ylabel(ax, 'z (m)'); zlabel(ax, 'y vertical (m)');
        title(ax, sprintf('%s   t = %g s', views(v).name, time), ...
              'FontSize', snap.font_size);

        if v == 1
            legend(ax, ...
                {'Target spike','Target curtain','Impactor spike','Impactor curtain'}, ...
                'Location','northeast', 'FontSize', 9);
        end
    end

    set(fig, 'Visible','off');
    outpng = fullfile(snap.out_dir, sprintf('%s%03g.png', snap.prefix, time));
    exportgraphics(fig, outpng, 'Resolution', snap.dpi);

    fprintf('  Saved frame %d/%d  (t = %g s)\n', frame, numel(times_list), time);
end

close(fig);
fprintf('\nDone. Snapshots saved to %s/%s*.png\n', snap.out_dir, snap.prefix);

%% ========================================================================
% LOCAL FUNCTIONS
% ========================================================================

function [filt, extra, mask_filt, mask_extra] = filter_ejecta(raw, v_min, v_max, path_max)
    mask_filt  = raw(:,4) >= v_min & raw(:,4) <= v_max & raw(:,5) < path_max;
    mask_extra = raw(:,4) >  v_max & raw(:,5) < path_max;
    filt  = raw(mask_filt,  :);
    extra = raw(mask_extra, :);
end


function [traj_full, mass_out, y0_out] = build_component( ...
        raw, y0_raw, v_min, v_max, path_max, ...
        clonesPer, pct_r, pct_v, rngSeed, angJit, phiUnif, ...
        slice_w, slice_off, keep_slice, ...
        dt, steps, g, recordTraj, times_list, pe, label)

    [filt, ~, mask_filt, ~] = filter_ejecta(raw, v_min, v_max, path_max);
    fprintf('  [%s] filtered: %d primary particles\n', label, size(filt,1));

    % Apply same filter to y0
    if ~isempty(y0_raw)
        y0_filt = y0_raw(mask_filt);
    else
        y0_filt = [];
    end

    % Build, jitter, collapse
    parts   = make_particles_from_data(filt, 42, slice_w, slice_off);
    parts_j = split_and_jitter_particles(parts, clonesPer, pct_r, pct_v, ...
                  rngSeed, true, angJit, phiUnif, slice_w, slice_off, keep_slice);

    [~, parts_comb] = generate_jitters_and_collapse(parts_j, parts, ...
                  clonesPer, pct_r, pct_v, rngSeed, angJit, phiUnif, ...
                  slice_w, slice_off, keep_slice, true);

    Np_out   = numel(parts_comb.mass);
    Np_filt  = size(filt, 1);

    % Replicate y0 using the ACTUAL expansion factor from the pipeline
    if ~isempty(y0_filt)
        actual_factor = Np_out / Np_filt;

        if mod(Np_out, Np_filt) ~= 0
            error(['[%s] Expansion factor is not an integer: %d particles / %d filtered = %.4f. ' ...
                   'Cannot safely replicate y0.'], label, Np_out, Np_filt, actual_factor);
        end

        fprintf('  [%s] Actual expansion factor: %dx (%d -> %d particles)\n', ...
            label, actual_factor, Np_filt, Np_out);

        y0_out = repmat(y0_filt(:), actual_factor, 1);

        assert(numel(y0_out) == Np_out, ...
            '[%s] y0 still mismatched after repmat. Something unexpected.', label);

        fprintf('  [%s] y0 attached: depth range [%.2f, %.2f] m\n', ...
            label, min(y0_out), max(y0_out));
    else
        y0_out = [];
    end

    % Propagate
    [parts_comb, traj_full, ~, ~, ~] = move_particles_3d(parts_comb, dt, steps, g, ...
                  recordTraj, times_list, ...
                  'progress', true, 'progressEvery', pe, 'label', label);

    mass_out = parts_comb.mass;
    fprintf('  [%s] done. Particles: %d\n', label, numel(mass_out));
end