clc; clear all;

%% -------------------- Load target trajectory outputs --------------------
fprintf('Loading target trajectory outputs...\n');
load('output_trajectories/traj_target_spike_combined.mat');
load('output_trajectories/traj_target_curtain_combined.mat');

assert(isequal(size(traj_target_spike,1), size(traj_target_curtain,1)), ...
    'target_spike and target_curtain have different numbers of recorded frames.');

%% -------------------- Per-tracer bulk density from depth of origin ------
rho_solid = 3100;    % kg/m^3, solid grain density (lun_reg EOS)

layer_z_top  = [0.000, 0.325, 0.750, 1.250, 1.800];
layer_z_bot  = [0.325, 0.750, 1.250, 1.800,   Inf];
layer_alpha0 = [1.63013, 1.67275, 1.69934, 1.757464, 2.020014];
rho_layer    = rho_solid ./ layer_alpha0;

depth_target_spike   = -y0_target_spike;
depth_target_curtain = -y0_target_curtain;

rho_per_tracer_spike   = assign_layer_density( ...
    depth_target_spike,   layer_z_top, layer_z_bot, rho_layer);
rho_per_tracer_curtain = assign_layer_density( ...
    depth_target_curtain, layer_z_top, layer_z_bot, rho_layer);

fprintf('Layer densities: %.0f to %.0f kg/m^3 across %d layers\n', ...
    min(rho_layer), max(rho_layer), numel(rho_layer));

%% ================= TARGET GRAIN MODEL — Apollo 16 PSD ==================
fprintf('\n--- Target grain model: Apollo 16 PSD, 10 bins ---\n');
filename = 'a16_dataset.csv';
T_csv    = readtable(filename, 'VariableNamingRule', 'preserve');
A        = table2array(T_csv);
isNum = false(1, size(A,2));
for j = 1:size(A,2)
    isNum(j) = sum(isfinite(A(:,j))) / size(A,1) > 0.7;
end
A = A(:, isNum);
X_psd = A(:,1);   F_psd = A(:,2);
mask_psd    = isfinite(X_psd) & isfinite(F_psd);
X_psd       = X_psd(mask_psd);   F_psd = F_psd(mask_psd);
[X_psd, si] = sort(X_psd);       F_psd = F_psd(si);
if max(F_psd) > 1, F_psd = F_psd / 100; end

[edges_tgt_um, bins_tgt_um, Nb_tgt] = target_grain_size_bins();

Fbin_tgt = interp1(X_psd, F_psd, bins_tgt_um, 'linear', 'extrap');
fM_tgt   = Fbin_tgt(:,2) - Fbin_tgt(:,1);
fM_tgt(fM_tgt < 0) = 0;
fM_tgt   = fM_tgt / sum(fM_tgt);
d_mean_um_tgt = mean(bins_tgt_um, 2)';
d_mean_m_tgt  = d_mean_um_tgt * 1e-6;
disp(table(bins_tgt_um(:,1), bins_tgt_um(:,2), fM_tgt, d_mean_um_tgt', ...
'VariableNames', {'d_min_um','d_max_um','fM','d_mean_um'}))

m_grain_tgt_spike   = rho_per_tracer_spike   .* (pi/6) .* d_mean_m_tgt.^3;
m_grain_tgt_curtain = rho_per_tracer_curtain .* (pi/6) .* d_mean_m_tgt.^3;

N_grains_tgt_spike   = (mass_target_spike   .* fM_tgt') ./ m_grain_tgt_spike;
N_grains_tgt_curtain = (mass_target_curtain .* fM_tgt') ./ m_grain_tgt_curtain;

N_grains_tgt_spike(  N_grains_tgt_spike   < 0) = 0;
N_grains_tgt_curtain(N_grains_tgt_curtain < 0) = 0;

%% -------------------- Combine spike + curtain ---------------------------
traj_target_combined = cat(2, traj_target_spike, traj_target_curtain);
N_grains_combined     = [N_grains_tgt_spike; N_grains_tgt_curtain];   % [Nparticles x Nsize]
m_grain_combined      = [m_grain_tgt_spike;  m_grain_tgt_curtain];    % [Nparticles x Nsize]

fprintf('\nCombined target particles: %d (spike: %d, curtain: %d)\n', ...
    size(N_grains_combined,1), numel(mass_target_spike), numel(mass_target_curtain));

%% -------------------- Configuration --------------------------------------
slice_width = pi/16;
n_bins = 200;
r_min  = 1;      % m
r_max  = 2e5;    % m
g_moon = 1.62;   % m/s^2 — must match what move_particles_3d actually used

%% -------------------- Bin grain counts + energy by landing distance ------
fprintf('\nBinning grain counts and landing energy by distance...\n');
[count_flux, energy_flux, range_bounds, range_mid, stats] = ...
    bin_grain_counts_and_energy_by_landing_distance( ...
        traj_target_combined, N_grains_combined, m_grain_combined, ...
        times_list, g_moon, slice_width, n_bins, r_min, r_max);

fprintf('Still aloft: %.2f%% of particles, %.2f%% of total grain count (excluded)\n', ...
    100*stats.frac_aloft_count, 100*stats.frac_aloft_grains);


%% -------------------- Group fine bins by order of magnitude ---------------
order_of_mag = floor(log10(d_mean_um_tgt));
unique_orders = unique(order_of_mag);
Ngroup = numel(unique_orders);

group_idx = cell(1, Ngroup);
group_labels = cell(1, Ngroup);
for g_i = 1:Ngroup
    ord = unique_orders(g_i);
    cols = find(order_of_mag == ord);
    group_idx{g_i} = cols;
    group_labels{g_i} = sprintf('O(10^{%d}) \\mum  (%.0f - %.0f \\mum)', ...
        ord, edges_tgt_um(cols(1)), edges_tgt_um(cols(end)+1));
end

% flux is additive/extensive, so grouping = summing the fine-bin columns
% (unlike mean-energy-per-particle, which needed weighted averaging first)
count_flux_grp  = zeros(Ngroup, n_bins);
energy_flux_grp = zeros(Ngroup, n_bins);
for g_i = 1:Ngroup
    count_flux_grp(g_i,:)  = sum(count_flux(group_idx{g_i}, :), 1);
    energy_flux_grp(g_i,:) = sum(energy_flux(group_idx{g_i}, :), 1);
end

base_colors = [0.00 0.45 0.74;   % blue
               1.00 0.50 0.00;   % orange
               0.47 0.67 0.19;   % green
               0.64 0.08 0.18];  % red
base_linestyles = {'-', ':', '--', '-.'};

if Ngroup <= size(base_colors,1)
    group_colors = base_colors(1:Ngroup, :);
    group_linestyles = base_linestyles(1:Ngroup);
else
    group_colors = turbo(Ngroup);
    group_linestyles = repmat({'-'}, 1, Ngroup);
end

%% -------------------- Derive mean energy per particle ---------------------
% mean energy per landing particle = total energy / total count, per bin.
% This is exactly energy_flux ./ count_flux since both are divided by the
% same ring area -- the area cancels, so no separate weighted-mean
% calculation is needed here (unlike computing this quantity from raw
% per-tracer data, where order of operations matters).
mean_energy_grp = energy_flux_grp ./ count_flux_grp;
mean_energy_grp(count_flux_grp == 0) = NaN;   % avoid 0/0 -> plot gaps instead of false zeros

%% -------------------- Combined figure: count flux + mean energy ----------
fig = figure('Color','w','Position',[100 100 1500 700]);
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% ---- panel 1: count flux ----
ax1 = nexttile(tl, 1);
hold(ax1, 'on')
for g_i = 1:Ngroup
    loglog(ax1, range_mid, count_flux_grp(g_i,:), group_linestyles{g_i}, ...
        'Color', group_colors(g_i,:), 'LineWidth', 3, 'DisplayName', group_labels{g_i});
end
set(ax1, 'XScale','log', 'YScale','log', 'FontSize', 18, ...
    'XMinorGrid', 'off', 'YMinorGrid', 'off', 'Box', 'on')
xlabel(ax1, 'Distance from impact point (m)', 'FontSize', 20)
ylabel(ax1, 'Landing particle count flux (#/m^2)', 'FontSize', 20)
grid(ax1, 'on')
legend(ax1, 'Location','southwest', 'FontSize', 14)
title(ax1, '(a) Count flux', 'FontSize', 20)

% ---- panel 2: mean energy per particle ----
ax2 = nexttile(tl, 2);
hold(ax2, 'on')
for g_i = 1:Ngroup
    valid_bins = ~isnan(mean_energy_grp(g_i,:)) & (mean_energy_grp(g_i,:) > 0);
    loglog(ax2, range_mid(valid_bins), mean_energy_grp(g_i,valid_bins), group_linestyles{g_i}, ...
        'Color', group_colors(g_i,:), 'LineWidth', 3, 'DisplayName', group_labels{g_i});
end
set(ax2, 'XScale','log', 'YScale','log', 'FontSize', 18, ...
    'XMinorGrid', 'off', 'YMinorGrid', 'off', 'Box', 'on')
xlabel(ax2, 'Distance from impact point (m)', 'FontSize', 20)
ylabel(ax2, 'Mean landing energy per particle (J)', 'FontSize', 20)
grid(ax2, 'on')
title(ax2, '(b) Mean energy per particle', 'FontSize', 20)

exportgraphics(fig, 'raw_plots/figure_S4_landing_flux.png', 'Resolution', 300);
fprintf('Saved output/landing_flux_combined_v5.png\n');

%% ========================================================================
% LOCAL FUNCTIONS
% ========================================================================

function [count_flux, energy_flux, range_bounds, range_mid, landing_stats] = ...
    bin_grain_counts_and_energy_by_landing_distance(traj, N_grains, m_grain, ...
                                                      times_list, g, slice_width, ...
                                                      n_bins, r_min, r_max)
% BIN_GRAIN_COUNTS_AND_ENERGY_BY_LANDING_DISTANCE  Bins precomputed
% per-particle, per-size-bin grain counts AND their landing kinetic energy
% into radial rings, giving both #/m^2 and J/m^2 landing flux vs. distance,
% split by grain size.
%
% Landing velocity is reconstructed EXACTLY (not finite-differenced) from
% the two trajectory snapshots bracketing the landing crossing: horizontal
% velocity is constant throughout flight, and vertical velocity is linear
% under constant g, so both are recovered exactly from the same two
% snapshots used for landing-position interpolation. This only holds if
% move_particles_3d used simple constant-g ballistics between recorded
% snapshots (no drag, no non-constant g).

    Npart = size(traj, 2);
    Nsize = size(N_grains, 2);

    if size(N_grains,1) ~= Npart || size(m_grain,1) ~= Npart
        error('N_grains/m_grain row count must match traj''s particle count (%d).', Npart);
    end
    if ~isequal(size(N_grains), size(m_grain))
        error('N_grains and m_grain must be the same size ([Nparticles x Nsize]).');
    end

    x = traj(:,:,1);
    y = traj(:,:,2);
    z = traj(:,:,3);

    r_land = nan(Npart, 1);
    v_land = nan(Npart, 1);
    still_aloft = false(Npart, 1);

    for p = 1:Npart
        yp = y(:,p);
        landed_idx = find(yp(2:end) <= 0, 1, 'first');
        if isempty(landed_idx)
            still_aloft(p) = true;
            continue
        end
        k = landed_idx + 1;
        k_prev = k - 1;

        dt = times_list(k) - times_list(k_prev);
        if dt <= 0
            still_aloft(p) = true;
            continue
        end

        y0 = yp(k_prev); y1 = yp(k);

        if y1 == y0
            frac = 0;
        else
            frac = y0 / (y0 - y1);
        end
        frac = max(0, min(1, frac));
        t_frac = frac * dt;

        x_land = x(k_prev,p) + frac * (x(k,p) - x(k_prev,p));
        z_land = z(k_prev,p) + frac * (z(k,p) - z(k_prev,p));
        r_land(p) = sqrt(x_land^2 + z_land^2);

        vx = (x(k,p) - x(k_prev,p)) / dt;
        vz = (z(k,p) - z(k_prev,p)) / dt;

        vy_at_kprev = (y1 - y0 + 0.5*g*dt^2) / dt;
        vy_land = vy_at_kprev - g * t_frac;

        v_land(p) = sqrt(vx^2 + vz^2 + vy_land^2);
    end

    total_grains_per_particle = sum(N_grains, 2);

    landing_stats.r_land = r_land;
    landing_stats.v_land = v_land;
    landing_stats.still_aloft = still_aloft;
    landing_stats.frac_aloft_count  = sum(still_aloft) / Npart;
    landing_stats.frac_aloft_grains = sum(total_grains_per_particle(still_aloft)) / ...
                                      sum(total_grains_per_particle);

    if landing_stats.frac_aloft_count > 0.01
        warning(['bin_grain_counts_and_energy_by_landing_distance: %.1f%% of particles ' ...
                 '(%.1f%% of total grain count) never landed and were excluded.'], ...
                 100*landing_stats.frac_aloft_count, 100*landing_stats.frac_aloft_grains);
    end

    range_bounds = logspace(log10(r_min), log10(r_max), n_bins+1)';
    range_mid    = sqrt(range_bounds(1:end-1) .* range_bounds(2:end));

    wedge_frac = slice_width / (2*pi);
    ring_area  = wedge_frac * pi * (range_bounds(2:end).^2 - range_bounds(1:end-1).^2);

    E_grain = 0.5 * m_grain .* (v_land .^ 2);

    valid = ~isnan(r_land);
    r_valid = r_land(valid);
    N_valid = N_grains(valid, :);
    E_valid = E_grain(valid, :);

    l_idx = discretize(r_valid, range_bounds);
    keep = ~isnan(l_idx);
    l_idx   = l_idx(keep);
    N_valid = N_valid(keep, :);
    E_valid = E_valid(keep, :);

    count_flux  = zeros(Nsize, n_bins);
    energy_flux = zeros(Nsize, n_bins);

    for b = 1:n_bins
        in_bin = (l_idx == b);
        if any(in_bin)
            count_flux(:,b)  = sum(N_valid(in_bin, :), 1)' / ring_area(b);
            energy_flux(:,b) = sum(N_valid(in_bin, :) .* E_valid(in_bin, :), 1)' / ring_area(b);
        end
    end
end

function rho_out = assign_layer_density(depth, z_top, z_bot, rho_layer)
    rho_out = ones(numel(depth), 1) * rho_layer(1);
    for k = 1:numel(rho_layer)
        in_layer = (depth >= z_top(k)) & (depth < z_bot(k));
        rho_out(in_layer) = rho_layer(k);
    end
    deep = depth >= z_bot(end);
    if any(deep)
        warning('%d tracers below deepest layer — using deepest layer density.', sum(deep));
        rho_out(deep) = rho_layer(end);
    end
end

function [edges_um, bins_um, Nb] = target_grain_size_bins()
% TARGET_GRAIN_SIZE_BINS  Canonical 10-bin Apollo-16-derived grain size
% edges (diameters, um), shared across run_mie_IF_full.m and all
% landing-flux/energy post-processing scripts. Keep this as the single
% source of truth for bin edges — if you ever change resolution or range,
% update it here only, rather than in every script that uses it.

    edges_um = [1, 2, 4, 9, 19, 40, 84, 175, 366, 765, 1600];
    bins_um  = [edges_um(1:end-1)', edges_um(2:end)'];
    Nb       = size(bins_um, 1);
end