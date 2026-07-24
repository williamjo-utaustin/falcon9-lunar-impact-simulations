%% run_column_density_target_sizebins.m
% Computes and saves column density for TARGET material only:
%   (1) target_spike        (with per-size-bin grids, col_bins)
%   (2) target_curtain      (with per-size-bin grids, col_bins)
%   (3) total target        (both summed, grains/m^2)
%   (4) per-SIZE-BIN maps   (spike + curtain summed, one 2D map per bin)
% Tracks peak target column density vs time and its location
% relative to the impact point.
%
% Target -> Apollo 16 PSD over 10 bins (1-1600 um diameters),
%           layer-dependent bulk density from iSALE ALPHA0

clc;
clear;

%% ================= PATHS =========================
addpath(genpath('src'));
rehash;

%% ================= USER SETTINGS =================
g           = 1.62;      % m/s^2
rho_solid   = 3100;      % kg/m^3  solid grain density (lun_reg EOS)
v_impact    = 2430;      % m/s

outdir = 'output_column_density_target';
if ~exist(outdir, 'dir'), mkdir(outdir); end

inputDir = "output_trajectories/";

%% ================= LOAD DATA ======================

load(inputDir + "traj_target_spike_combined.mat");
load(inputDir + "traj_target_curtain_combined.mat");

total_steps = size(traj_target_spike, 1);
fprintf('Total recorded frames: %d\n', total_steps);
fprintf('Time range: %.1f to %.1f s\n', times_list(1), times_list(end));

y0_target_spike   = load(inputDir + "traj_target_spike_combined.mat",   'y0_target_spike').y0_target_spike;
y0_target_curtain = load(inputDir + "traj_target_curtain_combined.mat", 'y0_target_curtain').y0_target_curtain;

depth_target_spike   = -y0_target_spike;
depth_target_curtain = -y0_target_curtain;

fprintf('Target spike tracers:     %d\n', size(traj_target_spike,   2));
fprintf('Target curtain tracers:   %d\n', size(traj_target_curtain, 2));

%% ================= GEOMETRY ======================
R_moon = 1737.4e3;
srclat = -84.675;  srclon = -48.703;
[x_src, y_src, z_src] = latlon2xyz(srclat, srclon, R_moon, false);

% Impact point in the FMMC frame (grid origin by default)
impact_x_m = 0;
impact_y_m = 0;

%% ================= LAYER DENSITY MODEL ==================================
layer_z_top  = [0.000, 0.325, 0.750, 1.250, 1.800];
layer_z_bot  = [0.325, 0.750, 1.250, 1.800,   Inf];
layer_alpha0 = [1.63013, 1.67275, 1.69934, 1.757464, 2.020014];
rho_layer    = rho_solid ./ layer_alpha0;

fprintf('\n--- Target layer bulk densities ---\n');
for k = 1:numel(rho_layer)
    fprintf('  Layer %d  z=[%.3f, %.3f] m  alpha0=%.5f  rho=%.1f kg/m^3\n', ...
        k, layer_z_top(k), layer_z_bot(k), layer_alpha0(k), rho_layer(k));
end

rho_per_tracer_spike   = assign_layer_density( ...
    depth_target_spike,   layer_z_top, layer_z_bot, rho_layer);
rho_per_tracer_curtain = assign_layer_density( ...
    depth_target_curtain, layer_z_top, layer_z_bot, rho_layer);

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

% 10-bin edges (diameters, um) — canonical set, matches Mie script
edges_tgt_um = [1, 2, 4, 9, 19, 40, 84, 175, 366, 765, 1600];
bins_tgt_um  = [edges_tgt_um(1:end-1)', edges_tgt_um(2:end)'];
Nb_tgt       = size(bins_tgt_um, 1);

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

%% ================= 3D GRID SETTINGS =====================================

manual_grid = true;

if manual_grid
    x_lo  = -800e3;   x_hi = 800e3;
    y_lo  = -200e3;   y_hi = 200e3;
    z_lo  = -800e3;   z_hi = 800e3;
    res_m = 5e3;
else
    pad_frac = 0.10;
    all_pos  = reshape(traj_target_spike(1,:,:), [], 3);
    x_min = min(all_pos(:,1));  x_max = max(all_pos(:,1));
    y_min = min(all_pos(:,2));  y_max = max(all_pos(:,2));
    z_min = min(all_pos(:,3));  z_max = max(all_pos(:,3));
    dx = x_max-x_min;  dy = y_max-y_min;  dz = z_max-z_min;
    x_lo = x_min-pad_frac*dx;  x_hi = x_max+pad_frac*dx;
    y_lo = y_min-pad_frac*dy;  y_hi = y_max+pad_frac*dy;
    z_lo = z_min-pad_frac*dz;  z_hi = z_max+pad_frac*dz;
    res_m = max([dx,dy,dz]) / 200;
end

fprintf('\nGrid: X[%.0f,%.0f] Y[%.0f,%.0f] Z[%.0f,%.0f] km  res=%.1f km\n', ...
    x_lo/1e3,x_hi/1e3, y_lo/1e3,y_hi/1e3, z_lo/1e3,z_hi/1e3, res_m/1e3);

x_edges = (x_lo : res_m : x_hi + res_m);
y_edges = (y_lo : res_m : y_hi + res_m);
z_edges = (z_lo : res_m : z_hi + res_m);

Nx = numel(x_edges) - 1;
Ny = numel(y_edges) - 1;
Nz = numel(z_edges) - 1;

x_km = (x_edges(1:end-1) + res_m/2) / 1e3;
y_km = (y_edges(1:end-1) + res_m/2) / 1e3;
z_km = (z_edges(1:end-1) + res_m/2) / 1e3;

if Nx*Ny*Nz*Nb_tgt*4 > 4e9
    error('Grid too large (>4 GB). Increase res_m or shrink the bounding box.');
end

%% ================= COLORMAP =============================================

cbar_min = 0;
cbar_max = 12;
apply_blur = true;
sigma_px   = 0.25;

ctrl_pts = [0.19 0.07 0.23;
            0.13 0.59 0.98;
            0.18 0.93 0.59;
            0.98 0.75 0.10;
            0.71 0.01 0.15];
cmap = interp1(linspace(0,1,5), ctrl_pts, linspace(0,1,256));

%% ================= TIME LOOP ============================================

t_start     = 1;
t_end       = total_steps;
t_inc       = 1;
save_frames = true;

% --- peak-tracking arrays ---
peak_col   = NaN(total_steps, 1);
peak_x_km  = NaN(total_steps, 1);
peak_y_km  = NaN(total_steps, 1);
peak_r_km  = NaN(total_steps, 1);
t_arr      = NaN(total_steps, 1);

for t_step = t_start : t_inc : t_end

    t_phys = times_list(t_step);
    t_arr(t_step) = t_phys;
    fprintf('\n--- t_step = %d  (t = %.1f s) ---\n', t_step, t_phys);

    % --- target component grain column densities (per-bin grids kept) ---
    [colb_ts, col_tgt_spike, ok_ts] = compute_col_density( ...
        traj_target_spike, N_grains_tgt_spike, t_step, ...
        x_edges, y_edges, z_edges, Nx, Ny, Nz, Nb_tgt, res_m, R_moon);

    [colb_tc, col_tgt_curtain, ok_tc] = compute_col_density( ...
        traj_target_curtain,  N_grains_tgt_curtain, t_step, ...
        x_edges, y_edges, z_edges, Nx, Ny, Nz, Nb_tgt, res_m, R_moon);

    % --- total target grain column density ---
    col_total_target = zeros(Nx, Ny, 'single');
    if ok_ts, col_total_target = col_total_target + col_tgt_spike;   end
    if ok_tc, col_total_target = col_total_target + col_tgt_curtain; end

    % --- peak value + location relative to impact ---
    [pk, pk_idx] = max(col_total_target(:));
    if pk > 0
        [pi_x, pi_y] = ind2sub([Nx, Ny], pk_idx);
        peak_col(t_step)  = pk;
        peak_x_km(t_step) = x_km(pi_x);
        peak_y_km(t_step) = y_km(pi_y);
        peak_r_km(t_step) = hypot(x_km(pi_x) - impact_x_m/1e3, ...
                                  y_km(pi_y) - impact_y_m/1e3);
        fprintf('  peak target: %.3e grains/m^2 at (x=%.0f, y=%.0f) km, r=%.0f km\n', ...
            pk, peak_x_km(t_step), peak_y_km(t_step), peak_r_km(t_step));
    else
        fprintf('  peak target: none (no material on grid)\n');
    end

    % ----------------------------------------------------------------
    % Save outputs
    % ----------------------------------------------------------------
    if save_frames

        comp_list = { ...
            'target_spike',   col_tgt_spike,   ok_ts, colb_ts; ...
            'target_curtain', col_tgt_curtain, ok_tc, colb_tc; ...
        };

        for c = 1:size(comp_list, 1)
            label    = comp_list{c,1};
            col_data = comp_list{c,2};
            ok       = comp_list{c,3};
            col_bins = comp_list{c,4};
            if ~ok, fprintf('  [%s] skipped\n', label); continue; end

            [rgb, alpha_map] = render_frame(col_data, apply_blur, sigma_px, ...
                                            cbar_min, cbar_max, cmap);
            imwrite(rgb, fullfile(outdir, sprintf('col_density_%s_t%05d.png', label, t_step)));
            save(fullfile(outdir, sprintf('col_density_%s_step_%05d.mat', label, t_step)), ...
                 'x_km','y_km','rgb','alpha_map','col_data','col_bins');
            fprintf('  [%s] saved\n', label);
        end

        % total target
        if any(col_total_target(:) > 0)
            [rgb_tot, alpha_tot] = render_frame(col_total_target, apply_blur, sigma_px, ...
                                                cbar_min, cbar_max, cmap);
            imwrite(rgb_tot, fullfile(outdir, sprintf('col_density_target_total_t%05d.png', t_step)));
            save(fullfile(outdir, sprintf('col_density_target_total_step_%05d.mat', t_step)), ...
                 'x_km','y_km','rgb_tot','alpha_tot','col_total_target');
            fprintf('  [target total] saved\n');
        end

        % ---------- per-SIZE-BIN maps (spike + curtain summed) ----------
        for b = 1:Nb_tgt
            col_size = zeros(Nx, Ny, 'single');
            if ok_ts, col_size = col_size + colb_ts(:,:,b); end
            if ok_tc, col_size = col_size + colb_tc(:,:,b); end

            if ~any(col_size(:) > 0)
                continue
            end

            label_b = sprintf('target_size_%04.0fum_%04.0fum', ...
                bins_tgt_um(b,1), bins_tgt_um(b,2));

            [rgb_b, alpha_b] = render_frame(col_size, apply_blur, sigma_px, ...
                                            cbar_min, cbar_max, cmap);
            imwrite(rgb_b, fullfile(outdir, sprintf('col_density_%s_t%05d.png', label_b, t_step)));
            save(fullfile(outdir, sprintf('col_density_%s_step_%05d.mat', label_b, t_step)), ...
                 'x_km','y_km','rgb_b','alpha_b','col_size');
        end
        fprintf('  [size bins] saved %d bins\n', Nb_tgt);

    end   % save_frames

end   % time loop

%% ================= PEAK COLUMN DENSITY VS TIME ==========================
save(fullfile(outdir, 'peak_column_density_target.mat'), ...
     't_arr', 'peak_col', 'peak_x_km', 'peak_y_km', 'peak_r_km');

fig = figure('Color', 'w', 'Position', [100 100 900 700]);

subplot(2,1,1);
semilogy(t_arr, peak_col, 'k-', 'LineWidth', 2);
ylabel('Peak column density (grains/m^2)', 'FontSize', 15);
set(gca, 'FontSize', 13);
grid on;
title('Target material', 'FontSize', 15);

subplot(2,1,2);
plot(t_arr, peak_r_km, 'b-', 'LineWidth', 2);
xlabel('Time after impact (s)', 'FontSize', 15);
ylabel('Peak location, distance from impact (km)', 'FontSize', 15);
set(gca, 'FontSize', 13);
grid on;

exportgraphics(fig, fullfile(outdir, 'peak_col_density_vs_time_target.png'), ...
               'Resolution', 300);

[pk_all, pk_t_idx] = max(peak_col);
fprintf('\n===== PEAK SUMMARY (target only) =====\n');
fprintf('Global peak column density: %.3e grains/m^2\n', pk_all);
fprintf('  at t = %.1f s\n', t_arr(pk_t_idx));
fprintf('  at (x, y) = (%.0f, %.0f) km\n', peak_x_km(pk_t_idx), peak_y_km(pk_t_idx));
fprintf('  distance from impact point: %.0f km\n', peak_r_km(pk_t_idx));

fprintf('\nDone.\n')

%% ========================================================================
% LOCAL FUNCTIONS
% ========================================================================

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


function [col_density, col_density_total, ok] = compute_col_density( ...
        traj, N_grains, t_step, ...
        x_edges, y_edges, z_edges, Nx, Ny, Nz, Nb, res_m, R_moon)

    col_density       = zeros(Nx, Ny, Nb, 'single');
    col_density_total = zeros(Nx, Ny,     'single');
    ok = false;

    pos = squeeze(traj(t_step, :, :));
    if ndims(pos) == 3, pos = reshape(pos, [], 3); end

    px = pos(:,1);  py = pos(:,2);  pz = pos(:,3);

    % Valid trajectory entries
    alive = isfinite(px) & isfinite(py) & isfinite(pz) ...
          & ~(px==0 & py==0 & pz==0);
    
    % Local lunar surface (2nd-order tangent-plane approximation)
    y_surface = -(px.^2 + pz.^2) ./ (2*R_moon);
    
    % Keep only airborne particles
    airborne = py > y_surface;
    
    alive = alive & airborne;
    
    fprintf('t = %6.1f s : removed %6d landed particles, %6d airborne\n', ...
            t_step, sum(~airborne & isfinite(py)), sum(alive));
    
    if sum(alive) < 10
        return
    end

    px = px(alive);
    py = py(alive);
    pz = pz(alive);
    
    N_grains_alive = N_grains(alive,:);

    ix = discretize(px, x_edges);
    iy = discretize(py, y_edges);
    iz = discretize(pz, z_edges);

    in_grid = ~isnan(ix) & ~isnan(iy) & ~isnan(iz);
    if ~any(in_grid), return; end

    ix = ix(in_grid);  iy = iy(in_grid);  iz = iz(in_grid);
    N_grains_v = N_grains_alive(in_grid, :);

    lin_idx    = sub2ind([Nx, Ny, Nz], ix, iy, iz);
    grain_grid = zeros(Nx, Ny, Nz, Nb, 'single');

    for b = 1:Nb
        grain_grid(:,:,:,b) = reshape( ...
            accumarray(lin_idx, N_grains_v(:,b), [Nx*Ny*Nz,1], @sum, 0), ...
            Nx, Ny, Nz);
    end

    voxel_vol_m3      = res_m^3;
    num_density       = grain_grid ./ voxel_vol_m3;
    col_density       = squeeze(sum(num_density, 3)) .* res_m;
    col_density_total = sum(col_density, 3);
    ok = true;
end


function [rgb, alpha_map] = render_frame(col_density_total, apply_blur, ...
                                          sigma_px, cbar_min, cbar_max, cmap)
    if apply_blur
        plot_data = gaussblur2(double(col_density_total), sigma_px);
    else
        plot_data = double(col_density_total);
    end

    log_data = log10(plot_data);
    log_data(~isfinite(log_data)) = NaN;
    log_data(log_data < cbar_min) = NaN;
    log_data(log_data > cbar_max) = cbar_max;

    norm_data = (log_data - cbar_min) / (cbar_max - cbar_min);
    norm_data = max(0, min(1, norm_data));
    empty     = isnan(log_data);
    norm_data(empty) = 0;

    ci = max(1, min(256, round(norm_data * 255) + 1));
    ci(empty) = 1;
    [rows, cols] = size(ci);
    rgb = reshape(cmap(ci(:), :), rows, cols, 3);

    for ch = 1:3
        chan = rgb(:,:,ch);
        chan(empty) = 0;
        rgb(:,:,ch) = chan;
    end

    alpha_map        = norm_data .^ 0.5;
    alpha_map(empty) = 0;
end


function out = gaussblur2(img, sigma)
    hw  = ceil(3*sigma);
    x   = -hw:hw;
    k1d = exp(-x.^2 / (2*sigma^2));
    k1d = k1d / sum(k1d);
    tmp = conv2(img, k1d,   'same');
    out = conv2(tmp, k1d.', 'same');
end


function [x, y, z] = latlon2xyz(lat, lon, R, doPlot)
    if nargin < 4, doPlot = false; end
    phi = deg2rad(lat);
    lam = deg2rad(lon);
    x = R * cos(phi) * cos(lam);
    y = R * cos(phi) * sin(lam);
    z = R * sin(phi);
    if doPlot
        hold on
        plot3(x,y,z,'ro','MarkerFaceColor','y','MarkerSize',8);
        text(x,y,z,sprintf(' (%.2f, %.2f)',lat,lon),'Color','w','FontWeight','bold');
        hold off
    end
end