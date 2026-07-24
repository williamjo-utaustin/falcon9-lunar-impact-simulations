%% ============================================================
% plot_cases.m  (single case: Nominal, constant porosity, 0 wt% ice)
% ============================================================
clc; clear all;

rho_s  = 3100;

%% --- Depth array & continuous profiles ---
z               = 0:0.1:10;
rho_bulk        = 1920 * (z + 0.122) ./ (z + 0.18);
porosity_values = 1 - rho_bulk / rho_s;

%% --- Find z_end ---
dphi_dz   = gradient(porosity_values, z);
slope_tol = 1e-2;
idx_flat  = find(abs(dphi_dz) < slope_tol & (1:numel(z)) > 10);
idx_end   = idx_flat(1);
z_end     = z(idx_end);

%% --- Piecewise partition ---
n_parts = 4;
p       = 1.25;
z_edges = z_end * linspace(0,1,n_parts+1).^p;

phi_piecewise = zeros(1, n_parts);
rho_piecewise = zeros(1, n_parts);
for i = 1:n_parts
    idx = z >= z_edges(i) & z < z_edges(i+1);
    phi_piecewise(i) = mean(porosity_values(idx));
    rho_piecewise(i) = mean(rho_bulk(idx));
end

z_mid = 0.5 * (z_edges(1:end-1) + z_edges(2:end));
z_5   = 0.5 * (z_end + 10);
phi_5 = interp1(z, porosity_values, z_5);
rho_5 = interp1(z, rho_bulk, z_5);
z_mid_all = [z_mid, z_5];

%% --- Case N: Nominal (constant porosity, 0 wt% ice) ---
label   = 'Case N: Nominal (0 wt% Ice)';
phi_pw  = phi_piecewise;
phi_val = phi_5;
rho_pw  = rho_piecewise;
rho_val = rho_5;

%% --- Size constants (change these to rescale everything) ---
FS_tick  = 20;   % axis tick labels
FS_label = 22;   % x/y axis labels
FS_title = 22;   % panel titles
FS_leg   = 18;   % legend text
LW_cont  = 2.8;  % continuous profile line
LW_pw    = 3.2;  % piecewise step lines
LW_ref   = 2.2;  % reference lines (rho_s, boundary)
LW_bnd   = 1.2;  % dashed boundary lines
MS       = 11;   % marker size

cmap = [
    0.00  0.45  0.70;   % blue
    0.00  0.70  0.50;   % teal
    0.20  0.70  0.20;   % green
    0.90  0.45  0.00;   % orange
    0.80  0.10  0.10;   % red
];

C_cont = [0.10 0.10 0.10];

row_labels = {'Porosity', 'Bulk density (kg m^{-3})'};
ylims      = {[0.3 0.6], [1400 2000]};

fig    = figure('Position', [50 50 1700 550], 'Color', 'w');
ax_row = cell(2, 1);

row_data = {phi_pw, phi_val; ...
            rho_pw, rho_val};

for row = 1:2
    ax = subplot(1, 2, row);
    ax_row{row} = ax;
    cla(ax);
    hold(ax, 'on');

    ylo = ylims{row}(1);
    yhi = ylims{row}(2);

    %% 1) Colored background bands
    for i = 1:n_parts
        patch(ax, ...
            [z_edges(i) z_edges(i+1) z_edges(i+1) z_edges(i)], ...
            [ylo ylo yhi yhi], cmap(i,:), ...
            'FaceAlpha', 0.18, 'EdgeColor', 'none');
    end
    patch(ax, [z_end 10 10 z_end], [ylo ylo yhi yhi], cmap(end,:), ...
        'FaceAlpha', 0.18, 'EdgeColor', 'none');

    %% 2) Boundary lines
    for i = 1:numel(z_edges)
        plot(ax, [z_edges(i) z_edges(i)], [ylo yhi], ...
            '--', 'Color', [0.35 0.35 0.35], 'LineWidth', LW_bnd);
    end

    %% 3) Continuous profile
    if row == 1
        plot(ax, z, porosity_values, '-', ...
            'Color', C_cont, 'LineWidth', LW_cont);
    else
        plot(ax, z, rho_bulk, '-', ...
            'Color', C_cont, 'LineWidth', LW_cont);
    end

    %% 4) Piecewise step lines and markers
    vals_pw = row_data{row,1};
    val_5   = row_data{row,2};

    for i = 1:n_parts
        c = cmap(i,:);
        plot(ax, [z_edges(i) z_edges(i+1)], [vals_pw(i) vals_pw(i)], ...
            '-', 'Color', c, 'LineWidth', LW_pw);
        plot(ax, z_mid_all(i), vals_pw(i), 'o', ...
            'Color', c, 'MarkerFaceColor', c, ...
            'MarkerEdgeColor', 'w', 'MarkerSize', MS, 'LineWidth', 1.8);
    end
    plot(ax, [z_end 10], [val_5 val_5], '-', ...
        'Color', cmap(end,:), 'LineWidth', LW_pw);
    plot(ax, z_mid_all(end), val_5, 'o', ...
        'Color', cmap(end,:), 'MarkerFaceColor', cmap(end,:), ...
        'MarkerEdgeColor', 'w', 'MarkerSize', MS, 'LineWidth', 1.8);

    %% Formatting
    xlim(ax, [0 10]);
    ylim(ax, [ylo yhi]);
    ax.FontSize   = FS_tick;
    ax.TickDir    = 'out';
    ax.GridAlpha  = 0.25;
    ax.Layer      = 'top';
    ax.LineWidth  = 1.2;
    grid(ax, 'on');

    xlabel(ax, 'Depth (m)', 'FontSize', FS_label);
    ylabel(ax, row_labels{row}, 'FontSize', FS_label);
end

%% --- Legends on both panels ---
% Row 1: porosity
ax_leg1 = ax_row{1};
h1a = plot(ax_leg1, NaN, NaN, '-', 'Color', C_cont, 'LineWidth', LW_cont);
h1b = plot(ax_leg1, NaN, NaN, '-o', 'Color', cmap(1,:), ...
    'MarkerFaceColor', cmap(1,:), 'MarkerEdgeColor', 'w', ...
    'MarkerSize', MS, 'LineWidth', LW_pw);
legend(ax_leg1, [h1a, h1b], ...
    {'Apollo 16 nominal profile', 'Piecewise segment average'}, ...
    'Location',  'northeast', ...
    'FontSize',   FS_leg, ...
    'Box',        'on', ...
    'EdgeColor',  [0.3 0.3 0.3]);

% Row 2: bulk density
ax_leg2 = ax_row{2};
h2a = plot(ax_leg2, NaN, NaN, '-', 'Color', C_cont, 'LineWidth', LW_cont);
h2b = plot(ax_leg2, NaN, NaN, '-o', 'Color', cmap(1,:), ...
    'MarkerFaceColor', cmap(1,:), 'MarkerEdgeColor', 'w', ...
    'MarkerSize', MS, 'LineWidth', LW_pw);

%% --- Link y-axis across columns (was x-axis when stacked in rows) ---
linkaxes([ax_row{:}], 'x');

set(fig, 'PaperUnits', 'inches', 'PaperPosition', [0 0 17 5.5]);