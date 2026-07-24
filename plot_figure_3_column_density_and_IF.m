clear; clc;

% =========================================================
% CONSTANTS
% =========================================================
R   = 1737400;
lat =  16.3;
lon = -88.7;

% =========================================================
% USER SETTINGS
% =========================================================
field_key   = 'IF';           % switched from column density to I/F
combo_label = 'IF_combined';

input_dir  = 'output_IF\';
colden_dir = 'output_column_density_target\';
components = {'target_spike', 'target_curtain'};   % colden components to sum
step_ref   = 61;   % step used to measure I/F -> N conversion
out_single = fullfile('raw_plots', sprintf('figure_3_%s_global_single.png', combo_label));
out_zoom   = fullfile('raw_plots', sprintf('figure_3_%s_zoom_9panel.png',   combo_label));

panel_steps = [3, 6, 11, 21, 41, 61, 81, 101, 121];
panel_tags  = {'(a)', '(b)', '(c)', '(d)', '(e)', '(f)', '(g)', '(h)', '(i)'};

apply_blur = true;
sigma_px   = 0.25;

y_span = 2e6 - 1.5e6;      % 0.5e6, from ylim [-2e6, -1.5e6]
z_span = 0.8e6 - 0.2e6;    % 0.6e6, from zlim [0.2e6, 0.8e6]
% =========================================================
% FILE MAP  (single I/F field, no component summing)
% =========================================================
patt = sprintf('%sIF_data_step_*.mat', input_dir);
mf   = dir(patt);
if isempty(mf)
    error('No .mat files found for field "%s" in:\n  %s', field_key, input_dir);
end
file_map = containers.Map('KeyType', 'double', 'ValueType', 'char');
for k = 1:numel(mf)
    tok = regexp(mf(k).name, 'step_(\d+)\.mat', 'tokens');
    file_map(str2double(tok{1}{1})) = fullfile(mf(k).folder, mf(k).name);
end
for s = panel_steps
    if ~isKey(file_map, s)
        error('Step %d missing for field "%s".', s, field_key);
    end
end

% =========================================================
% MEASURE log10_K  (I/F = K * N in the optically thin limit)
% Compares the I/F map with the summed target column density
% at step_ref, pixel by pixel.
% =========================================================
if_ref = load_frame(file_map(step_ref), field_key);
N_ref  = [];
for ci = 1:numel(components)
    cf = dir(sprintf('%scol_density_%s_step_%05d.mat', colden_dir, components{ci}, step_ref));
    if isempty(cf)
        error('Column density file missing: component "%s", step %d in\n  %s', ...
              components{ci}, step_ref, colden_dir);
    end
    q = load_colden(fullfile(cf(1).folder, cf(1).name));
    if isempty(N_ref), N_ref = double(q);
    else,              N_ref = N_ref + double(q);
    end
end
if ~isequal(size(N_ref), size(if_ref.col))
    error('Grid mismatch between I/F and column density at step %d.', step_ref);
end
IFr = double(if_ref.col);
ok  = isfinite(IFr) & isfinite(N_ref) & IFr > 0 & N_ref > 0;
dK  = log10(IFr(ok)) - log10(N_ref(ok));
log10_K = median(dK);
fprintf('log10_K = %.3f (std %.3g dex; ~0 std means strict proportionality)\n', ...
        log10_K, std(dK));

% =========================================================
% GEOMETRY / TEXTURE / COLORMAP
% =========================================================
c = R * [cosd(lat)*cosd(lon), cosd(lat)*sind(lon), sind(lat)];
n = c / norm(c);
east  = [-sind(lon), cosd(lon), 0];
east  = east - dot(east, n)*n;
east  = east / norm(east);
north = cross(n, east);
north = north / norm(north);

tex_file = 'lroc_color_poles_1k.jpg';
moon_tex = flipud(imread(tex_file));

sun_angle = -80;
sHat      = [cosd(sun_angle), sind(sun_angle), 0];


cmap = hot(256);

% I/F spans a much smaller dynamic range than column density (#/m^2),
% so the colorbar limits are set to match the earlier single-panel I/F figure.
cbar_min = -10;
cbar_max = -2;

[sx, sy, sz] = sphere(256);

% =========================================================
% PRECOMPUTE ALL FRAMES
% =========================================================
n_pan  = numel(panel_steps);
n_cols = 3;
n_rows = ceil(n_pan / n_cols);
frames = cell(n_pan, 1);

for r = 1:n_pan
    step = panel_steps(r);
    p    = load_frame(file_map(step), field_key);

    if isfield(p, 't_phys'), t_sec = p.t_phys;
    else,                    t_sec = (step - 1) * 5;
    end

    [rgb, alpha_map] = render_frame(p.col, apply_blur, sigma_px, ...
                                    cbar_min, cbar_max, cmap);

    [X, Y]     = ndgrid(p.x_km, p.y_km);
    dx         = X * 1000;
    dy_surface = max(Y * 1000, 0);

    theta     = 90;
    sheet_dir = cosd(theta)*east + sind(theta)*north;

    bx = c(1) + dx*sheet_dir(1);
    by = c(2) + dx*sheet_dir(2);
    bz = c(3) + dx*sheet_dir(3);
    r_base = sqrt(bx.^2 + by.^2 + bz.^2);
    bx = bx ./ r_base * R;
    by = by ./ r_base * R;
    bz = bz ./ r_base * R;

    frames{r} = struct( ...
        'Xw', bx + (bx/R).*dy_surface, ...
        'Yw', by + (by/R).*dy_surface, ...
        'Zw', bz + (bz/R).*dy_surface, ...
        'rgb', rgb, 'alpha', alpha_map, 't', t_sec);
    fprintf('Loaded step %d (t = %.0f s)\n', step, t_sec);
end


%%

% =========================================================
% FIGURE 1 — ZOOM VIEWS (3 x 3)
% =========================================================
close(findobj('Type','figure','Name','fig2zoom'));
fig2 = figure('Color', 'w', 'Renderer', 'opengl', 'Name', 'fig2zoom', ...
              'Units', 'normalized', 'Position', [0.10 0.04 0.70 1.25]);

tl2 = tiledlayout(fig2, n_rows, n_cols, 'TileSpacing', 'compact', 'Padding', 'compact');
tl2.OuterPosition = [0, 0.16, 1, 0.84];
alt_km  = [50, 100, 150, 200];
n_pts   = 500;
arc_ang = linspace(-15, 15, n_pts);

for r = 1:n_pan
    ax2 = nexttile(tl2, r);
    setup_moon_axes(ax2, sx, sy, sz, R, moon_tex, sHat, cmap, cbar_min, cbar_max);
    view(ax2, 90, 0);
    xlim(ax2, [-2e6,   2e6  ]);
    ylim(ax2, [-2e6,  -1.5e6]);
    zlim(ax2, [ 0.2e6, 0.8e6]);
    add_plume(ax2, frames{r});

    fy = [-2e6, -1.5e6, -1.5e6, -2e6,  -2e6 ];
    fz = [ 0.2e6, 0.2e6,  0.8e6, 0.8e6, 0.2e6];
    fx = ones(1,5) * 2e6;
    line(ax2, fx, fy, fz, 'Color', 'k', 'LineWidth', 1.5, 'Clipping', 'off');

    for a = 1:numel(alt_km)
        r_arc = R + alt_km(a)*1e3;
        arc_x = zeros(1, n_pts); arc_y = zeros(1, n_pts); arc_z = zeros(1, n_pts);
        for k = 1:n_pts
            p_surf = c/norm(c) * R;
            ang    = arc_ang(k);
            p_rot  = cosd(ang)*p_surf + sind(ang)*cross(east, p_surf)/norm(p_surf)*R;
            p_rot  = p_rot / norm(p_rot) * r_arc;
            arc_x(k) = p_rot(1); arc_y(k) = p_rot(2); arc_z(k) = p_rot(3);
        end
        line(ax2, arc_x, arc_y, arc_z, 'Color', 'w', 'LineWidth', 1, 'LineStyle', '--');

        mid = round(n_pts*2.15/7);
        text(ax2, arc_x(mid), arc_y(mid), arc_z(mid), sprintf('%d km', alt_km(a)), ...
            'Color', 'w', 'FontSize', 11, 'Rotation', 70, ...
            'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'center');
    end

    title(ax2, sprintf('%s  t = %.0f s', panel_tags{r}, frames{r}.t), ...
        'Color', 'k', 'FontSize', 16, 'FontWeight', 'bold');

    ax2.XAxis.Visible = 'off';

    is_bottom_row = (r > n_cols * (n_rows - 1));
    if is_bottom_row
        ax2.YAxis.Visible = 'on';
        ax2.YTick = [-2e6, -1.75e6, -1.5e6];
        ax2.YTickLabel = arrayfun(@(v) sprintf('%.0f', v/1e3), ax2.YTick, 'UniformOutput', false);
        ylabel(ax2, 'Y (km)', 'Color', 'k', 'FontSize', 18);
    else
        ax2.YAxis.Visible = 'off';
    end

    is_left_col = (mod(r-1, n_cols) == 0);
    if is_left_col
        ax2.ZAxis.Visible = 'on';
        ax2.ZTick = [0.3e6, 0.7e6];
        ax2.ZTickLabel = arrayfun(@(v) sprintf('%.0f', v/1e3), ax2.ZTick, 'UniformOutput', false);
        zlabel(ax2, 'Z (km)', 'Color', 'k', 'FontSize', 18);
    else
        ax2.ZAxis.Visible = 'off';
    end
end

% --- two stacked colorbars: I/F (top) and column density (bottom) ---
drawnow;
add_dual_colorbars(fig2, cmap, cbar_min, cbar_max, log10_K, 'k', ...
                   0.25, 0.50, 0.014, 0.060, 0.008);
drawnow;
exportgraphics(fig2, out_zoom, 'ContentType', 'image', 'Resolution', 1000, 'BackgroundColor', 'w');
fprintf('Saved %s\n', out_zoom);


%% 
% =========================================================
% FIGURE 3 — SINGLE GLOBAL VIEW AT t = 200 s with zoom inset
% =========================================================
r_sel = find(panel_steps == 41, 1);   % t = (41-1)*5 = 200 s
f_sel = frames{r_sel};

fig3 = figure('Color', 'k', 'Renderer', 'opengl', ...
              'Units', 'normalized', 'Position', [0.15 0.05 0.55 0.85]);

ax3 = axes('Parent', fig3, 'Position', [0.05 0.16 0.90 0.80]);
setup_moon_axes(ax3, sx, sy, sz, R, moon_tex, sHat, cmap, cbar_min, cbar_max);
view(ax3, 90, 0);
xlim(ax3, [-2.05e6, 2.05e6]);
ylim(ax3, [-2.05e6, 2.05e6]);
zlim(ax3, [-2.05e6, 2.05e6]);
add_plume(ax3, f_sel);

% dashed zoom box (same region as the 9-panel figures)
box_x = [-2e6,  -1.5e6, -1.5e6, -2e6,  -2e6 ];
box_z = [ 0.2e6, 0.2e6,  0.8e6,  0.8e6,  0.2e6];
box_y = ones(1,5) * 1.9e6;
line(ax3, box_y, box_x, box_z, 'Color', 'w', 'LineWidth', 1.2, 'LineStyle', '--');
axis(ax3, 'off');
title(ax3, sprintf('t = %.0f s', f_sel.t), ...
      'Color', 'w', 'FontSize', 20, 'FontWeight', 'bold');

drawnow;

% --- zoom inset, upper right, bigger than in the 9-panel version ---
inset_h3 = 0.30;
fig_pos_px  = getpixelposition(fig3);
fig_aspect3 = fig_pos_px(3) / fig_pos_px(4);
inset_w3 = inset_h3 * (y_span/z_span) / fig_aspect3;

pos3 = ax3.InnerPosition;
ins_pos3 = [pos3(1) + pos3(3) - inset_w3 - 0.01, ...
            pos3(2) + pos3(4) - inset_h3 - 0.01, ...
            inset_w3, inset_h3];

bk3 = axes('Parent', fig3, 'Position', ins_pos3);
patch(bk3, [0 1 1 0], [0 0 1 1], 'k', 'EdgeColor', 'none');
xlim(bk3, [0 1]); ylim(bk3, [0 1]);
axis(bk3, 'off');

axi3 = axes('Parent', fig3, 'Position', ins_pos3);
setup_moon_axes(axi3, sx, sy, sz, R, moon_tex, sHat, cmap, cbar_min, cbar_max);
view(axi3, 90, 0);
xlim(axi3, [-2e6,   2e6  ]);
ylim(axi3, [-2e6,  -1.5e6]);
zlim(axi3, [ 0.2e6, 0.8e6]);
add_plume(axi3, f_sel);
axis(axi3, 'off');
annotation(fig3, 'rectangle', ins_pos3, 'Color', 'w', 'LineWidth', 1.2);

% --- dual colorbar ---
drawnow;
add_dual_colorbars(fig3, cmap, cbar_min, cbar_max, log10_K, 'w', ...
                   0.25, 0.50, 0.016, 0.065, 0);
drawnow;

exportgraphics(fig3, out_single, 'Resolution', 600, 'BackgroundColor', 'k');
fprintf('Saved %s\n', out_single);



%% ========================================================================
function setup_moon_axes(ax, sx, sy, sz, R, moon_tex, sHat, cmap, cbar_min, cbar_max)
    set(ax, 'Color', 'k');
    hold(ax, 'on');
    axis(ax, 'equal');
    set(ax, 'Box', 'off', ...
            'XColor', 'k', 'YColor', 'k', 'ZColor', 'k', ...
            'GridColor', 'k', 'MinorGridColor', 'k', ...
            'FontSize', 18, 'LineWidth', 1.5);
    surf(ax, sx*R, sy*R, sz*R, ...
        'CData', moon_tex, 'FaceColor', 'texturemap', ...
        'EdgeColor', 'none', 'FaceAlpha', 1.0);
    lighting(ax, 'gouraud');
    material(ax, [0.08, 0.9, 0.05, 0.3, 1.0]);
    light('Parent', ax, 'Style', 'infinite', 'Position', sHat, 'Color', [1.0, 0.98, 0.95]);
    colormap(ax, cmap);
    clim(ax, [cbar_min, cbar_max]);
end

function add_plume(ax, f)
    h = surf(ax, f.Xw, f.Yw, f.Zw, ...
        'CData', f.rgb, 'FaceColor', 'texturemap', ...
        'EdgeColor', 'none', ...
        'AlphaData', f.alpha .^ 0.1, 'FaceAlpha', 'texturemap');
    set(h, 'FaceLighting', 'none');
end

function col = load_colden(fpath)
    raw = load(fpath);
    if isfield(raw, 'col_data')
        col = raw.col_data;
    elseif isfield(raw, 'col_total_grains')
        col = raw.col_total_grains;
    elseif isfield(raw, 'col_depth')
        col = raw.col_depth;
    else
        error('No scalar column density found in %s', fpath);
    end
end

function add_dual_colorbars(fig, cmap, cbar_min, cbar_max, log10_K, txt_color, ...
                            bar_x, bar_w, bar_h, y_bar, ~)
    % one strip, I/F ticks on bottom edge, column density ticks on top edge
    axA = axes('Parent', fig, 'Position', [bar_x, y_bar, bar_w, bar_h]);
    imagesc(axA, linspace(0,1,256), [0 1], reshape(cmap, 1, 256, 3));
    axA.YTick = [];
    if_ticks = cbar_min:cbar_max;
    axA.XTick = linspace(0, 1, numel(if_ticks));
    axA.XTickLabel = arrayfun(@(n) sprintf('10^{%d}', n), if_ticks, 'UniformOutput', false);
    axA.XColor = txt_color; axA.YColor = txt_color;
    axA.FontSize = 15; axA.TickDir = 'out'; box(axA, 'off');
    axA.Layer = 'top';
    xlabel(axA, 'I/F', 'Color', txt_color, 'FontSize', 16);

    % transparent overlay for the top axis (column density)
    % transparent overlay for the top axis (column density)
    axB = axes('Parent', fig, 'Position', axA.Position, ...
               'Color', 'none', 'XAxisLocation', 'top');
    axB.YTick = [];
    axB.XLim = [0 1];
    % integer exponents of N that fall inside the bar range
    N_lo = ceil(cbar_min - log10_K);
    N_hi = floor(cbar_max - log10_K);
    N_exp = N_lo:N_hi;
    axB.XTick = (N_exp + log10_K - cbar_min) / (cbar_max - cbar_min);
    axB.XTickLabel = arrayfun(@(n) sprintf('10^{%d}', n), N_exp, 'UniformOutput', false);
    axB.XColor = txt_color; axB.YColor = 'none';
    axB.FontSize = 15; axB.TickDir = 'out';
    title(axB, 'Target Particle Column Density (#/m^{2})', ...
          'Color', txt_color, 'FontSize', 16, 'FontWeight', 'normal');

    % minor ticks (2x and 5x each decade) to fill the bar to its edges
    minor_exp = (N_lo-1):N_hi;                       % decades incl. one below range
    minor_logN = sort([minor_exp + log10(2), minor_exp + log10(5)]);
    minor_pos  = (minor_logN + log10_K - cbar_min) / (cbar_max - cbar_min);
    minor_pos  = minor_pos(minor_pos > 0 & minor_pos < 1);
    axB.XAxis.MinorTick = 'on';
    axB.XAxis.MinorTickValues = minor_pos;
end

function p = load_frame(fpath, field_key)
    raw = load(fpath);
    p.x_km = raw.x_km;
    p.y_km = raw.y_km;
    if strcmp(field_key, 'IF') && isfield(raw, 'IF_map')
        p.col = raw.IF_map;
    elseif strcmp(field_key, 'IF') && isfield(raw, 'IF')
        p.col = raw.IF;
    else
        error('No matching field ("%s") found in %s', field_key, fpath);
    end
    if isfield(raw, 't_phys'), p.t_phys = raw.t_phys; end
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
    empty = isnan(log_data);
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
    alpha_map = norm_data .^ 0.5;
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