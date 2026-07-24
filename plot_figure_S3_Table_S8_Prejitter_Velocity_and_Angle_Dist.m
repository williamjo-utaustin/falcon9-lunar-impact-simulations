clc;
clear all;
%==========================================================================
% Mass-weighted ejecta histograms: |vx|, |vy|, speed, ejection angle.
% Target spike (>60 deg, green) vs target curtain (<=60 deg, pink),
% stacked bars, ensemble mean +/- SEM across cases.
% Altitude-clearing table uses Keplerian max_alt (curved Moon), with
% escape guard (ve >= v_esc -> h_max = Inf).
%
% CSV columns (falcon_9_tracer_files format):
%   col 3 : vx  horizontal velocity (m/s)
%   col 4 : vy  vertical velocity   (m/s)
%   col 6 : mass (kg)
%   col 10: angle_deg
%==========================================================================

% --- Dataset ---
file_prefix = 'falcon_9_layeredsim_nompor';
csv_dir     = 'falcon_9_tracer_files';
cases       = setdiff(1:17, 4);
timesteps   = 1:250;

ensemble_average = true;   % true = mean per case; false = sum across cases

% --- Columns ---
col_vx   = 3;
col_vy   = 4;
col_mass = 6;
col_ang  = 10;

% --- Bins ---
BIN_W_VEL = 10.0;                       % m/s
bins_vel  = 0:BIN_W_VEL:800;            % edges, all velocity panels
bins_ang  = 0:2:90;                     % edges, degrees

% --- Physics ---
g0    = 1.62;        % m/s^2
r_m   = 1.74e6;      % lunar radius (m)
v_esc = sqrt(2*g0*r_m);   % ~2374 m/s
SPEED_MAX = 3000;    % m/s  unphysical-speed gate (extraction artifact filter)
V_CUT = 200.0;       % m/s slow-mass cut
YMIN  = 1e-4;

thresholds = [1e3 5e3 1e4 1.5e4 2e4 2.5e4 5e4 7.5e4 1e5 2.5e5 5e5 1e6]; % m

% --- Components / colors ---
comps       = {'target_spike', 'target_curtain'};
comp_labels = {'Target spike (>60\circ)', 'Target curtain (\leq60\circ)'};
comp_colors = [0.00 0.62 0.45;    % green  #009E73
               0.80 0.47 0.65];   % pink   #CC79A7

n_cases = numel(cases);
nq      = 4;   % vx, vy, speed, angle

qty_edges  = {bins_vel, bins_vel, bins_vel, bins_ang};
qty_xlabel = {'Horizontal ejecta velocity (m/s)', ...
              'Vertical ejecta velocity (m/s)', ...
              'Ejecta speed (m/s)', ...
              'Ejection angle (deg from horizontal)'};

%% -------------------- Accumulate per case ------------------------------
% H_sims{q}(comp) -> n_cases x n_bins
H_sims = cell(nq, 2);
for q = 1:nq
    for k = 1:2
        H_sims{q,k} = zeros(n_cases, numel(qty_edges{q}) - 1);
    end
end

tot_mass_case  = zeros(n_cases, 2);
slow_mass_case = zeros(n_cases, 2);
vy_msum_case   = zeros(n_cases, 2);
mass_alt_case  = zeros(n_cases, numel(thresholds), 2);
esc_mass_case  = zeros(n_cases, 2);

for ic = 1:n_cases
    c = cases(ic);
    fprintf('Case %d (%d/%d)\n', c, ic, n_cases);
    for k = 1:2
        data = [];
        for t = timesteps
            fn = fullfile(csv_dir, sprintf('%s_case_%d_%s_%d.csv', ...
                          file_prefix, c, comps{k}, t));
            if isfile(fn)
                raw = readmatrix(fn, 'Delimiter', ',');
                if ~isempty(raw) && size(raw,2) >= col_ang
                    data = [data; raw]; %#ok<AGROW>
                end
            end
        end
        if isempty(data), continue; end

        vx  = abs(data(:, col_vx));
        vy  = abs(data(:, col_vy));
        m   = data(:, col_mass);
        ang = data(:, col_ang);
        ve  = hypot(vx, vy);

        ok  = ~(isnan(vx) | isnan(vy) | isnan(m));
        vx = vx(ok); vy = vy(ok); m = m(ok); ang = ang(ok); ve = ve(ok);

        % Drop unphysical fast rows (extraction artifacts)
        bad = ve > SPEED_MAX;
        if any(bad)
            fprintf('    [%s] case %d: dropped %d rows, ve_max = %.4g m/s, mass = %.4g kg\n', ...
                comps{k}, c, nnz(bad), max(ve(bad)), sum(m(bad)));
        end
        vx = vx(~bad); vy = vy(~bad); m = m(~bad); ang = ang(~bad); ve = ve(~bad);

        vals = {vx, vy, ve, ang};
        for q = 1:nq
            e = qty_edges{q};
            [~, ~, bin] = histcounts(vals{q}, e);
            inb = bin > 0;
            H_sims{q,k}(ic, :) = H_sims{q,k}(ic, :) + ...
                accumarray(bin(inb), m(inb), [numel(e)-1, 1])';
        end

        tot_mass_case(ic, k)  = sum(m);
        slow_mass_case(ic, k) = sum(m(ve < V_CUT));
        vy_msum_case(ic, k)   = sum(vy .* m);

        % Keplerian max altitude, escape-guarded
        theta = atan2(vy, vx);
        hmax  = max_alt_vec(ve, theta, r_m, g0);
        hmax(ve >= v_esc) = Inf;

        for ti = 1:numel(thresholds)
            mass_alt_case(ic, ti, k) = sum(m(hmax > thresholds(ti)));
        end
        esc_mass_case(ic, k) = sum(m(ve >= v_esc));
    end
end

%% -------------------- Plot ---------------------------------------------
FS = 16;   % base font size
figure('Position', [100 100 1100 800]);
tl = tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

for q = 1:nq
    ax = nexttile;
    e  = qty_edges{q};
    ctr = 0.5 * (e(1:end-1) + e(2:end));

    if ensemble_average
        mu1 = mean(H_sims{q,1}, 1);            % spike
        mu2 = mean(H_sims{q,2}, 1);            % curtain
        Htot    = H_sims{q,1} + H_sims{q,2};
        mu_tot  = mean(Htot, 1);
        sem_tot = std(Htot, 0, 1) / sqrt(n_cases);
    else
        mu1 = sum(H_sims{q,1}, 1);
        mu2 = sum(H_sims{q,2}, 1);
        mu_tot = mu1 + mu2; sem_tot = zeros(size(mu_tot));
    end

    hb = bar(ctr, [mu2; mu1]', 'stacked', 'BarWidth', 0.95, 'EdgeColor', 'none');
    hb(1).FaceColor = comp_colors(2, :);   % curtain pink, bottom
    hb(2).FaceColor = comp_colors(1, :);   % spike green, top
    hold on;
    if ensemble_average
        errorbar(ctr, mu_tot, sem_tot, 'LineStyle', 'none', ...
                 'Color', 'k', 'LineWidth', 0.6, 'CapSize', 2);
    end
    set(ax, 'YScale', 'log', 'FontSize', FS);
    ylim([YMIN, 1E4]);
    xlabel(qty_xlabel{q}, 'FontSize', FS);
    ylabel('Ejected mass (kg)', 'FontSize', FS);

    if q == 2
        legend([hb(2), hb(1)], comp_labels, 'Box', 'on', 'FontSize', FS);
    end
end

exportgraphics(gcf, sprintf('raw_plots/figure_S3_ejecta_histograms.png'), ...
               'Resolution', 300);

%% -------------------- Stats --------------------------------------------
fprintf('\nn = %d cases, ensemble_average = %d\n', n_cases, ensemble_average);
for k = 1:2
    x = tot_mass_case(:, k);
    fprintf('%-16s total launched mass: %.4g +/- %.2g kg\n', ...
        comps{k}, mean(x), std(x)/sqrt(n_cases));
end
xg = sum(tot_mass_case, 2);
fprintf('%-16s total launched mass: %.4g +/- %.2g kg\n', ...
    'combined', mean(xg), std(xg)/sqrt(n_cases));

xs = sum(slow_mass_case, 2);
fprintf('\nMass with speed < %.0f m/s: %.4g +/- %.2g kg\n', ...
    V_CUT, mean(xs), std(xs)/sqrt(n_cases));

for k = 1:2
    vbar = sum(vy_msum_case(:, k)) / max(sum(tot_mass_case(:, k)), realmin);
    fprintf('%-16s mass-weighted mean |vy|: %.3g m/s\n', comps{k}, vbar);
end

% Altitude table — Keplerian apoapsis, per component + combined
for k = 1:2
    M = mass_alt_case(:, :, k);
    print_alt_table(comps{k}, thresholds, M, n_cases);
end
print_alt_table('combined', thresholds, sum(mass_alt_case, 3), n_cases);

xe = sum(esc_mass_case, 2);
fprintf('\nEscaped (ve >= %.0f m/s): mean = %.4g kg | SEM = %.2g kg\n', ...
    v_esc, mean(xe), std(xe)/sqrt(n_cases));

%% -------------------- Functions ----------------------------------------
function h_max = max_alt_vec(ve, theta, r, g0)
% Keplerian apoapsis altitude on airless sphere, vectorized.
%   ve    - ejection speed (m/s), column vector
%   theta - ejection angle from horizontal (rad), column vector
    Ve2   = ve.^2 / (r * g0);
    h_max = r * ( (Ve2 - 1 + sqrt(1 - Ve2.*(2 - Ve2).*cos(theta).^2)) ...
                  ./ (2 - Ve2) );
end

function print_alt_table(name, thresholds, M, n_cases)
    mu  = mean(M, 1);
    sd  = std(M, 0, 1);
    sem = sd / sqrt(n_cases);
    fprintf('\n========== %s ==========\n', name);
    fprintf('%-13s | %-14s %-14s %-14s\n', ...
        'Altitude (km)', 'Mean mass (kg)', 'Std (kg)', 'SEM (kg)');
    fprintf('%s\n', repmat('-', 1, 60));
    for ti = 1:numel(thresholds)
        fprintf('%13.1f | %14.6e %14.6e %14.6e\n', ...
            thresholds(ti)/1000, mu(ti), sd(ti), sem(ti));
    end
end