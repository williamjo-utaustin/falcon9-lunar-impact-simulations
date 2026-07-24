% run_IF_from_mie.m
% Loads precomputed Mie output, builds I/F and tau maps from col_bins files.
% I/F per Eq. (1): I/F = (w.P(theta)/4) * [1 - exp(-N_los*sigma_ext)]


clear; clc;

steps = 2:181;

edges_um = [1 2 4 9 19 40 84 175 366 765 1600];
bins = [edges_um(1:end-1)', edges_um(2:end)'];
num_particle_bins   = size(bins, 1);

input_dir = 'output_column_density_target';
out_dir   = 'output_IF';
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

% ================= LOAD MIE OUTPUT =================
M = load('output_mie_scattering_files/mie_output_99p9deg.mat');   % C_ext_list, C_sca_list, P_theta_list  [1x10, m^2 / m^2 / -]
assert(numel(M.C_ext_list) == num_particle_bins, 'Mie output bin count mismatch');

wP        = M.C_sca_list .* M.P_theta_list;   % numerator weight = omega*sigma_ext*P [m^2]
sigma_ext = M.C_ext_list;                     % per-grain extinction cross-section [m^2]

fprintf('%4s %14s %14s %14s\n', 'bin', 'C_sca [m^2]', 'P(theta)', 'wP [m^2]');
for b = 1:num_particle_bins
    fprintf('%4d %14.3e %14.3e %14.3e\n', b, M.C_sca_list(b), M.P_theta_list(b), wP(b));
end

% ================= I/F MAPS =================
peak_IF = zeros(length(steps), 1);

for istep = 1:length(steps)
    step = steps(istep);
    fprintf('\nStep %05d\n', step);

    for ibin = 1:num_particle_bins
        filename = fullfile(input_dir, ...
            sprintf('col_density_target_size_%04dum_%04dum_step_%05d.mat', ...
            bins(ibin,1), bins(ibin,2), step));
        S = load(filename);

        if ibin == 1
            x_km   = S.x_km;
            y_km   = S.y_km;
            IF_map = zeros(size(S.col_size));
        end

        % ---- Eq. (1):  I/F = (omega * P(theta) / 4) * (1 - exp(-N_los * sigma_ext)) ----
        N_los     = double(S.col_size);                          % column number density [1/m^2]
        sigma_ext = M.C_ext_list(ibin);                          % extinction cross-section [m^2]
        sigma_sca = M.C_sca_list(ibin);                          % scattering cross-section [m^2]
        omega     = sigma_sca / sigma_ext;                       % single scattering albedo
        P_theta   = M.P_theta_list(ibin);                        % phase function at theta_sc

        IF_map = IF_map + (omega * P_theta / 4) .* (1 - exp(-N_los * sigma_ext));
    end

    y_mask = y_km > 0;
    peak_IF(istep) = max(max(IF_map(:, y_mask)));
    save(fullfile(out_dir, sprintf('IF_data_step_%05d.mat', step)), 'IF_map', 'x_km', 'y_km');
end

%% ================= DIAGNOSTICS FOR MANUSCRIPT TEXT =================
% Self-contained: rebuilds everything from saved IF_data_step_*.mat files.
steps_d  = 2:181;                    % must match the steps that were saved
t_phys   = (steps_d(:) - 1) * 5;     % step -> seconds; adjust if cadence differs
n_d      = numel(steps_d);
peak_IF    = zeros(n_d, 1);
peak_IF_10 = zeros(n_d, 1);

for i = 1:n_d
    D = load(fullfile(out_dir, sprintf('IF_data_step_%05d.mat', steps_d(i))));
    m0  = D.y_km > 0;
    m10 = D.y_km > 10;
    peak_IF(i) = max(max(D.IF_map(:, m0)));
    if any(m10)
        peak_IF_10(i) = max(max(D.IF_map(:, m10)));
    end
end

mu_of = @(IF) -2.5*log10(IF) + 1.08;

fprintf('\n===== MANUSCRIPT NUMBERS =====\n');

% overall peak
[IF_max, i_max] = max(peak_IF);
fprintf('Overall peak I/F = %.2e at t = %.0f s  (mu = %.2f mag/arcsec^2)\n', ...
        IF_max, t_phys(i_max), mu_of(IF_max));

% duration above 1e-4 and mu range over that window
above = peak_IF > 1e-4;
if any(above)
    t_last = t_phys(find(above, 1, 'last'));
    fprintf('Peak I/F > 1e-4 until t = %.0f s\n', t_last);
    IF_win = peak_IF(above);
    fprintf('Window mu range: %.2f < mu < %.2f mag/arcsec^2\n', ...
            mu_of(max(IF_win)), mu_of(min(IF_win)));
end

% peak above 10 km altitude
[IF10_max, i10] = max(peak_IF_10);
fprintf('Peak I/F above 10 km = %.2e at t = %.0f s  (mu = %.2f)\n', ...
        IF10_max, t_phys(i10), mu_of(IF10_max));

% altitude falloff examples
for t_ex = [25, 50]
    ie = find(t_phys == t_ex, 1);
    if isempty(ie), continue; end
    D = load(fullfile(out_dir, sprintf('IF_data_step_%05d.mat', steps_d(ie))));
    prof = max(D.IF_map, [], 1);           % peak I/F at each altitude
    [~, i25] = min(abs(D.y_km - 2.5));
    [~, i75] = min(abs(D.y_km - 7.5));
    fprintf('t = %3d s: I/F(2.5 km) = %.2e, I/F(7.5 km) = %.2e (ratio %.0fx)\n', ...
            t_ex, prof(i25), prof(i75), prof(i25)/prof(i75));
end

% order-of-magnitude crossing times
for expo = -5:-1:-8
    ic = find(peak_IF < 10^expo, 1, 'first');
    if ~isempty(ic)
        fprintf('Peak I/F drops below 1e%d at t = %.0f s\n', expo, t_phys(ic));
    end
end

% dark-sky comparison
IF_sky = 10.^(-([21.6 22.0] - 1.08)/2.5);
fprintf('Dark sky 21.6-22.0 mag/arcsec^2 -> I/F = %.1e to %.1e\n', IF_sky(1), IF_sky(2));