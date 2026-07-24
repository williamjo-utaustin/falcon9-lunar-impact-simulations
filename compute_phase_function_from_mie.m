clc;
clear all;
addpath('D:\ZenodoSubmission\Falcon9Paper\Mie_Scattering')
addpath("Mie_Scattering\bessel\")
addpath("Mie_Scattering\expcoeff\")
addpath("Mie_Scattering\test\")
addpath("Mie_Scattering\util\")

theta_scat_of_interest = 99.9;
%% 
theta_scat_list = linspace(0,180,1801);
particle_radii = [0.707, 1.4, 3.0, 6.5, 13.8, 29.0, 60.6, 126.5, 264.6, 553.2]*10^-6;

% do not touch below
index_of_refraction_particle = 1.65 + 0.003i;
index_of_refraction_medium = 1.0;
lambda = 550E-9;
num_angles = 1801;

P_theta_plot=zeros(numel(theta_scat_list), numel(particle_radii));
C_ext_list = zeros(size(particle_radii));
C_sca_list = zeros(size(particle_radii));

% loop particle sizes
for i_size = 1:numel(particle_radii)
    
    particle_radius = particle_radii(i_size);
    [S, C, ang] = calcmie(particle_radius, index_of_refraction_particle, index_of_refraction_medium, lambda, num_angles);
    k_val = C.k;

    C_ext_list(i_size) = C.ext;
    C_sca_list(i_size) = C.sca;
    
    % loop scattering angles
    for i_ang = 1:numel(theta_scat_list)
        theta_scat = theta_scat_list(i_ang);
        [~, idx] = min(abs(ang - theta_scat));
        i1 = abs(S(2,2,idx)).^2;
        i2 = abs(S(1,1,idx)).^2;
        dCsca_dOmega = (i1+i2)/(2*k_val^2);
        P_theta_plot(i_ang, i_size) = 4*pi*dCsca_dOmega/C.sca;
    end
end

%% take the angle of interest only
[~, idx_of_interest] = min(abs(ang - theta_scat_of_interest));
P_theta_list = P_theta_plot(idx_of_interest, :);

%% Save to a file to be opened on column density post processing
save('output_mie_scattering_files/mie_output_99p9deg.mat', 'C_ext_list', 'C_sca_list', 'P_theta_list');

%% Plot here
figure('Color','w','Position',[100 100 1400 600]);
cols = turbo(numel(particle_radii));

% --- Panel 1: full range 0-180 deg ---
subplot(1,2,1);
for i = 1:numel(particle_radii)
    semilogy(ang, P_theta_plot(:,i), 'LineWidth', 1.2, 'Color', cols(i,:));
    hold on;
end
yline(1, 'k:', 'isotropic', 'LabelHorizontalAlignment', 'center', ...
    'LabelVerticalAlignment', 'top', 'FontSize', 9);
xline(theta_scat_of_interest, 'r--', sprintf('\\theta_{sc} = %.1f\\circ', theta_scat_of_interest), ...
    'LabelOrientation', 'horizontal');
xlabel('Scattering angle \theta (deg)', 'FontSize', 14);
ylabel('P(\theta)', 'FontSize', 14);
title('Full range', 'FontSize', 14);
xlim([0 180]); xticks(0:30:180);
set(gca, 'FontSize', 12);

% --- Panel 2: zoomed around angle of interest ---
subplot(1,2,2);
zoom_halfwidth = 10; % degrees on either side of theta_scat_of_interest
zoom_lo = theta_scat_of_interest - zoom_halfwidth;
zoom_hi = theta_scat_of_interest + zoom_halfwidth;
for i = 1:numel(particle_radii)
    semilogy(ang, P_theta_plot(:,i), 'LineWidth', 1.2, 'Color', cols(i,:));
    hold on;
end
yline(1, 'k:', 'isotropic');
xline(theta_scat_of_interest, 'r--', sprintf('\\theta_{sc} = %.1f\\circ', theta_scat_of_interest), ...
    'LabelOrientation', 'horizontal');
xlabel('Scattering angle \theta (deg)', 'FontSize', 14);
ylabel('P(\theta)', 'FontSize', 14);
title(sprintf('Zoom: \\theta_{sc} \\pm %d\\circ', zoom_halfwidth), 'FontSize', 14);
xlim([zoom_lo zoom_hi]);
set(gca, 'FontSize', 12);

% shared legend + overall title
lgd = legend(arrayfun(@(r) sprintf('%.1f \\mum', r*1e6), particle_radii, ...
    'UniformOutput', false), 'Location', 'best', 'FontSize', 9);

exportgraphics(gcf, 'raw_plots/figure_S2_phase_functions.png', 'Resolution', 300);