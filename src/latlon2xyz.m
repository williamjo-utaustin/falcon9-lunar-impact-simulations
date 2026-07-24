function [x, y, z] = latlon2xyz(lat, lon, R, doPlot)
%LATLON2XYZ  Convert latitude/longitude to Cartesian coordinates on a sphere
%
%   [x, y, z] = latlon2xyz(lat, lon, R)
%   [x, y, z] = latlon2xyz(lat, lon, R, doPlot)
%
%   Inputs:
%     lat     - latitude in degrees  (positive north)
%     lon     - longitude in degrees (positive east)
%     R       - sphere radius (same units as output, e.g. km)
%     doPlot  - (optional) if true, plots the point on current figure
%
%   Outputs:
%     x, y, z - Cartesian coordinates on the sphere
%
%   Example:
%     [x,y,z] = latlon2xyz(-84.675, -48.703, 1737.4, true);

    % --- default arguments ---
    if nargin < 4
        doPlot = false;
    end

    % --- convert to radians ---
    phi = deg2rad(lat);   % latitude
    lam = deg2rad(lon);   % longitude

    % --- lat/lon -> Cartesian ---
    x = R * cos(phi) * cos(lam);
    y = R * cos(phi) * sin(lam);
    z = R * sin(phi);

    % --- optional plotting ---
    if doPlot
        hold on
        plot3(x, y, z, 'ro', 'MarkerFaceColor', 'y', 'MarkerSize', 8);
        text(x, y, z, sprintf(' (%.2f°, %.2f°)', lat, lon), ...
            'Color', 'w', 'FontWeight', 'bold');
        hold off
    end
end
