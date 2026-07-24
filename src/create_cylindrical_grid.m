function [r_edges, theta_edges, z_edges, V_cell] = create_cylindrical_grid(r_max, z_max, Nr, Ntheta, Nz)
%CREATE_CYLINDRICAL_GRID Generate cylindrical grid edge vectors for (r, theta, z).
%
% Grid spans:
%   r     ∈ [0, r_max]           (radius, nonnegative)
%   theta ∈ [0, 2π)              (azimuth, radians)
%   z     ∈ [0, z_max]           (vertical)
%
% INPUTS
%   r_max   : scalar ≥ 0   | outer radial extent
%   z_max   : scalar ≥ 0   | vertical extent
%   Nr      : positive int | # of radial cells
%   Ntheta  : positive int | # of azimuthal cells
%   Nz      : positive int | # of vertical cells
%
% OUTPUTS (standard form)
%   r_edges     : 1×(Nr+1)     radial edges
%   theta_edges : 1×(Ntheta+1) azimuth edges (last edge nudged by eps to avoid 2π wrap)
%   z_edges     : 1×(Nz+1)     vertical edges
%   V_cell      : Nr x Ntheta x Nz   Cell Volume
%
% ALT OUTPUT (capture one output):
%   G = create_cylindrical_grid(...);
%   G has fields: r_edges, theta_edges, z_edges, Nr, Nth, Nz
%
% NOTES
% - We nudge theta_edges(end) by eps so points exactly at 2π fall into the
%   final bin during discretization. For exact 2π integrals (e.g., volumes),
%   rebuild theta edges without the eps nudge:
%       theta_for_volume = linspace(0, 2*pi, Ntheta+1);
%
% EXAMPLE
%   [rE, thE, zE] = create_cylindrical_grid(2e5, 1e5, 15, 64, 50);
%   % or:
%   G = create_cylindrical_grid(2e5, 1e5, 15, 64, 50);

    % ---------- validate inputs ----------
    validateattributes(r_max,  {'numeric'},{'scalar','real','finite','>=',0}, mfilename, 'r_max');
    validateattributes(z_max,  {'numeric'},{'scalar','real','finite','>=',0}, mfilename, 'z_max');
    validateattributes(Nr,     {'numeric'},{'scalar','integer','>=',1},       mfilename, 'Nr');
    validateattributes(Ntheta, {'numeric'},{'scalar','integer','>=',1},       mfilename, 'Ntheta');
    validateattributes(Nz,     {'numeric'},{'scalar','integer','>=',1},       mfilename, 'Nz');

    % ---------- edge vectors (inclusive) ----------
    r_edges     = linspace(0, r_max, Nr+1);
    theta_edges = linspace(0, 2*pi, Ntheta+1);   % 0 .. 2π
    z_edges     = linspace(0, z_max, Nz+1);

    % Nudge last theta edge open to disambiguate points at exactly 2π
    theta_edges(end) = theta_edges(end) + eps(theta_edges(end));

    % ---------- optional struct return ----------
    if nargout <= 1
        G = struct('r_edges', r_edges, 'theta_edges', theta_edges, 'z_edges', z_edges, ...
                   'Nr', numel(r_edges)-1, 'Nth', numel(theta_edges)-1, 'Nz', numel(z_edges)-1);
        r_edges = G;     % first output becomes the struct
    end

    % -------- cell volumes in cylindrical coords --------
    % Use the original edges r, theta, z (not the version with theta(end)+eps) to keep exact 2π span.
    r1 = r_edges(1:numel(r_edges)-1);       r2 = r_edges(2:numel(r_edges));
    t1 = theta_edges(1:numel(theta_edges)-1); t2 = theta_edges(2:numel(theta_edges));
    z1 = z_edges(1:numel(z_edges)-1);       z2 = z_edges(2:numel(z_edges));
    
    % Radial integral ∫ r dr = 0.5 (r^2)
    Ar   = 0.5*(r2.^2 - r1.^2);    % [Nr x 1]
    Dth  = (t2 - t1);              % [Nth x 1]
    Dz   = (z2 - z1);              % [Nz x 1]
    
    % Reshape for broadcasting (works on all recent MATLAB; use bsxfun if needed)
    Ar3  = reshape(Ar,  [Nr, 1,  1]);
    Dth3 = reshape(Dth, [1,  Ntheta, 1]);
    Dz3  = reshape(Dz,  [1,  1,  Nz]);
    
    V_cell = Ar3 .* Dth3 .* Dz3;        % [Nr x Nth x Nz] cell volumes




end
