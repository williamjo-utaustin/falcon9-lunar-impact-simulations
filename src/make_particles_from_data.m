function particles = make_particles_from_data(D, rngSeed, slice_width, slice_offset)
% MAKE_PARTICLES_FROM_DATA
%   particles = make_particles_from_data(D, rngSeed, slice_width, slice_offset)
%   D            : filtered_data (N x K)
%   rngSeed      : (optional) integer for reproducible random azimuths, [] = no seeding
%   slice_width  : (optional) wedge width [rad], default = 2*pi (full circle)
%   slice_offset : (optional) wedge start angle [rad], default = 0
%
% Output
%   particles.pos : (N x 3), all zeros (launch from origin)
%   particles.vel : (N x 3), [vx vy vz]
%   particles.phi : (N x 1), azimuths within [slice_offset, slice_offset + slice_width)

arguments
    D double
    rngSeed {mustBeScalarOrEmpty, mustBeInteger} = []
    slice_width (1,1) double {mustBePositive} = 2*pi
    slice_offset (1,1) double = 0
end

if ~isempty(rngSeed), rng(rngSeed); end

N = size(D,1);

% Column layout
col_radial        = 3;   % radial (horizontal) speed [m/s]
col_vertical      = 4;   % vertical speed [m/s]
col_mass_total    = 6;
col_depth         = 7;
col_mass_ice      = 8;
col_mass_regolith = 9;

mass_total = D(:, col_mass_total);

% Depth of origin
if size(D,2) >= col_depth
    depth = D(:, col_depth);
else
    depth = zeros(N,1);
end

% Ice mass exists only if column 8 exists (target arrays)
if size(D,2) >= col_mass_ice
    mass_ice = D(:, col_mass_ice);
else
    mass_ice = zeros(N,1);   % impactor or legacy files
end

% Regolith mass: column 9 if present, else fallback to total
if size(D,2) >= col_mass_regolith
    mass_regolith = D(:, col_mass_regolith);
else
    mass_regolith = mass_total;
end

vr = D(:, col_radial);   % horizontal speed (can be signed)
vy = D(:, col_vertical); % vertical speed

% Random azimuths uniformly within the slice
phi = slice_offset + slice_width * rand(N,1);

% Carry sign of vr into horizontal direction
sgn = sign(vr);  sgn(sgn==0) = 1;
mag = abs(vr);

% 3D velocity: horizontal in X–Z plane, vertical in Y
vx = sgn .* mag .* cos(phi);
vz = sgn .* mag .* sin(phi);

pos = zeros(N,3);
vel = [vx, vy, vz];

particles = struct( ...
    'pos', pos, ...
    'vel', vel, ...
    'phi', phi, ...
    'depth', depth, ...
    'mass', mass_total, ...             % used by existing pipeline
    'mass_ice', mass_ice, ...           % target-only (zeros for impactor)
    'mass_regolith', mass_regolith);
end