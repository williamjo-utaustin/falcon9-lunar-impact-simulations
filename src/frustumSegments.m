function [counts, grainCounts, binEdges, idxCell, volumes, countDensity, grainDensity] = frustumSegments( ...
    points, apex, look_vec, half_angle_deg, nearDist, farDist, N_frustra, ...
    particle_ids, grain_counts)
%FRUSTUMSEGMENTS Slice a view cone into N frusta; count particles & grains; compute per-slice volumes & densities.
%
% [counts, grainCounts, binEdges, idxCell, volumes, countDensity, grainDensity] = frustumSegments(...)
%
% Inputs:
%   points        : [N x 3] particle positions (world)
%   apex          : [1 x 3] frustum apex (e.g., spacecraft position)
%   look_vec      : [1 x 3] axis direction (e.g., sun look sHat)
%   half_angle_deg: scalar half-angle (deg)
%   nearDist      : scalar near distance (m)
%   farDist       : scalar far distance (m)
%   N_frustra     : integer, number of axial slices
%   particle_ids  : [N x 1] indices into grain_counts (optional; [] => no weighting)
%   grain_counts  : [P x 1] grain counts per particle (optional; [] => no weighting)
%
% Outputs:
%   counts        : [N_frustra x 1] particles per slice
%   grainCounts   : [N_frustra x 1] grain-weighted sum per slice
%   binEdges      : [N_frustra+1 x 1] axial distances (m) from apex
%   idxCell       : {N_frustra x 1} indices of particles per slice
%   volumes       : [N_frustra x 1] slice volumes (m^3)
%   countDensity  : [N_frustra x 1] particles / m^3
%   grainDensity  : [N_frustra x 1] grains / m^3

arguments
    points (:,3) double
    apex   (1,3) double
    look_vec (1,3) double
    half_angle_deg (1,1) double {mustBeNonnegative}
    nearDist (1,1) double {mustBeNonnegative}
    farDist  (1,1) double {mustBeGreaterThan(farDist, nearDist)}
    N_frustra (1,1) double {mustBeInteger, mustBePositive}
    particle_ids (:,1) double = []
    grain_counts (:,1) double = []
end

% Normalize cone axis
t = look_vec(:);  t = t / max(norm(t), eps);

% Vectors from apex to points
v = points - apex;                 % [N x 3]
d = sqrt(sum(v.^2,2));             % distances
proj = v * t;                      % axial distance (signed)
u = v ./ max(d, eps);              % directions

% Angular test (within cone)
cosHalf = cosd(half_angle_deg);
angOK = sum(u .* t.', 2) >= cosHalf;

% Range test (axial distances)
rangeOK = (proj >= nearDist) & (proj <= farDist);

mask = angOK & rangeOK;

% Axial binning
binEdges = linspace(nearDist, farDist, N_frustra+1).';
binIdxMasked = discretize(proj(mask), binEdges);  % 1..N_frustra

% Initialize outputs
counts      = zeros(N_frustra,1);
grainCounts = zeros(N_frustra,1);
idxCell     = cell(N_frustra,1);

if any(mask)
    counts = accumarray(binIdxMasked, 1, [N_frustra 1], @sum, 0);

    if isempty(particle_ids)
        idsMaskedAll = find(mask);                 % indices into 'points'
    else
        idsMaskedAll = particle_ids(mask);         % original particle IDs
    end

    % Per-slice index lists
    idxCell = accumarray(binIdxMasked, idsMaskedAll, [N_frustra 1], @(x){x}, {[]});

    % Grain-weighted sums (if available)
    if ~isempty(particle_ids) && ~isempty(grain_counts)
        valid = idsMaskedAll >= 1 & idsMaskedAll <= numel(grain_counts);
        idsMaskedValid = idsMaskedAll(valid);
        binIdxValid    = binIdxMasked(valid);
        gvals = grain_counts(idsMaskedValid);
        grainCounts = accumarray(binIdxValid, gvals, [N_frustra 1], @nansum, 0);
    end
end

% ---- Geometry: volume of each frustum slice ----
% For a cone with half-angle θ, at axial distance s: radius R(s) = s * tanθ.
% Volume of frustum between s1 and s2:
%   V = (π/3) * (R2^2 + R2*R1 + R1^2) * (s2 - s1),  where Rk = sk * tanθ
tanTh = tand(half_angle_deg);
s1 = binEdges(1:end-1);
s2 = binEdges(2:end);
R1 = s1 * tanTh;
R2 = s2 * tanTh;
volumes = (pi/3) * (R2.^2 + R2.*R1 + R1.^2) .* (s2 - s1);   % [N_frustra x 1]

% Avoid divide-by-zero (degenerate slices)
volumes(volumes <= 0) = eps;

% Densities
countDensity = counts ./ volumes;
grainDensity = grainCounts ./ volumes;
end



% function [counts, grainCounts, binEdges, idxCell] = frustumSegments( ...
%     points, apex, look_vec, half_angle_deg, nearDist, farDist, N_frustra, ...
%     particle_ids, grain_counts)
% %FRUSTUMSEGMENTS Slice a view cone (frustum) into N segments and count particles in each.
% %
% % [counts, grainCounts, binEdges, idxCell] = frustumSegments(points, apex, look_vec, ...
% %     half_angle_deg, nearDist, farDist, N_frustra, particle_ids, grain_counts)
% %
% % Inputs:
% %   points        : [N x 3] particle positions (world)
% %   apex          : [1 x 3] frustum apex (e.g., spacecraft position)
% %   look_vec      : [1 x 3] axis direction of the cone (e.g., sun look sHat). Need not be unit.
% %   half_angle_deg: scalar, cone half-angle (deg), e.g. 5
% %   nearDist      : scalar, near clip distance from apex (>= 0)
% %   farDist       : scalar, far  clip distance from apex (> nearDist)
% %   N_frustra     : integer, number of slices along the axis
% %   particle_ids  : [N x 1] indices into grain_counts (if empty -> no weighting)
% %   grain_counts  : [P x 1] grain counts (from num_grains_in_particle_i)
% %
% % Outputs:
% %   counts        : [N_frustra x 1] number of particles in each slice
% %   grainCounts   : [N_frustra x 1] sum of grain_counts for particles in each slice
% %   binEdges      : [N_frustra+1 x 1] edges along axis (distance from apex)
% %   idxCell       : {N_frustra x 1} cell, each cell = indices (into particle_ids) for that slice
% %
% % Notes:
% % - Particles must pass BOTH the angular test (within half-angle) and range test.
% % - Binning is by the scalar projection distance along the cone axis.
% % - If you don't want grain weighting, pass [] for particle_ids and grain_counts.
% 
% arguments
%     points (:,3) double
%     apex   (1,3) double
%     look_vec (1,3) double
%     half_angle_deg (1,1) double {mustBeNonnegative}
%     nearDist (1,1) double {mustBeNonnegative}
%     farDist  (1,1) double {mustBeGreaterThan(farDist, nearDist)}
%     N_frustra (1,1) double {mustBeInteger, mustBePositive}
%     particle_ids (:,1) double = []
%     grain_counts (:,1) double = []
% end
% 
% % Normalize cone axis
% t = look_vec(:);
% t = t / max(norm(t), eps);
% 
% % Vectors from apex to points
% v = points - apex;              % [N x 3]
% d = sqrt(sum(v.^2, 2));         % distances
% proj = v * t;                   % scalar projection onto axis (signed)
% 
% % Angular constraint via perpendicular distance OR cosine test.
% % Use cosine test (stable): u·t >= cos(half_angle)
% u = v ./ max(d, eps);
% cosHalf = cosd(half_angle_deg);
% angOK = sum(u .* t.', 2) >= cosHalf;
% 
% % Range along axis: slice between nearDist and farDist (use projected distance)
% rangeOK = (proj >= nearDist) & (proj <= farDist);
% 
% mask = angOK & rangeOK;
% 
% % Bin edges and indices for valid points
% binEdges = linspace(nearDist, farDist, N_frustra+1).';
% binIdx = discretize(proj(mask), binEdges);   % [#inside x 1], values 1..N_frustra
% 
% % Initialize outputs
% counts = zeros(N_frustra,1);
% grainCounts = zeros(N_frustra,1);
% idxCell = cell(N_frustra,1);
% 
% if ~any(mask)
%     return
% end
% 
% % Base counts
% counts = accumarray(binIdx, 1, [N_frustra 1], @sum, 0);
% 
% % Collect original indices for masked points, if provided
% if ~isempty(particle_ids)
%     idsMasked = particle_ids(mask);
% else
%     % If not provided, track masked row indices within 'points'
%     idsMasked = find(mask);
% end
% 
% % Optional: per-bin index lists
% idxCell = accumarray(binIdx, idsMasked, [N_frustra 1], @(x){x}, {[]});
% 
% % Grain-weighted sums (if grain_counts provided)
% if ~isempty(particle_ids) && ~isempty(grain_counts)
%     % Map to grain counts safely
%     valid = idsMasked >= 1 & idsMasked <= numel(grain_counts);
%     idsMasked = idsMasked(valid);
%     binIdxValid = binIdx(valid);
%     gvals = grain_counts(idsMasked);
%     grainCounts = accumarray(binIdxValid, gvals, [N_frustra 1], @nansum, 0);
% end
% end
