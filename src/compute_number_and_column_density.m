function [number_density, column_density_r] = ...
    compute_number_and_column_density(num_counts_per_cell, V_cell, r_edges)

%COMPUTE_NUMBER_AND_COLUMN_DENSITY
%   Compute per-cell number density and the column density integrated over radius.
%
% Inputs
%   num_counts_per_cell : [Nr x Ntheta x Nz] counts (e.g., grains) per cell
%   V_cell              : [Nr x Ntheta x Nz] cell volumes (m^3)
%   r_edges             : [1 x (Nr+1)] radial edges (m)
%   z_edges   (optional): [1 x (Nz+1)] vertical edges (m) -> used to return z_centers
%
% Outputs
%   number_density      : [Nr x Ntheta x Nz] counts / m^3
%   column_density_r    : [Ntheta x Nz]      ∑_r n(r_i,θ,z) Δr_i  (counts / m^2)
%   z_centers           : [1 x Nz]           0.5*(z_k + z_{k+1})  (returned only if z_edges provided)
%
% Notes
%   - r_edges MUST be edges (length Nr+1). Δr = diff(r_edges).
%   - We do a safe divide for number_density (skip zero-volume cells).
%   - column_density_r integrates ONLY over radius (not θ or z).

    % ---------- validate sizes ----------
    assert(isequal(size(num_counts_per_cell), size(V_cell)), ...
        'num_counts_per_cell and V_cell must be the same size.');
    Nr = numel(r_edges) - 1;
    assert(size(num_counts_per_cell,1) == Nr, ...
        'First dim of inputs (%d) must match numel(r_edges)-1 (%d).', ...
        size(num_counts_per_cell,1), Nr);

    % ---------- number density (safe divide) ----------
    number_density = zeros(size(num_counts_per_cell), 'like', num_counts_per_cell);
    mask = V_cell > 0;
    number_density(mask) = num_counts_per_cell(mask) ./ V_cell(mask);

    % ---------- column density over radius: Σ_r n·Δr ----------
    dr  = diff(r_edges);                 % [1 x Nr]
    dr3 = reshape(dr, [Nr, 1, 1]);       % [Nr x 1 x 1] for broadcasting

    % Implicit expansion (R2016b+); fallback to bsxfun if needed
    try
        nd_weighted = number_density .* dr3;    % [Nr x Ntheta x Nz]
    catch
        nd_weighted = bsxfun(@times, number_density, dr3);
    end

    % Sum over r (dimension 1) → [1 x Ntheta x Nz], then squeeze → [Ntheta x Nz]
    column_density_r = squeeze(sum(nd_weighted, 1));

end
