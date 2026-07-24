function num_counts_per_cell = compute_amounts_per_cell(traj_combined_full, ... 
    veloc_combined_full, num_grains_in_particle_i, r_edges, theta_edges, z_edges, ...
    count_landed_particles, timestep_index)
%COMPUTE_AMOUNTS_PER_CELL Bin particles at one timestep into cylindrical cells and sum weights.
%
% Inputs
%   traj_combined_full     : [T x N x 3] positions (x,y,z)
%   veloc_combined_full    : [T x N x 3] velocities (vx,vy,vz)
%   num_grains_in_particle_i : [N x 1] or [1 x N] weights per particle
%   r_edges, theta_edges, z_edges : bin edges (1 x (Nr+1), etc.)
%   count_landed_particles : logical; false -> exclude ~zero-speed particles
%   *_unused               : passed-in sizes (ignored; sizes derived from edges)
%   timestep_index         : scalar timestep to analyze
%
% Output
%   num_counts_per_cell : [Nr x Nth x Nz] weighted counts per cell

    % --- sizes derived from edges (robust against mismatches) ---
    Nr  = numel(r_edges)     - 1;
    Nth = numel(theta_edges) - 1;
    Nz  = numel(z_edges)     - 1;

    % --- extract positions and velocities for this timestep ---
    Xp = squeeze(traj_combined_full(timestep_index, :, 1));
    Yp = squeeze(traj_combined_full(timestep_index, :, 2));   % vertical
    Zp = squeeze(traj_combined_full(timestep_index, :, 3));

    Up = squeeze(veloc_combined_full(timestep_index, :, 1));
    Vp = squeeze(veloc_combined_full(timestep_index, :, 2));
    Wp = squeeze(veloc_combined_full(timestep_index, :, 3));

    % Ensure column vectors
    Xp = Xp(:); Yp = Yp(:); Zp = Zp(:);
    Up = Up(:); Vp = Vp(:); Wp = Wp(:);

    % --- global validity mask (positions + velocities all finite) ---
    valid = isfinite(Xp) & isfinite(Yp) & isfinite(Zp) & ...
            isfinite(Up) & isfinite(Vp) & isfinite(Wp);

    Xp = Xp(valid); Yp = Yp(valid); Zp = Zp(valid);
    Up = Up(valid); Vp = Vp(valid); Wp = Wp(valid);

    % Weights aligned to the same particles
    w_all = num_grains_in_particle_i(:);
    if numel(w_all) ~= size(traj_combined_full,2)
        error('weights length (%d) must match particle count N=%d.', ...
              numel(w_all), size(traj_combined_full,2));
    end
    w_all = w_all(valid);

    % --- exclude landed (≈ zero-speed) if requested ---
    speed = sqrt(Up.^2 + Vp.^2 + Wp.^2);
    v_eps = 1e-6;  % tolerance for "zero" speed
    if ~count_landed_particles
        moving = speed > v_eps;
        Xp = Xp(moving); Yp = Yp(moving); Zp = Zp(moving);
        Up = Up(moving); Vp = Vp(moving); Wp = Wp(moving);
        w_all = w_all(moving);
    end

    % Early-out if nothing left
    if isempty(Xp)
        num_counts_per_cell = zeros(Nr, Nth, Nz);
        fprintf('No particles to bin at timestep %d after filtering.\n', timestep_index);
        return;
    end

    % --- map to cylindrical bins: r from (X,Z), theta wrapped to [0,2π) ---
    [theta_p, r_p] = cart2pol(Xp, Zp);     % theta ∈ [-π,π]
    theta_p = mod(theta_p, 2*pi);          % → [0,2π)

    ir = discretize(r_p,     r_edges);     % 1..Nr (NaN if out of bounds)
    it = discretize(theta_p, theta_edges); % 1..Nth
    iz = discretize(Yp,      z_edges);     % 1..Nz

    inside = ~(isnan(ir) | isnan(it) | isnan(iz));

    ir = ir(inside); it = it(inside); iz = iz(inside);
    w_in = w_all(inside);

    % --- sanity checks before accumarray ---
    if isempty(ir)
        num_counts_per_cell = zeros(Nr, Nth, Nz);
        fprintf('All particles fell outside the grid at timestep %d.\n', timestep_index);
        return;
    end

    if any(ir < 1 | ir > Nr) || any(it < 1 | it > Nth) || any(iz < 1 | iz > Nz)
        error('Bin index out of range: max(ir,it,iz)=[%d,%d,%d] vs sizes=[%d,%d,%d].', ...
            max(ir), max(it), max(iz), Nr, Nth, Nz);
    end

    % --- weighted counts per cell ---
    subs = [ir, it, iz];
    num_counts_per_cell = accumarray(subs, w_in, [Nr, Nth, Nz], @sum, 0);

    % --- diagnostics ---
    totalCollected = sum(num_counts_per_cell(:));
    Ninside  = numel(w_in);
    Ntotal   = numel(valid) - sum(~valid);  %#ok<NASGU> % for readability
    fprintf('sum(counts)=%g, in-cells=%d (post-filter), timestep=%d\n', ...
            totalCollected, Ninside, timestep_index);
end