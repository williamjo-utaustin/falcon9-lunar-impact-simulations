function out = run_particle_pipeline(rngSeed, ...
    lower_lampshade_nsp2, extra_particles_lower_lampshade_nsp2, ...
    slice_width, slice_offset, clonesPer, pct_radial, pct_vertical, ...
    angJitterDeg, phiUniform, keep_in_slice)

    % Set seed
    rng(rngSeed);


    % -----------------------------
    % Create base particles
    % -----------------------------
    particles = make_particles_from_data( ...
        lower_lampshade_nsp2, rngSeed, slice_width, slice_offset);

    extra_particles = make_particles_from_data( ...
        extra_particles_lower_lampshade_nsp2, rngSeed, slice_width, slice_offset);

    % -----------------------------
    % Clone + jitter
    % -----------------------------
    particles_10 = split_and_jitter_particles( ...
        particles, clonesPer, pct_radial, pct_vertical, rngSeed, true, ...
        angJitterDeg, phiUniform, slice_width, slice_offset, keep_in_slice);

    extra_particles_10 = split_and_jitter_particles( ...
        extra_particles, clonesPer, pct_radial, pct_vertical, rngSeed, true, ...
        angJitterDeg, phiUniform, slice_width, slice_offset, keep_in_slice);

    % -----------------------------
    % Collapse + full expansion
    % -----------------------------
    [particles_full, particles_combined_full] = generate_jitters_and_collapse( ...
        particles_10, particles, clonesPer, pct_radial, pct_vertical, ...
        rngSeed, angJitterDeg, phiUniform, slice_width, slice_offset, keep_in_slice, true);

    % Store in output struct
    out.core     = particles;
    out.full     = particles_full;
    out.combined = particles_combined_full;
end
