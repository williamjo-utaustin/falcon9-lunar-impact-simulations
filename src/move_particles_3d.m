function [particles, traj, landed_mask, veloc, meta] = move_particles_3d(particles, dt, steps, g, recordTraj, sampleTimesSec, varargin)
% Semi-implicit Euler with spherical planetary gravity.
% Launch point: (0, R_moon, 0) in Moon-centred Cartesian.
% particles.pos is in LOCAL coords relative to launch point.
% Recorded traj is also in LOCAL coords relative to launch point.
% Landing: |pos_global| <= R_moon.

    p = inputParser;
    addParameter(p, 'progress',      false);
    addParameter(p, 'progressEvery', max(1,ceil(steps/50)));
    addParameter(p, 'label',         '');
    addParameter(p, 'useWaitbar',    false);
    addParameter(p, 'R_moon',        1737.4e3);   % metres
    parse(p, varargin{:});
    showProgress  = p.Results.progress;
    progressEvery = p.Results.progressEvery;
    label         = p.Results.label;
    useWaitbar    = p.Results.useWaitbar;
    R_moon        = p.Results.R_moon;

    if useWaitbar
        hwb = waitbar(0, sprintf('[%s] integrating...', label));
    end

    if nargin < 2 || isempty(dt),         dt = 0.01;   end
    if nargin < 3 || isempty(steps),      steps = 100; end
    if nargin < 4 || isempty(g),          g = 1.62;    end
    if nargin < 5 || isempty(recordTraj), recordTraj = false; end
    if nargin < 6,                         sampleTimesSec = []; end

    % Launch point in Moon-centred Cartesian
    origin = [0, R_moon, 0];   % [1 x 3]

    % pos/vel are in LOCAL coords (relative to origin)
    pos_local = particles.pos;   % [N x 3]
    vel       = particles.vel;   % [N x 3]
    N         = size(pos_local, 1);

    % Convert to global Moon-centred Cartesian for physics
    pos = pos_local + origin;    % [N x 3]

    %% Clamp particles already below surface
    r     = sqrt(sum(pos.^2, 2));
    below = r < R_moon;
    if any(below)
        rhat         = pos(below,:) ./ max(r(below), eps);
        pos(below,:) = rhat * R_moon;
        vel(below,:) = 0;
    end
    active = ~below;

    %% Sampling setup
    denseMode = ~recordTraj || isempty(sampleTimesSec);

    if recordTraj
        if denseMode
            sample_idx      = (1:(steps+1)).';
            frame_times_sec = (0:steps).' * dt;
        else
            if iscell(sampleTimesSec)
                ts = [];
                for i = 1:numel(sampleTimesSec)
                    s = sampleTimesSec{i};
                    ts = [ts, s.start : s.step : s.stop];
                end
            else
                ts = sampleTimesSec(:).';
            end
            t_end = steps * dt;
            ts = ts(ts >= 0 & ts <= t_end);
            if isempty(ts) || ts(1) > 0, ts = [0, ts]; end
            ts = unique(ts, 'stable');
            sample_idx = 1 + floor(ts./dt + 1e-9);
            sample_idx = min(steps+1, max(1, sample_idx(:)));
            [sample_idx, iu] = unique(sample_idx, 'stable');
            frame_times_sec  = ((sample_idx-1) * dt).';
            ts = ts(iu);
        end

        M           = numel(sample_idx);
        traj        = zeros(M, N, 3);   % LOCAL coords
        landed_mask = false(M, N);
        veloc       = zeros(M, N, 3);
    else
        traj = []; landed_mask = []; veloc = []; frame_times_sec = []; sample_idx = [];
    end

    %% Write t=0
    if recordTraj
        write_ptr = 1;
        if sample_idx(write_ptr) == 1
            traj(write_ptr,:,:)      = pos - origin;   % store LOCAL
            landed_mask(write_ptr,:) = ~active;
            veloc(write_ptr,:,:)     = vel;
            write_ptr = write_ptr + 1;
        end
    end

    last_written_frame = 1;

    %% Time integration
    for s = 1:steps

        if any(active)
            %% Radial gravity toward Moon centre
            r_act    = sqrt(sum(pos(active,:).^2, 2));       % [Nact x 1]
            rhat_act = pos(active,:) ./ max(r_act, eps);     % [Nact x 3]
            acc      = -g .* rhat_act;                        % [Nact x 3]

            %% Semi-implicit Euler
            vel(active,:) = vel(active,:) + dt .* acc;
            pos(active,:) = pos(active,:) + dt .* vel(active,:);
        end

        %% Landing: |pos| <= R_moon
        r   = sqrt(sum(pos.^2, 2));
        hit = active & (r <= R_moon);
        if any(hit)
            rhat         = pos(hit,:) ./ max(r(hit), eps);
            pos(hit,:)   = rhat * R_moon;   % snap to surface
            vel(hit,:)   = 0;
            active(hit)  = false;
        end

        %% Record frame in LOCAL coords
        if recordTraj && write_ptr <= numel(sample_idx)
            current_frame = s + 1;
            while write_ptr <= numel(sample_idx) && sample_idx(write_ptr) == current_frame
                traj(write_ptr,:,:)      = pos - origin;   % LOCAL
                landed_mask(write_ptr,:) = ~active;
                veloc(write_ptr,:,:)     = vel;
                last_written_frame       = current_frame;
                write_ptr = write_ptr + 1;
            end
        end

        if ~any(active) && (~recordTraj || write_ptr > numel(sample_idx))
            break
        end

        if showProgress && (s==1 || s==steps || mod(s,progressEvery)==0)
            fprintf('\r[%s] step %6d / %6d   t = %8.2f s', label, s, steps, s*dt);
            drawnow limitrate;
        end
        if useWaitbar && (mod(s,progressEvery)==0 || s==steps)
            waitbar(s/steps, hwb, sprintf('[%s] %d/%d   t=%.1f s', label, s, steps, s*dt));
        end
    end

    if showProgress, fprintf('\n'); end
    if useWaitbar,   close(hwb);   end

    %% Pad remaining samples
    if recordTraj && write_ptr <= numel(sample_idx)
        for j = write_ptr:numel(sample_idx)
            traj(j,:,:)      = pos - origin;   % LOCAL
            landed_mask(j,:) = true;
            veloc(j,:,:)     = vel;
        end
    end

    % Return in LOCAL coords
    particles.pos = pos - origin;
    particles.vel = vel;

    if nargout >= 5
        meta = struct('frame_times_sec', frame_times_sec, ...
                      'dt', dt, 'steps', steps, ...
                      't_end_eff', (max(1,last_written_frame)-1)*dt);
    end
end