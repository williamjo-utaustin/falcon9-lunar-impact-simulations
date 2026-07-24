function h = plot_plumes_dual_times(trajA, trajB, timesSpec, opts)
% PLOT_PLUMES_DUAL_TIMES  Overlay two ejecta clouds at selected times.
%
% trajA : [T1 x N1 x 3], e.g. traj_combined_full  (components = [x y z])
% trajB : [T2 x N2 x 3], e.g. extra_traj_combined_full
% timesSpec : numeric vector of seconds OR struct with fields .start .stop .step (s)
% opts : (optional struct) fields below. All are optional.
%   dtA, dtB             : time step (s) for trajA / trajB (default 1)
%   frameTimesA/B        : explicit 1xT time stamps (s) for trajA / trajB (overrides dt*)
%   maxPanels            : max # of panels (default 6 -> up to 2x3 grid)
%   viewAZEL             : [az el] view (default [0 0])  -> plots [x z y] with y vertical
%   showPlane            : draw ground plane y=0 (default true)
%   zcap                 : clamp vertical max ([]) no clamp
%   sampleA/sampleB      : max points per frame per set (default 3e4 each)
%   msA/msB              : marker sizes (default 4 / 3)
%   colA/colB            : colors (default [0 0.45 0.74] / [0.7 0.7 0.7])
%   alphaA/alphaB        : face alpha (default 1 / 0.5)
%   suppressExponent     : set ZAxis.Exponent = 0 (default true)
%   legendStrings        : {'traj A','traj B'} (default)

    if nargin < 4 || isempty(opts), opts = struct; end
    d.dtA = 1; d.dtB = 1;
    d.frameTimesA = []; d.frameTimesB = [];
    d.maxPanels = 6; d.viewAZEL = [0 0]; d.showPlane = true;
    d.zcap = []; d.sampleA = 3e4; d.sampleB = 3e4;
    d.msA = 4; d.msB = 3;
    d.colA = [0 0.45 0.74]; d.colB = [0.7 0.7 0.7];
    d.alphaA = 1.0; d.alphaB = 0.5;
    d.suppressExponent = true;
    d.legendStrings = {'traj A','traj B'};
    opts = local_merge(opts, d);

    % --- derive time axes
    T1 = size(trajA,1); T2 = size(trajB,1);
    if isempty(opts.frameTimesA), ftA = (0:T1-1) * opts.dtA; else, ftA = opts.frameTimesA(:).'; end
    if isempty(opts.frameTimesB), ftB = (0:T2-1) * opts.dtB; else, ftB = opts.frameTimesB(:).'; end

    % --- resolve list of seconds to plot (intersection of both time ranges)
    if isstruct(timesSpec)
        ts = timesSpec.start : timesSpec.step : timesSpec.stop;
    else
        ts = timesSpec(:).';
    end
    tmin = max(min(ftA), min(ftB));
    tmax = min(max(ftA), max(ftB));
    ts = ts(ts >= tmin & ts <= tmax);
    if isempty(ts), error('No times within both trajectories: [%.6g, %.6g] s.', tmin, tmax); end
    if numel(ts) > opts.maxPanels, ts = ts(1:opts.maxPanels); end
    K = numel(ts);

    % --- map seconds -> frame indices (nearest)
    idxA = arrayfun(@(t) find(abs(ftA - t) == min(abs(ftA - t)), 1), ts);
    idxB = arrayfun(@(t) find(abs(ftB - t) == min(abs(ftB - t)), 1), ts);

    % --- figure + layout
    h.fig = figure('Name','Plumes (dual overlay)','Units','normalized','Position',[0.04 0.06 0.92 0.84]);
    ncols = min(3, max(1, ceil(K/2))); nrows = ceil(K / ncols);
    h.tl = tiledlayout(nrows, ncols, 'Padding','compact','TileSpacing','compact');

    % --- robust global limits to avoid outliers exploding axes
    [xlo,xhi,ylo,yhi,zlo,zhi] = local_robust_limits(trajA, idxA, trajB, idxB, opts);
    if ~isempty(opts.zcap), zhi = min(zhi, opts.zcap); end
    if zhi <= zlo, zhi = zlo + 1; end

    h.axes = gobjects(K,1); h.A = gobjects(K,1); h.B = gobjects(K,1);

    for k = 1:K
        nexttile; ax = gca; h.axes(k) = ax; hold(ax,'on');

        % -- A (trajA)
        A = squeeze(trajA(idxA(k),:,:));         % [N x 3] as [x y z]
        if ~isempty(A)
            if size(A,1) > opts.sampleA
                rng(100+k); A = A(randperm(size(A,1), opts.sampleA), :);
            end
            XA = A(:,1); ZA = A(:,2); YA = A(:,3);  % plot [x z y] with y vertical
            h.A(k) = scatter3(ax, XA, ZA, YA, opts.msA, 'filled',...
                'MarkerFaceColor',opts.colA, 'MarkerFaceAlpha',opts.alphaA);
        end

        % -- B (trajB)
        B = squeeze(trajB(idxB(k),:,:));
        if ~isempty(B)
            if size(B,1) > opts.sampleB
                rng(200+k); B = B(randperm(size(B,1), opts.sampleB), :);
            end
            XB = B(:,1); ZB = B(:,2); YB = B(:,3);
            h.B(k) = scatter3(ax, XB, ZB, YB, opts.msB, 'filled',...
                'MarkerFaceColor',opts.colB, 'MarkerFaceAlpha',opts.alphaB);
        end

        % -- ground plane y=0
        if opts.showPlane
            [XX,ZZ] = meshgrid(linspace(xlo,xhi,2), linspace(ylo,yhi,2));
            surf(ax, XX, ZZ, zeros(size(XX)), 'EdgeColor','none', 'FaceAlpha',0.06);
        end

        view(ax, opts.viewAZEL(1), opts.viewAZEL(2)); grid(ax,'on'); axis(ax,'equal');
        xlim(ax,[xlo xhi]); ylim(ax,[ylo yhi]); zlim(ax,[zlo zhi]);
        xlabel(ax,'x'); ylabel(ax,'z'); zlabel(ax,'y (vertical)');
        title(ax, sprintf('t = %.3f s', ts(k)), 'FontWeight','bold');
        if opts.suppressExponent, try, ax.ZAxis.Exponent = 0; end, end
        hold(ax,'off');
    end

