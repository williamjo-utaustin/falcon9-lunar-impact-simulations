function [lower_lampshade, upper_spike, stats] = open_from_folder(file_folder_containing_data, x, hasHeader, cases, timesteps, orientation)
% OPEN_FROM_FOLDER  Load target/impactor CSVs from a "<orientation>_porosity_X[_<speed>kms]" folder.
%   Supports optional tail-end velocity specifier, e.g. "upright_longer_porosity_0_2p48kms".
%
% Outputs stats.speed_kms (if detected).

    % ---------------- defaults & parsing ----------------
    if nargin < 3 || isempty(hasHeader),  hasHeader = true; end
    if nargin < 4 || isempty(cases),      cases = setdiff(1:8, 4); end
    if nargin < 5 || isempty(timesteps),  timesteps = 0:99; end

    %--------------------------------------------------------------------------
    % Parse dataset metadata from folder name
    %
    % Supported naming conventions:
    %
    %   1) Legacy format (with optional speed):
    %        <orientation>_porosity_<X>_<Vp>kms
    %        e.g. upright_longer_porosity_0_2p50kms
    %
    %   2) New const-porosity format (no speed encoded):
    %        <dataset_family>_constpor_<X>
    %        e.g. centaur_waterice_constpor_0
    %
    % The goal is to robustly infer:
    %   - orientation / dataset family label
    %   - porosity value (x)
    %   - impact speed in km/s (if encoded; otherwise NaN)
    %--------------------------------------------------------------------------
    
    folderStr = char(file_folder_containing_data);
    
    % Default: assume no speed encoded in the folder name
    speed_kms = NaN;
    
    %--------------------------------------------------------------------------
    % Pattern A: Legacy naming with "_porosity_"
    % Example:
    %   upright_longer_porosity_0_2p48kms
    %--------------------------------------------------------------------------
    tok = regexp( ...
        folderStr, ...
        '([A-Za-z_]+)_porosity_(\d+)(?:_([\dp]+)kms)?', ...
        'tokens', 'once' );
    
    if ~isempty(tok)
        % tok{1} = orientation string (e.g. "upright_longer")
        % tok{2} = porosity integer (e.g. "0")
        % tok{3} = optional speed token (e.g. "2p48")
        orientation = tok{1};
        x           = str2double(tok{2});
    
        % If a speed token exists, convert "2p48" → 2.48 km/s
        if numel(tok) >= 3 && ~isempty(tok{3})
            speed_str = strrep(tok{3}, 'p', '.');
            speed_kms = str2double(speed_str);
        end
    
    else
        %--------------------------------------------------------------------------
        % Pattern B: New naming scheme with "_constpor_"
        % Example:
        %   centaur_waterice_constpor_0
        %
        % No speed information is encoded here.
        %--------------------------------------------------------------------------
        tok2 = regexp(folderStr, '([A-Za-z_]+)_incpor_(\d+)', 'tokens', 'once');
        %tok2 = regexp(folderStr, '([A-Za-z_]+)_constpor_(\d+)', 'tokens', 'once');
        
        if ~isempty(tok2)
            % Folder name is a dataset label only.
            % Do NOT override orientation, which controls file naming.
            x = str2double(tok2{2});
            speed_kms = NaN;

    
        else
            %--------------------------------------------------------------------------
            % Fallback behavior:
            % Folder name does not match any known pattern.
            % Use conservative defaults to avoid crashing downstream code.
            %--------------------------------------------------------------------------
            orientation = 'upright';
            x           = 0;
            speed_kms   = NaN;
        end
    end


    % --------------- add ./codes to path (once) --------
    thisFile = mfilename('fullpath');
    thisDir  = fileparts(thisFile);
    [maybeParent, last] = fileparts(thisDir);

    if strcmpi(last, 'codes')
        codesDir = thisDir;
    else
        codesDir = fullfile(thisDir, 'codes');
        if ~isfolder(codesDir)
            codesDir = fullfile(maybeParent, 'codes');
        end
    end
    if isfolder(codesDir) && ~contains(path, [codesDir pathsep])
        addpath(codesDir);
        addpath(genpath(codesDir));
        rehash;
    end

    % --------------- sanity check folder ----------------
    if ~isfolder(file_folder_containing_data)
        warning('Folder not found: %s (proceeding anyway with orientation="%s", x=%d)', ...
                 file_folder_containing_data, orientation, x);
    end
    
    % --------------- load TARGET (lower_lampshade) ------
    [lower_lampshade, opened_target, inputDir_target] = load_porosity_arrays( ...
        x, orientation, hasHeader, cases, timesteps, {'target'}, file_folder_containing_data);
    fprintf('Opened %d files from %s\n', opened_target, inputDir_target);
    % --------------- load IMPACTOR (upper_spike) --------
    [upper_spike, opened_impactor, inputDir_impactor] = load_porosity_arrays( ...
        x, orientation, hasHeader, cases, timesteps, {'impactor'}, file_folder_containing_data);

    fprintf('Opened %d files from %s\n', opened_target, inputDir_target);
    if ~isempty(lower_lampshade)
        fprintf('Lower Lampshade Size (Should have more columns than the upper spike): [%d rows, %d cols]\n', size(lower_lampshade,1), size(lower_lampshade,2));
    else
        fprintf('No data loaded for TARGET.\n');
    end

    fprintf('Opened %d files from %s\n', opened_impactor, inputDir_impactor);
    if ~isempty(upper_spike)
        fprintf('Upper Spike Size (Should have less columns than the upper spike): [%d rows, %d cols]\n', size(upper_spike,1), size(upper_spike,2));
    else
        fprintf('No data loaded for IMPACTOR.\n');
    end

    % --------------- pack stats -------------------------
    stats = struct( ...
        'opened_target',       opened_target, ...
        'opened_impactor',     opened_impactor, ...
        'inputDir_target',     inputDir_target, ...
        'inputDir_impactor',   inputDir_impactor, ...
        'orientation',         orientation, ...
        'x',                   x, ...
        'speed_kms',           speed_kms, ...
        'hasHeader',           hasHeader, ...
        'cases',               cases, ...
        'timesteps',           timesteps ...
    );

    % Print parsed info
    fprintf('Orientation: %s | Porosity: %d | Speed: %.3f km/s\n', orientation, x, speed_kms);
end



