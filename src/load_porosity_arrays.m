function [all_data, openedCount, inputDir] = load_porosity_arrays( ...
    x, orientation, hasHeader, cases, timesteps, kinds, baseFolder)
%LOAD_POROSITY_ARRAYS Load and vertically concatenate CSVs into one array.
%   Supports optional baseFolder override for custom directories, e.g.
%   "input/upright_longer_porosity_0_2p48kms".
%
%   Usage examples:
%       load_porosity_arrays(0, 'upright', true, [], [], {'target'});
%       load_porosity_arrays(0, 'upright', true, [], [], {'target'}, 'input/upright_longer_porosity_0_2p48kms');

    % -------------------- defaults --------------------
    if nargin < 1 || isempty(x),           x = 0; end
    if nargin < 2 || isempty(orientation), orientation = 'upright'; end
    if nargin < 3 || isempty(hasHeader),   hasHeader = true; end
    if nargin < 4 || isempty(cases),       cases = setdiff(1:8, 4); end
    if nargin < 5 || isempty(timesteps),   timesteps = 0:99; end
    if nargin < 6 || isempty(kinds),       kinds = {'impactor','target'}; end

    COL_MASS_TOTAL    = 6;
    COL_MASS_ICE      = 8;
    COL_MASS_REGOLITH = 9;

    % ----------------- resolve paths ------------------
    if nargin >= 7 && ~isempty(baseFolder)
        % use explicit folder path provided
        inputDir = char(baseFolder);
    else
        % default legacy behavior
        thisFile    = mfilename('fullpath');
        codesDir    = fileparts(thisFile);
        projectRoot = fileparts(codesDir);  % assumes this file is in ./codes
        inputDir    = fullfile(projectRoot, 'input', sprintf('%s_porosity_%d', orientation, x));
    end

    if ~isfolder(inputDir)
        error('Input folder not found: %s', inputDir);
    end

    fprintf('>> Loading data from: %s\n', inputDir);

    % ----------------------------------------------------
    % Determine filename convention from folder name
    % ----------------------------------------------------
    [~, folderName] = fileparts(inputDir);
    
    % New-style datasets use folder name as filename prefix
    useFolderPrefix = contains(folderName, '_constpor_')  || contains(folderName, '_incpor_') || contains(folderName, '_decpor_');

    % ------------------- read loop --------------------
    all_data    = [];
    openedCount = 0;

    for y = cases
        for k = 1:numel(kinds)
            kind = kinds{k};
            for t = timesteps
                % File naming pattern (adjust if needed)
                % fname = sprintf('%s_porosity_%d_case_%d_2_%s_%d.csv', orientation, x, y, kind, t);
                
                if useFolderPrefix
                    % New-style filenames:
                    % <folder>_case_<case>_<kind>_<timestep>.csv
                    fname = sprintf('%s_case_%d_%s_%d.csv', ...
                        folderName, y, kind, t);
                else
                    % Legacy filenames:
                    % <orientation>_porosity_<x>_case_<case>_2_<kind>_<timestep>.csv
                    fname = sprintf('%s_porosity_%d_case_%d_%s_%d.csv', ...
                        orientation, x, y, kind, t);
                end

                fpath = fullfile(inputDir, fname);
                if ~isfile(fpath), continue; end

                try
                    if hasHeader
                        A = readmatrix(fpath, 'NumHeaderLines', 1);
                    else
                        A = readmatrix(fpath);
                    end
                catch
                    warning('Could not read file: %s', fpath);
                    continue;
                end

                if isempty(A), continue; end
                if isvector(A), A = A(:).'; end  % ensure row shape

                all_data    = append_to_array(all_data, A);
                openedCount = openedCount + 1;
            end
        end
    end

    % % Ensemble-average column 6
    % if ~isempty(all_data) && size(all_data,2) >= 6
    %     N = numel(cases);
    %     all_data(:,6) = all_data(:,6) ./ N;
    % end

    if ~isempty(all_data)
        N = numel(cases);
    
        % Determine whether ONLY impactor data were loaded
        onlyImpactor = (numel(kinds) == 1) && strcmpi(kinds{1}, 'impactor');
    
        if onlyImpactor
            % --------------------------------------------
            % ONLY impactor → ensemble-average mass column
            % --------------------------------------------
            if size(all_data,2) >= COL_MASS_TOTAL
                all_data(:,COL_MASS_TOTAL) = all_data(:,COL_MASS_TOTAL) ./ N;
            end
    
        else
            % ----------------------------------------------------
            % Target-only OR mixed → ensemble-average 6, 8, and 9
            % ----------------------------------------------------
            if size(all_data,2) >= 6
                all_data(:,COL_MASS_TOTAL) = all_data(:,COL_MASS_TOTAL) ./ N;
            end
            if size(all_data,2) >= 8
                all_data(:,COL_MASS_ICE) = all_data(:,COL_MASS_ICE) ./ N;
            end
            if size(all_data,2) >= 9
                all_data(:,COL_MASS_REGOLITH) = all_data(:,COL_MASS_REGOLITH) ./ N;
            end
        end
    end

end



% 
% function [all_data, openedCount, inputDir] = load_porosity_arrays(x, orientation, hasHeader, cases, timesteps, kinds, baseFolder)
% %LOAD_POROSITY_ARRAYS Load and vertically concatenate CSVs into one array.
% %   Supports optional baseFolder override for custom directories, e.g.
% %   "input/upright_longer_porosity_0_2p48kms".
% %
% %   Usage examples:
% %       load_porosity_arrays(0, 'upright', true, [], [], {'target'});
% %       load_porosity_arrays(0, 'upright', true, [], [], {'target'}, 'input/upright_longer_porosity_0_2p48kms');
% 
%     % -------------------- defaults --------------------
%     if nargin < 1 || isempty(x),           x = 0; end
%     if nargin < 2 || isempty(orientation), orientation = 'upright'; end
%     if nargin < 3 || isempty(hasHeader),   hasHeader = true; end
%     if nargin < 4 || isempty(cases),       cases = setdiff(1:8, 4); end
%     if nargin < 5 || isempty(timesteps),   timesteps = 0:99; end
%     if nargin < 6 || isempty(kinds),       kinds = {'impactor','target'}; end
% 
%     % ----------------- resolve paths ------------------
%     if nargin >= 7 && ~isempty(baseFolder)
%         % use explicit folder path provided
%         inputDir = char(baseFolder);
%     else
%         % default legacy behavior
%         thisFile    = mfilename('fullpath');
%         codesDir    = fileparts(thisFile);
%         projectRoot = fileparts(codesDir);  % assumes this file is in ./codes
%         inputDir    = fullfile(projectRoot, 'input', sprintf('%s_porosity_%d', orientation, x));
%     end
% 
%     if ~isfolder(inputDir)
%         error('Input folder not found: %s', inputDir);
%     end
% 
%     fprintf('>> Loading data from: %s\n', inputDir);
% 
%     % ----------------------------------------------------
%     % Determine filename convention from folder name
%     % ----------------------------------------------------
%     [~, folderName] = fileparts(inputDir);
% 
%     % New-style datasets use folder name as filename prefix
%     useFolderPrefix = contains(folderName, '_constpor_');
% 
% 
% 
% 
% 
%     % ------------------- read loop --------------------
%     all_data    = [];
%     openedCount = 0;
% 
%     for y = cases
%         for k = 1:numel(kinds)
%             kind = kinds{k};
%             for t = timesteps
%                 % File naming pattern (adjust if needed)
%                 % fname = sprintf('%s_porosity_%d_case_%d_2_%s_%d.csv', orientation, x, y, kind, t);
% 
%                 if useFolderPrefix
%                     % New-style filenames:
%                     % <folder>_case_<case>_<kind>_<timestep>.csv
%                     fname = sprintf('%s_case_%d_%s_%d.csv', ...
%                         folderName, y, kind, t);
%                 else
%                     % Legacy filenames:
%                     % <orientation>_porosity_<x>_case_<case>_2_<kind>_<timestep>.csv
%                     fname = sprintf('%s_porosity_%d_case_%d_2_%s_%d.csv', ...
%                         orientation, x, y, kind, t);
%                 end
% 
% 
% 
%                 fpath = fullfile(inputDir, fname);
% 
% 
%                 if ~isfile(fpath), continue; end
% 
%                 try
%                     if hasHeader
%                         A = readmatrix(fpath, 'NumHeaderLines', 1);
%                     else
%                         A = readmatrix(fpath);
%                     end
%                 catch
%                     warning('Could not read file: %s', fpath);
%                     continue;
%                 end
% 
%                 if isempty(A), continue; end
%                 if isvector(A), A = A(:).'; end  % ensure row shape
% 
%                 all_data    = append_to_array(all_data, A);
%                 openedCount = openedCount + 1;
%             end
%         end
%     end
% 
%     % Ensemble-average column 6
%     if ~isempty(all_data) && size(all_data,2) >= 6
%         N = numel(cases);
%         all_data(:,6) = all_data(:,6) ./ N;
%     end
% end

% ---------- local helper ----------
function B = append_to_array(B, A)
    if isempty(A), return; end
    if isempty(B), B = A; return; end
    c1 = size(B, 2); c2 = size(A, 2);
    if c1 < c2
        B(:, end+1:c2) = NaN;
    elseif c2 < c1
        A(:, end+1:c1) = NaN;
    end
    B = [B; A];
end