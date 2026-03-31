function mcRoot = setup_paths()
%SETUP_PATHS  Add project utilities and MCmatlab to the MATLAB path.
%
%   mcRoot = setup_paths()
%
%   Adds utils/ (contains props.m) and MCmatlab (external dependency).
%
%   MCmatlab location is resolved in this order:
%     1. MCMATLAB_ROOT environment variable (recommended for HPC)
%     2. Parent directory of this repo (if repo is placed inside MCmatlab)
%
%   Example (standalone):
%     setenv('MCMATLAB_ROOT', '/path/to/ankrh-MCmatlab-4');
%     setup_paths();
%
%   Example (repo inside MCmatlab directory):
%     cd ankrh-MCmatlab-4/thesis-mc-simulations
%     setup_paths();   % auto-detects parent as MCmatlab root

    repoRoot = fileparts(mfilename('fullpath'));

    % Add utils/ for props.m and other shared functions
    addpath(fullfile(repoRoot, 'utils'));

    % Locate MCmatlab root
    mcRoot = getenv('MCMATLAB_ROOT');
    if isempty(mcRoot)
        candidate = fullfile(repoRoot, '..');
        if exist(fullfile(candidate, '+MCmatlab'), 'dir')
            mcRoot = candidate;
        else
            error(['MCmatlab not found. Either:\n' ...
                   '  1. Set MCMATLAB_ROOT environment variable, or\n' ...
                   '  2. Place this repo inside the MCmatlab directory.\n' ...
                   'See README.md for details.']);
        end
    end

    addpath(mcRoot);
    addpath(fullfile(mcRoot, 'helperfuncs'));
    cd(mcRoot);
end
