function setup_paths()
% SETUP_PATHS Add TWPD simulator directories to the MATLAB search path.
%
%   Adds params/, src/core/, src/check/, validation/, and tests/ relative
%   to the twpd_matlab root directory. Side-effect free beyond path setup.

    rootDir = fileparts(mfilename('fullpath'));
    subDirs = {'params', fullfile('src', 'core'), fullfile('src', 'check'), ...
               'validation', 'tests'};
    for k = 1:numel(subDirs)
        p = fullfile(rootDir, subDirs{k});
        if exist(p, 'dir')
            addpath(p);
        end
    end

    % Ensure output directories exist
    outDirs = {'results', 'figs'};
    for k = 1:numel(outDirs)
        p = fullfile(rootDir, outDirs{k});
        if ~exist(p, 'dir')
            mkdir(p);
        end
    end
end
