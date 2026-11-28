% Adds the repo folders to the MATLAB path. Run once per session from anywhere:
%   run('path/to/samsung-30q-dfn-model/setup_paths.m')
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'data'), ...
        fullfile(root, 'matlab_standalone'), ...
        fullfile(root, 'matlab_simscape'));
fprintf('Samsung 30Q DFN paths added: %s\n', root);
