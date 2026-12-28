function setup_paths()
%SETUP_PATHS Adds all the project folders to the MATLAB path.
%
%   Run it once per session from any folder. It also makes a copy of simulate_JSF that
%   takes the options as input, used by jsf_simulate.

% project root = folder of this file
root = fileparts(mfilename('fullpath'));
addpath(root);

% folders with MATLAB code
folders = {'core', 'models', 'simulators', 'JSF', 'hrssa', 'analysis', 'experiments', 'tests'};
for i = 1:numel(folders)
    addpath(fullfile(root, folders{i}));
end

copy_simulate_jsf();
end


function copy_simulate_jsf()
% simulate_JSF(model) reads its options from JSF_default_opts, with a fixed seed, Omega
% and dt, while the experiments change them at every run. Here we write a copy in a
% temporary folder, simulate_JSF_opts(model, opts), where only two lines are different:
% the first one and the one that loads JSF_default_opts
txt = fileread(which('simulate_JSF'));
txt = strrep(txt, 'simulate_JSF(model)', 'simulate_JSF_opts(model, opts)');
txt = strrep(txt, 'opts = JSF_default_opts(model.tspan);', '');

folder = fullfile(tempdir, 'jsf_project_copy');
[~, ~] = mkdir(folder);   % no message if we already have the folder
fid = fopen(fullfile(folder, 'simulate_JSF_opts.m'), 'w');
fprintf(fid, '%s', txt);
fclose(fid);
addpath(folder);
end
