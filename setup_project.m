function setup_project()
% SETUP_PROJECT  Add all part folders and the provided course files to the MATLAB path.
%   Call at the top of any script:   setup_project;
%   Works from any current folder, as long as setup_project.m itself can be found
%   (see the note on that below).

%% Add project folders
root = fileparts(mfilename('fullpath'));          % folder that contains this file

folders = {'config', 'utils', ...
           'part1_forward_problem', 'part2_inversion', ...
           'part3_anomalies', 'part3_missing_data', 'part3_challenge', ...
           'discussion'};

for k = 1:numel(folders)
    f = fullfile(root, folders{k});
    if isfolder(f)
        addpath(f);
    else
        fprintf('  [skip]    %s (folder not found)\n', folders{k});
    end
end

%% Add provided course files
instructorFolder = fullfile(root, 'instructor');
if isfolder(instructorFolder)
    addpath(genpath(instructorFolder));
end

% Confirm each needed function/file is found, one line of status each
needed = {'make_geometry', 'make_forward', 'measure', 'reg_recon', ...
          'make_phantom', 'get_phantom', 'show_image', 'relative_error', ...
          'phantom_regions', 'add_anomaly', 'detectability', ...
          'recoverability_map', 'make_missing_masks', 'choose_measurements'};
provided = {'make_scanner', 'score_design'};     % instructor-supplied

for k = 1:numel(needed)
    report(needed{k}, exist(needed{k}, 'file') ~= 0, 'yours');
end
for k = 1:numel(provided)
    report(provided{k}, exist(provided{k}, 'file') ~= 0, 'provided');
end

%% Fix the random seed constant
SEED = 1;                                         % one project-wide seed
rng(SEED);
fprintf('Project ready. Root: %s | rng seed = %d\n', root, SEED);
end

function report(name, found, kind)
    if found
        fprintf('  [ok]      %s\n', name);
    else
        fprintf('  [MISSING] %s (%s)\n', name, kind);
    end
end