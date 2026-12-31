% The example of the user manual as a script. It works on every computer:
%     run('examples/run_example.m')
% The results are written to examples/results_matlab.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'matlab'));

S = po_session('new');                 % seed 1234, all pathway databases
S = po_session('counts', S, fullfile(here, 'simulated_counts.txt'));
S = po_session('samples', S, fullfile(here, 'simulated_metadata.csv'));
S = po_session('designate', S, 'Condition', 'Arm');

% gene analysis
g = struct('Group1', 'treated', 'Group2', 'control');
S = po_session('normalize', S);
S = po_session('qc', S);
S = po_session('deg', S, g);
S = po_session('showgene', S, 'SULT2A1');   % gene of the scatter plot
S = po_session('gsea', S);
S = po_session('dotplots', S);

% pathway analysis
S = po_session('updown', S);
S = po_session('pathways', S);
S = po_session('test', S, 'class', g);

% the last argument is optional: {result, file name; ...} for other names than the usual ones
po_output('save', {'deg', 'scatter_deg', 'gsea', 'udp', 'activity', 'consistency', ...
    'activity_result', 'consistency_result'}, fullfile(here, 'results_matlab'), ...
    {'deg', 'deg_treated_against_control'});
