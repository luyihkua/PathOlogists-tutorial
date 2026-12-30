% The main steps of the tutorial in MATLAB.
% Start it from the folder of the tutorial:  run('scripts/run_tutorial.m')
here = fileparts(fileparts(mfilename('fullpath')));   % folder of the tutorial
addpath(fullfile(here, 'PathOlogist', 'matlab'));

% input; seed 1234, pathways of Reactome, NCI/Nature and BioCarta
S = po_session('new', 1234, false, 'nokegg');
S = po_session('counts', S, fullfile(here, 'data', 'counts.txt'));
S = po_session('samples', S, fullfile(here, 'data', 'metadata.csv'));
S = po_session('designate', S, 'Condition', 'Condition');
S = po_session('designate', S, 'Value', 'Lactate_mM');

% gene analysis: normalize, filter, transform; sample QC
S = po_session('normalize', S);
S = po_session('qc', S);

% pathway analysis: all genes (the up/down states can take several minutes)
S = po_session('updown', S);
S = po_session('pathways', S);
po_output('save', {'gene_filter', 'qc_table', 'activity', 'consistency'}, fullfile(here, 'my_results_matlab'));

% every condition against normoxia
for c = {'Mild_hypoxia', 'Severe_hypoxia', 'Reoxygenation'}
    g = struct('Group1', c{1}, 'Group2', 'Normoxia');
    S = po_session('deg', S, g);
    S = po_session('showgene', S, 'LDHA');   % gene of the scatter plot
    S = po_session('gsea', S);
    S = po_session('test', S, 'class', g);
    po_output('save', {'deg', 'scatter_deg', 'gsea', 'activity_result', 'consistency_result', 'state_counts'}, ...
        fullfile(here, 'my_results_matlab', [c{1} '_vs_Normoxia']));
end

% several conditions in one group, correlation with lactate, survival
g = struct('Group1', {{'Mild_hypoxia', 'Severe_hypoxia'}}, 'Group2', {{'Normoxia', 'Reoxygenation'}});
S = po_session('test', S, 'class', g);
po_output('save', {'activity_result', 'consistency_result'}, 'my_results_matlab/Low_vs_normal_oxygen');
S = po_session('test', S, 'value');
S = po_session('test', S, 'survival');
po_output('save', {'top_pathways_correlation', 'top_pathways_survival'}, fullfile(here, 'my_results_matlab'));
