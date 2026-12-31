% Starts PathOlogist in MATLAB on Windows, macOS and Linux.
% Open this file in MATLAB and press Run, or type
%     run('path/to/PathOlogist/start_matlab.m')
% The folder with the functions is added to the search path of this session.
po_here = fullfile(fileparts(mfilename('fullpath')), 'matlab');
if ~exist(fullfile(po_here, 'PathOlogist.m'), 'file')
    error('The folder "matlab" was not found. Unzip the package completely and keep this file in it.');
end
if ~exist('OCTAVE_VERSION', 'builtin')
    if verLessThan('matlab', '8.4')
        error('PathOlogist needs MATLAB R2014b or later.');
    end
    if isempty(ver('stats')) || ~license('test', 'Statistics_Toolbox')
        error(['PathOlogist needs the Statistics and Machine Learning Toolbox. ' ...
            'Install it on the tab Home with Add-Ons, then run this file again.']);
    end
end
addpath(po_here);
clear po_here
PathOlogist;
