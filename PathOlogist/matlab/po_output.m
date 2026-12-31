function f = po_output(action, varargin)
%PO_OUTPUT  Results are kept in memory; files are written only by 'save'.
%   po_output('put', key, text, file, fcn)  keep a result; fcn(path) writes it; a fifth
%                                           value true: not counted as unsaved; a sixth
%                                           value: what a project file needs to know
%   po_output('forget', keys)               drop results that are out of date; a key
%                                           that ends in * stands for all that start so
%   po_output('list')                       struct array: Key, Text, File, Saved
%   po_output('section', name)              the results of one section of the window
%   po_output('save', keys, folder, names)  write these results and run_info.txt;  names:
%                                           cell {key, file name; ...} for files that shall not
%                                           have the usual name
%   po_output('target', key, name)          file name of a result: the usual one, or name;
%                                           tables always end in .txt and pictures in .png
%   po_output('targets', keys, names)       the same for several results, cell; no name twice
%   po_output('unsaved')                    number of results not yet saved
%   po_output('width', inches)               width of saved pictures ([]: the usual size of
%                                           each); without a value: the present setting
%   po_output('saved')                      count all results as saved (project file)
%   po_output('notes'), po_output('notes', c)   read or replace the run record
%   po_output('log', text)                  line for the run record (run_info.txt)
%   Tables are tab-delimited text with one line of column names; NA marks missing
%   numbers.  Pictures are PNG files with 300 dots per inch, see PO_CANVAS.
    persistent R notes width
    if isempty(R)
        R = struct('Key',{}, 'Text',{}, 'File',{}, 'Fcn',{}, 'Saved',{}, 'Quiet',{}, 'Info',{});
    end
    if isempty(notes)
        notes = {};
    end
    f = '';
    switch action
        case 'put'
            k = find(strcmp({R.Key}, varargin{1}), 1);
            if isempty(k)
                k = numel(R)+1;
            end
            info = [];
            if numel(varargin) > 5
                info = varargin{6};
            end
            R(k) = struct('Key',varargin{1}, 'Text',varargin{2}, 'File',varargin{3}, 'Fcn', ...
                varargin{4}, 'Saved',false, 'Quiet',numel(varargin) > 4 && varargin{5}, 'Info',info);
        case 'forget'
            R(among({R.Key}, varargin{1})) = [];
        case 'width'
            if ~isempty(varargin)
                width = varargin{1};
                if ~isempty(width) && ~(width > 0)
                    width = [];
                end
            end
            f = width;
        case 'list'
            f = R;
        case 'section'
            f = R(among({R.Key}, sections(varargin{1})));
        case 'unsaved'
            f = sum(~[R.Saved] & ~[R.Quiet]);
        case 'target'
            f = target_(R(strcmp({R.Key}, varargin{1})), varargin{2});
        case 'targets'
            f = targets_(R, varargin{:});
        case 'save'
            d = varargin{2};
            n = {};
            miss = setdiff(varargin{1}, {R.Key});
            if ~isempty(miss)
                error('Not in memory: %s', strjoin(miss, ', '));
            end
            q = find(ismember({R.Key}, varargin{1}));
            t = targets_(R, {R(q).Key}, varargin{3:end});
            if ~exist(d,'dir')
                mkdir(d);
            end
            for i = 1:numel(q)
                k = q(i);
                R(k).Fcn(fullfile(d, t{i}));
                missing_(d, R(k), t{i});
                R(k).Saved = true;
                n{end+1} = t{i};
            end
            notes{end+1} = stamp(['saved: ' strjoin(n, ', ')]);
            fid = fopen(fullfile(d,'run_info.txt'), 'w', 'n', 'UTF-8');
            fprintf(fid, 'Time\tStep\tDetails\n');
            fprintf(fid, '%s\n', notes{:});
            fclose(fid);
            f = n;
        case 'saved'
            for k = 1:numel(R)
                R(k).Saved = true;
            end
        case 'notes'
            if ~isempty(varargin)
                notes = reshape(varargin{1},1,[]);
            end
            f = notes;
        case 'log'
            notes{end+1} = stamp(varargin{1});
    end
end

function t = target_(r, name)
    % File name of a result; what is typed as the ending is replaced.
    [q, b, e] = fileparts(r.File);  %#ok<ASGLU>
    t = strtrim(name);
    net = strncmp(r.Key,'network:',8);
    if isempty(t)
        t = r.File;
        return;
    end
    if net
        t = regexprep(t, '^single_pathways/', '');
    end
    if ~isempty(regexp(t, '[<>:"/\\|?*\x01-\x1f]', 'once')) || isempty(regexprep(t, '[. ]', ''))
        error('po:input', '"%s" cannot be used as a file name.', t);
    end
    t = regexprep(t, '\.(txt|tsv|csv|xls|xlsx|png|jpe?g|tiff?|pdf|svg)$', '', 'ignorecase');
    t = regexprep(t, '[. ]+$', '');
    if isempty(t)
        error('po:input', 'Enter a file name.');
    end
    if net
        t = ['single_pathways/' t];
    else
        t = [t e];
    end
end

function t = targets_(R, keys, names)
    if nargin < 3
        names = cell(0,2);
    end
    t = cell(1,numel(keys));
    for i = 1:numel(keys)
        n = '';
        k = find(strcmp(names(:,1), keys{i}), 1);
        if ~isempty(k)
            n = names{k,2};
        end
        t{i} = target_(R(strcmp({R.Key}, keys{i})), n);
    end
    [u, k] = unique(lower(t), 'first');  %#ok<ASGLU>
    k = setdiff(1:numel(t), k);
    if ~isempty(k)
        error('po:input', 'The file name %s is used twice. Enter different names.', t{k(1)});
    end
end

function missing_(d, r, file)
    % Missing numbers are written as NA in every table of this result.
    if strcmp(r.Key,'batch_summary')
        return;
    end
    if strncmp(r.Key,'network:',8)
        d = fullfile(d, file);
        L = dir(fullfile(d, '*.txt'));
        L = {L.name};
    else
        [q, b] = fileparts(file);  %#ok<ASGLU>
        L = strcat(b, {'','_samples','_values','_components','_metadata','_sources'}, '.txt');
        L = L(cellfun(@(x) exist(fullfile(d,x),'file') == 2, L));
    end
    for i = 1:numel(L)
        f = fullfile(d, L{i});
        t = po_readbytes(f);
        u = regexprep(t, '(?<=\t)-?(nan|NaN)(?=[\t\n])', 'NA');
        if ~strcmp(t, u)
            h = fopen(f, 'w');
            fwrite(h, uint8(u), 'uint8');
            fclose(h);
        end
    end
end

function t = po_readbytes(f)
    h = fopen(f, 'r');
    t = fread(h, Inf, 'uint8=>char')';
    fclose(h);
end

function k = among(keys, p)
    if ischar(p)
        p = {p};
    end
    k = false(size(keys));
    for i = 1:numel(p)
        if p{i}(end) == '*'
            k = k | strncmp(keys, p{i}, numel(p{i})-1);
        else
            k = k | strcmp(keys, p{i});
        end
    end
end

function p = sections(name)
    % What each section of the window can save.
    S = {'files',{'gene_annotation'}; 'databases', ...
        {'pathway_annotation','pathway_check'}; 'samples',{'samples'}; 'batch', ...
        {'batch_*'}; 'normalize', ...
        {'counts_norm','gene_filter','expression_genes','logcpm','libraries','norm_*'}; 'qc', ...
        {'qc_*','heatmap_samples'}; 'updown',{'expression','udp','udp_plot','fits'}; 'gene', ...
        {'gene:*'}; 'gene_heatmap',{'heatmap_genes'}; 'deg', ...
        {'deg','volcano_deg','scatter_deg','trend_deg','heatmap_deg'}; 'gsea',{'gsea','dotplot_*'}; 'scores', ...
        {'activity','consistency','coverage','calculation','examples', ...
        'interaction_*','scores_plot'}; 'network', ...
        {'network:*'}; 'pathway_heatmap',{'heatmap_pathways'}; 'pathway_tests', ...
        {'activity_result','consistency_result','state_counts','top_pathways_*'}};
    p = S{strcmp(S(:,1), name), 2};
end

function t = stamp(x)
    try
        t = char(datetime('now', 'Format','yyyy-MM-dd HH:mm:ss'));
    catch
        t = datestr(now, 'yyyy-mm-dd HH:MM:SS');
    end  %#ok<TNOW1,DATST>
    k = regexp(x, '[:;]\s', 'once');
    a = x;
    b = '';
    if ~isempty(k)
        a = x(1:k-1);
        b = strtrim(x(k+1:end));
    end
    t = sprintf('%s\t%s\t%s', t, a, b);
end
