function t = po_readtext(file, n)
%PO_READTEXT  Whole text file (UTF-8, with or without BOM; .gz is unpacked first).
%   n: only the first n bytes.
    gz = numel(file) > 3 && strcmpi(file(end-2:end), '.gz');
    src = file;
    % only the copy is unpacked
    if gz
        d = tempname();
        mkdir(d);
        z = fullfile(d,'x.gz');
        src = fullfile(d,'x');
        copyfile(file, z);
        gunzip(z, d);
    end
    fid = fopen(src, 'r');
    if fid < 0
        error('Cannot open file: %s', file);
    end
    if nargin < 2
        n = Inf;
    end
    b = fread(fid, n, 'uint8=>uint8')';
    fclose(fid);
    if gz
        delete(src);
        if exist(z,'file')
            delete(z);
        end
        rmdir(d);
    end
    b(b == 13) = [];
    if numel(b) >= 3 && all(b(1:3) == [239 187 191])
        b = b(4:end);
    end
    t = native2unicode(b, 'UTF-8');
end
