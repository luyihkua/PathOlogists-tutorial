function po_finish(p, file)
%PO_FINISH  Write the picture of PO_CANVAS as a PNG file with 300 dots per inch, if it
%   was opened for one; otherwise fit fonts and lines to the size of the panel.
    if isempty(file)
        po_fitfonts(p);
        return;
    end
    print(p, file, '-dpng', sprintf('-r%d', getappdata(p,'Dots')));
    close(p);
    resolution(file, 300);
end

function resolution(file, dpi)
    % Store the resolution in the PNG file (chunk pHYs, dots per meter).
    f = fopen(file, 'r');
    b = fread(f, Inf, 'uint8=>uint8')';
    fclose(f);
    n = @(k) double(b(k:k+3))*[16777216; 65536; 256; 1];
    at = 9;
    new = b(1:8);
    while at < numel(b)
        l = n(at);
        t = char(b(at+4:at+7));
        if ~strcmp(t, 'pHYs')
            new = [new b(at:at+l+11)];  %#ok<AGROW>
        end
        if strcmp(t, 'IHDR')
            v = round(dpi/.0254);
            q = uint8([mod(floor(v./[16777216 65536 256 1]), 256)]);
            c = [uint8('pHYs') q q uint8(1)];
            new = [new uint8([0 0 0 9]) c crc(c)];  %#ok<AGROW>
        end  %#ok<NBRAK>
        at = at+l+12;
    end
    f = fopen(file, 'w');
    fwrite(f, new, 'uint8');
    fclose(f);
end

function r = crc(b)
    % CRC-32 as four bytes.
    c = uint32(4294967295);
    for i = 1:numel(b)
        c = bitxor(c, uint32(b(i)));
        for k = 1:8
            if bitand(c, uint32(1))
                c = bitxor(bitshift(c,-1), uint32(3988292384));
            else
                c = bitshift(c,-1);
            end
        end
    end
    c = double(bitxor(c, uint32(4294967295)));
    r = uint8(mod(floor(c./[16777216 65536 256 1]), 256));
end
