function t = po_plain(t)
%PO_PLAIN  XML text: character codes replaced, spaces reduced to one.
    if any(t == '&')
        c = regexp(t, '&#(x?)([0-9A-Fa-f]+);', 'tokens');
        for k = 1:numel(c)
            q = c{k};
            if numel(q) < 2
                q = [{''} q];
            end
            if isempty(q{1})
                v = str2double(q{2});
            else
                v = hex2dec(q{2});
            end
            t = strrep(t, ['&#' q{1} q{2} ';'], code(v));
        end
        e = {'&lt;','<'; '&gt;','>'; '&quot;','"'; '&apos;',''''; '&amp;','&'};
        for k = 1:size(e,1)
            t = strrep(t, e{k,1}, e{k,2});
        end
    end
    t = strtrim(regexprep(t, '\s+', ' '));
end

function c = code(v)
    % Character of a code point; written through UTF-8 bytes, as in the files.
    if v < 128
        b = v;
    elseif v < 2048
        b = [192+floor(v/64) 128+mod(v,64)];
    elseif v < 65536
        b = [224+floor(v/4096) 128+mod(floor(v/64),64) 128+mod(v,64)];
    else
        b = [240+floor(v/262144) 128+mod(floor(v/4096),64) 128+mod(floor(v/64),64) 128+mod(v,64)];
    end
    c = native2unicode(uint8(b), 'UTF-8');
end
