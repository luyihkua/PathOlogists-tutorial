function v = po_attr(a, name)
%PO_ATTR  Value of one attribute in the attribute text of PO_XML ('' if absent).
    v = regexp(a, ['(?:^|\s)' name '\s*=\s*(?:"([^"]*)"|''([^'']*)'')'], 'tokens', 'once');
    if isempty(v)
        v = '';
    else
        v = po_plain([v{:}]);
    end
end
