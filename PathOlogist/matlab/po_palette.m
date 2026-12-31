function c = po_palette(k)
%PO_PALETTE  Colors of the classes (not blue or red, which mean low and high).
    T = [.13 .53 .2; .87 .67 .2; .67 .2 .47; .47 .47 .47; .27 .73 .6; .55 .34 .29; .73 .73 .73];
    c = T(mod(k(:)-1,7)+1,:);
end
