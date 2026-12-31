function po_setseed(seed)
%PO_SETSEED  Set the random seed: at start-up and before every calculation.
    rng(seed, 'twister');
end
