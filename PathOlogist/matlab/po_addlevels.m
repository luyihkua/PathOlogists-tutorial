function A = po_addlevels(PwData, pwnum, levels)
%PO_ADDLEVELS  Database rows of a pathway; levels = 2 adds "pathway friends":
%   every interaction, from any pathway, sharing a molecule (addpw_levels).
    k = find(PwData.PwNum == pwnum);
    A = PwData.DB(k,:);
    mol = PwData.MolNum(k);
    for L = 2:levels
        new = setdiff(unique(PwData.DB(ismember(PwData.MolNum, unique(mol)),11)), unique(A(:,11)));
        r = find(ismember(PwData.DB(:,11), new));
        [q, o] = sort(PwData.DB(r,11));  %#ok<ASGLU>
        r = r(o);
        A = [A; PwData.DB(r,:)];  %#ok<AGROW>
        mol = [mol; PwData.MolNum(r)];  %#ok<AGROW>
    end
end
