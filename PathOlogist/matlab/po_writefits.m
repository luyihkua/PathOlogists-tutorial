function po_writefits(file, S)
%PO_WRITEFITS  UDP_model_fits.txt: call and gamma parameters of every gene (S: PO_SESSION).
    st = po_status();
    two = {'2','1','1','0','0','0','1'};
    T = S.Fits;
    X = S.X;
    z = X == 0;
    n = sum(~z,2);
    m = sum(X,2)./n - S.Norm.Offset;
    fid = fopen(file, 'w', 'n', 'UTF-8');
    o = S.Norm.Offset;
    A = S.Annot;
    A(cellfun('isempty', A)) = {'NA'};
    h = po_genehead();
    fprintf(fid, '%s\t', h{:});
    fprintf(fid, 'Gammas\tCall\tState_one_gamma\tZero_samples\tMean_log2CPM_nonzero\tBIC_one\tBIC_two\tAIC_one\tAIC_two\tOverlap\tShape_one\tScale_one\tShape_down\tScale_down\tWeight_down\tShape_up\tScale_up\tWeight_up\tMean_down_log2CPM\tMean_up_log2CPM\n');
    for i = 1:numel(S.Rows)
        a = T.Shape(i,:);
        b = T.Scale(i,:);
        w = T.Weight(i,:);
        k = T.Status(i)+1;
        one = 'NA';
        if any(k == [2 3 4 7])
            one = 'down';
            if S.Up(i)
                one = 'up';
            end
        end
        fprintf(fid, '%s\t', A{i,:});
        fprintf(fid, '%s\t%s\t%s\t%d', two{k}, st{k}, one, T.Zeros(i));
        fprintf(fid, '\t%.6g', m(i), T.BIC1(i), T.BIC2(i), T.AIC1(i), T.AIC2(i), T.Overlap(i), ...
            T.Shape1(i), T.Scale1(i), a(1), b(1), w(1), a(2), b(2), w(2), a(1)*b(1)-o, a(2)*b(2)-o);
        fprintf(fid, '\n');
    end
    fclose(fid);
end
