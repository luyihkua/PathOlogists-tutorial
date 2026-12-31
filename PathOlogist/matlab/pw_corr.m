function D = pw_corr(gi50, data, pws)
%PW_CORR  Rank pathways by correlation of a response with score changes.
%   gi50: 1 x n response.  data: cell array of matrices, pathways x 3n, with
%   three blocks of n samples (baseline, time 1, time 2).  pws: pathway names.
%   D{i,j}: {pathway, rho, p, change per sample}, sorted by p, for contrast j.
%   (The original file was a loose script that relied on workspace variables.)
    n = numel(gi50);
    D = cell(numel(data), 2);
    for i = 1:numel(data)
        base = data{i}(:,1:n);
        for j = 1:2
            L = data{i}(:, j*n+1:(j+1)*n) - base;
            [r, p] = corr(gi50(:), L');
            [p, k] = sort(p, 'ascend');
            D{i,j} = [pws(k) num2cell([r(k)' p' L(k,:)])];
        end
    end
end
