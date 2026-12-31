function po_viewresult(R, r, name, target)
%PO_VIEWRESULT  The row at rank r of a test (PO_TESTS): groups, correlation, or survival
%   with Kaplan-Meier curves.
    if nargin < 4
        target = '';
    end
    [p, f] = po_canvas(target, name, [1000 500]);
    i = R.Order(r);
    c = {[.13 .4 .67], [.75 .22 .17]};
    m = struct('act','activity', 'con','consistency');
    lab = 'score';
    n = R.Names{r};
    if numel(n) > 4 && n(4) == ':' && isfield(m, n(1:3))
        lab = m.(n(1:3));
    end
    t = sprintf('p = %.3g', R.Values(r,1));
    pos = [.08 .14 .88 .70];
    switch R.Test
        case 'binary'
            a = po_axes(p, pos);
            y = R.Data(i,:);
            h = [0 0];
            for g = 1:2
                k = find(R.Group == g);
                h(g) = plot(a, k, y(k), 'o', 'Color',c{g}, 'MarkerFaceColor',c{g}, 'MarkerSize',5);
                plot(a, k([1 end]), mean(y(k))*[1 1], 'Color',c{g}, 'LineWidth',1.5);
            end
            if isfield(R,'States') && R.States.Ok(i)
                s = R.States;
                plot(a, [.5 numel(y)+.5], s.Cutoff(i)*[1 1], '--', 'Color',[.47 .47 .47]);
                w = {'consistent','active'};
                t = sprintf('%s; %s: %d of %d against %d of %d samples, contingency p = %.3g', t, ...
                    w{1+strncmp(n,'act:',4)}, s.On1(i), sum(R.Group == 1), s.On2(i), ...
                    sum(R.Group == 2), s.P(i));
            end
            legend(h, R.GroupNames, 'Location','best', 'Interpreter','none');
            xlabel(a, 'samples');
            ylabel(a, lab);
        case 'correlation'
            a = po_axes(p, pos);
            y = R.Data(i,:);
            v = R.Value(:);
            plot(a, v, y, 'o', 'Color',c{1}, 'MarkerFaceColor',c{1}, 'MarkerSize',5);
            if all(isfinite(y)) && max(v) > min(v)
                b = polyfit(v, y(:), 1);
                x = [min(v) max(v)];
                plot(a, x, polyval(b,x), 'Color',c{2}, 'LineWidth',1.5);
            end
            xlabel(a, 'sample value');
            ylabel(a, lab);
            t = sprintf('%s, rho = %.3f', t, R.Values(r,strcmp(R.Cols,'Rho')));
        case 'survival'
            y = R.Data(i,:);
            g = R.Group{i};
            if isempty(g)
                po_label(p, .5, .5, 'No valid split into two groups', 'HorizontalAlignment', ...
                    'center');
            else
                a = po_axes(p, [.08 .14 .39 .70]);
                b = po_axes(p, [.57 .14 .39 .70]);
                l = {'high','low'};
                h = [0 0];
                q = h;
                e = l;
                for k = 1:2
                    w = find(g == k);
                    h(k) = plot(a, w, y(w), 'o', 'Color',c{3-k}, 'MarkerFaceColor',c{3-k}, ...
                        'MarkerSize',5);
                    e{k} = sprintf('%s (n=%d)', l{k}, numel(w));
                    [T, V, ct, cs] = po_kmcurve(R.Time(w), R.Censor(w));
                    q(k) = stairs(b, T, V, 'Color',c{3-k}, 'LineWidth',1.8);
                    plot(b, ct, cs, '+', 'Color',c{3-k});
                end
                legend(h, e, 'Location','best');
                legend(q, l);
                xlabel(a, 'samples');
                ylabel(a, lab);
                set(b, 'YLim',[0 1.05]);
                xlabel(b, 'Time');
                ylabel(b, 'Estimated survival');
                title(b, 'Kaplan-Meier (+ = censored)');
                t = sprintf('%s, hazard ratio per SD = %.2f', t, R.Values(r,strcmp(R.Cols,'HR_per_SD')));
            end
    end
    po_label(p, .5, .95, {name; t}, 'HorizontalAlignment','center', 'FontSize',10);
    po_finish(p, f);
end
