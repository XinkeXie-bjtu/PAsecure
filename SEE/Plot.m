function summary = Plot(detail)
%PLOT Compare SEE results across placement and search methods.
% Plot(true) shows the orthogonal ES-0.4 case only.
if nargin < 1
    detail = false;
end
folder = fullfile(fileparts(mfilename('fullpath')), 'data', 'out');
axisTitle = 'Secure energy efficiency (bit/J/Hz)';
if detail
    labels = {'SEE2'};
    fields = strcat(labels, '_set');
    layouts = repmat({'orthogonal'}, size(labels));
    methods = repmat({'ES-0.4'}, size(labels));
else
    layouts = {'parallel', 'parallel', 'orthogonal', 'orthogonal'};
    methods = {'PSO', 'ES-0.4', 'PSO', 'ES-0.4'};
    labels = {'Parallel, FeaPSO', 'Parallel, ES-0.4', ...
        'Orthogonal, FeaPSO', 'Orthogonal, ES-0.4'};
    fields = repmat({'SEE2_set'}, 1, 4);
end

styles = {'-', '--', ':', '-.'};
figure('Color', 'white');
ax = axes();
hold(ax, 'on');
values = zeros(numel(fields), 4);
for i = 1:numel(fields)
    file = fullfile(folder, layouts{i}, [methods{i}, '.mat']);
    data = load(file, fields{i});
    samples = data.(fields{i});
    valid = sort(samples(isfinite(samples)));
    n = numel(valid);
    assert(n > 0, 'No finite samples in %s.', file);
    values(i, :) = [n, numel(samples)-n, mean(valid), std(valid)];
    % Group ties, then plot a right-continuous empirical CDF.
    [x, last] = unique(valid(:), 'last');
    stairs(ax, [x(1); x], [0; last/n], styles{mod(i-1, 4)+1}, ...
        'LineWidth', 2, 'DisplayName', labels{i});
end
grid(ax, 'on');
box(ax, 'on');
xlabel(ax, axisTitle);
ylabel(ax, 'Empirical CDF');
title(ax, 'Archived results');
legend(ax, 'Location', 'best');
summary = array2table(values, 'RowNames', labels, ...
    'VariableNames', {'Finite', 'Excluded', 'Mean', 'SampleStd'});
disp(summary);
end
