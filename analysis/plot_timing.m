function h = plot_timing(T, labels, x)
%PLOT_TIMING Plot simulator execution times on log-log scale.
%
%   Input:
%   T       (P x K) matrix of execution times in seconds (P scales, K methods)
%   labels  cellstr or string array (1 x K or K x 1) with method labels
%   x       (P x 1) optional vector of scale values (e.g. Omega); default 1:P
%
%   Output:
%   h       graphics handles for the plotted curves (optional)
arguments
    T (:,:) double
    labels
    x (:,1) double = []
end

[P, K] = size(T);

% Normalize labels into a column cellstr
labels_cell = cellstr(string(labels(:)));

% x axis is optional
if isempty(x)
    x = (1:P)';
end

line_styles = {'-', '--', ':', '-.'};
markers     = {'o', 's', '^', 'd', 'v', '>'};

was_hold = ishold;
hold on;

% initialize vectors
h = gobjects(0);
leg_entries = {};

for i = 1:K
    y = T(:, i);
    valid = isfinite(y) & (y > 0) & isfinite(x) & (x > 0);

    if ~any(valid)
        warning('plot_timing:EmptySeries', ...
            'The series "%s" doesn'' contain positive finite times and will be skipped.', ...
            labels_cell{i});
        continue;
    end

    % getting like style & marker
    ls = line_styles{mod(i - 1, numel(line_styles)) + 1};
    mk = markers{mod(i - 1, numel(markers)) + 1};

    hi = loglog(x(valid), y(valid), ...
        'LineStyle', ls, ...
        'Marker', mk, ...
        'LineWidth', 1.8, ...
        'MarkerSize', 6, ...
        'DisplayName', labels_cell{i});

    h(end+1, 1) = hi;
    leg_entries{end+1, 1} = labels_cell{i};
end

if ~was_hold
    hold off;
end

set(gca, 'XScale', 'log', 'YScale', 'log');
ylabel('Time (s)');
grid on;
box on;

if ~isempty(leg_entries)
    legend(h, leg_entries, 'Location', 'northwest');
end
end