function h = plot_timing(T, labels, x, ci, line_specs, colors, show_legend)
%PLOT_TIMING Plot simulator execution times on log-log scale.
%
%   Input:
%   T       (P x K) matrix of execution times in seconds (P scales, K methods)
%   labels  cellstr or string array (1 x K or K x 1) with method labels
%   x       (P x 1) optional vector of scale values (e.g. Omega); default 1:P
%   ci      optional (P x K) matrix of confidence interval half-widths
%   line_specs optional cell array of one line specification per method
%   colors  optional (K x 3) matrix of RGB colors
%   show_legend whether to add a legend (default true)
%
%   Output:
%   h       graphics handles for the plotted curves (optional)
arguments
    T (:,:) double
    labels
    x (:,1) double = []
    ci double = []
    line_specs cell = {}
    colors double = []
    show_legend (1,1) logical = true
end

[P, K] = size(T);
if ~isempty(ci) && ~isequal(size(ci), size(T))
    error('plot_timing:InvalidCI', 'Confidence intervals must have the same size as T.');
end
if any(ci(isfinite(ci)) < 0)
    error('plot_timing:InvalidCI', 'Confidence interval half-widths must be nonnegative.');
end
if ~isempty(line_specs) && numel(line_specs) ~= K
    error('plot_timing:InvalidLineSpecs', 'Provide one line specification per series.');
end
if ~isempty(colors) && ~isequal(size(colors), [K, 3])
    error('plot_timing:InvalidColors', 'Provide one RGB color per series.');
end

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
    if ~isempty(ci)
        valid = valid & isfinite(ci(:, i)) & (ci(:, i) >= 0);
    end

    if ~any(valid)
        warning('plot_timing:EmptySeries', ...
            'The series "%s" doesn'' contain positive finite times and will be skipped.', ...
            labels_cell{i});
        continue;
    end

    if isempty(line_specs)
        line_args = { ...
            'LineStyle', line_styles{mod(i - 1, numel(line_styles)) + 1}, ...
            'Marker', markers{mod(i - 1, numel(markers)) + 1}};
    else
        line_args = {line_specs{i}};
    end
    if ~isempty(colors)
        line_args = [line_args, {'Color', colors(i, :)}];
    end
    plot_args = [line_args, { ...
        'LineWidth', 1.8, ...
        'MarkerSize', 6, ...
        'DisplayName', labels_cell{i}}];
    if isempty(ci)
        hi = loglog(x(valid), y(valid), plot_args{:});
    else
        hi = errorbar(x(valid), y(valid), ci(valid, i), plot_args{:});
    end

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

if show_legend && ~isempty(leg_entries)
    legend(h, leg_entries, 'Location', 'northwest');
end
end