function h = plot_ecdf_compare(samples, labels, line_styles, colors, show_legend)
%PLOT_ECDF_COMPARE Plot empirical cumulative distribution functions.
%
%   Input:
%   samples cell arrays (1 x K or K x 1) of samples, or matrices (N x K)
%   labels  cellstr or string array (1 x K or K x 1) with method labels
%   line_styles  optional cell array of line styles
%   colors       optional K x 3 RGB colors
%   show_legend  whether to add a legend (default true)
%
%   Output:
%   h       graphics handles for plotted curves (optional)
arguments
    samples
    labels
    line_styles cell = {}
    colors double = []
    show_legend (1,1) logical = true
end

if isempty(line_styles)
    line_styles = {'-', '--', ':', '-.'};
end

% Normalize samples in a column cell array
if isnumeric(samples)
    K = size(samples, 2);
    samples_cell = cell(K, 1);
    for i = 1:K
        samples_cell{i} = samples(:, i);
    end
elseif iscell(samples)
    samples_cell = samples(:);
    K = numel(samples_cell);
end
if ~isempty(colors) && ~isequal(size(colors), [K, 3])
    error('plot_ecdf_compare:InvalidColors', 'Provide one RGB color per sample.');
end

% Normalize labels into a column cellstr
labels_cell = cellstr(string(labels(:)));

% to use multiple lines in a plot
was_hold = ishold;
hold on;

h = gobjects(0); % graphical objects vector
leg_entries = {}; % text labels vector

for i = 1:K
    x = samples_cell{i};
    x = x(:); % transform it in a column vector
    x_val = x(isfinite(x)); % excluding NaN values

    if isempty(x_val)
        warning('plot_ecdf_compare:EmptySample', ...
            'The sample "%s" does not contain finite value, skipping it.', ...
            labels_cell{i});
        continue;
    end

    [f, x_ecdf] = ecdf(x_val);
    ls = line_styles{mod(i - 1, numel(line_styles)) + 1}; % getting a line style

    line_args = { ...
        'LineStyle', ls, ...
        'LineWidth', 1.8, ...
        'DisplayName', labels_cell{i}};
    if ~isempty(colors)
        line_args = [line_args, {'Color', colors(i, :)}];
    end
    hi = stairs(x_ecdf, f, line_args{:});

    h(end+1, 1) = hi;
    leg_entries{end+1, 1} = labels_cell{i};
end

if ~was_hold
    hold off;
end

ylim([0, 1]);
ylabel('ECDF');
grid on;
box on;

if show_legend && ~isempty(leg_entries)
    legend(h, leg_entries, 'Location', 'southeast');
end
end