function h = plot_ecdf_compare(samples, labels)
%PLOT_ECDF_COMPARE Plot empirical cumulative distribution functions.
%
%   Input:
%   samples cell arrays (1 x K or K x 1) of samples, or matrices (N x K)
%   labels  cellstr or string array (1 x K or K x 1) with method labels
%
%   Output:
%   h       graphics handles for plotted curves (optional)
arguments
    samples
    labels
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

% Normalize labels into a column cellstr
labels_cell = cellstr(string(labels(:)));

% Using different line styles
line_styles = {'-', '--', ':', '-.'};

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

    hi = stairs(x_ecdf, f, ...
        'LineStyle', ls, ...
        'LineWidth', 1.8, ...
        'DisplayName', labels_cell{i});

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

if ~isempty(leg_entries)
    legend(h, leg_entries, 'Location', 'southeast');
end
end