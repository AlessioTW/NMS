%EXP07_LARGE_NETWORK Time and accuracy when the number of reactions grows.
%
%   Network of n species where every species turns into every other one, S_i -> S_j at rate
%   S_i: n*(n - 1) reactions, n = 5, 10, 20, 40 (from 20 to 1560 reactions). All the species
%   start from the same x0, 20 or 2000, up to T = 1.
%   At T = 1 the molecules are already spread at random over the species: each S_i is
%   binomial with mean x0 and variance x0*(1 - 1/n), this gives the exact sd.
%   Measures for each method, 60 runs:
%     cpu    mean time of a run
%     sd     standard deviation at the end divided by the exact one
%     work   propensities to compute for each event. SSA: all of them. RSSA: one for each
%            candidate, plus the two bounds of all the reactions when a species leaves its
%            interval
%   JSF with Omega = 1e3, HRSSA with  the euler solver, tau = dt = 0.01.
%   Saves results/exp07.mat and results/exp07.png

setup_paths();

% settings
sizes = [5 10 20 40];
x0s = [20 2000];
nrun = 60;

% label, simulator, colour and line
meths = {
    'SSA',       @ssa_direct,     [0 0 0],          '-o'
    'RSSA',      @rssa_simulate,  [0.5 0.5 0.5],    '--s'
    'tau-leap',  @tau_leap,       [0.85 0.45 0.10], '-o'
    'JSF',       @jsf_simulate,   [0.10 0.35 0.75], '-o'
    'HRSSA',     @hrssa_simulate, [0.15 0.60 0.30], '-o'
    };

nm = size(meths, 1);
ns = numel(sizes);
cpu = nan(nm, ns, 2);
sd = nan(nm, ns, 2);
work = nan(2, ns, 2);       % only SSA and RSSA
for a = 1:2
    for i = 1:ns
        n = sizes(i);
        m = n * (n - 1);
        model = network(n, x0s(a));
        fprintf('\n%d species, %d reactions, x0 = %d\n', n, m, x0s(a));
        for j = 1:nm
            o = hrssa_default_opts(model);
            o.tout = [0 1];
            o.ode = 'euler';
            o.tau = 0.01;
            o.Omega = 1e3;
            S = run_ensemble(meths{j, 2}, model, o, nrun, 1 + 1e5 * j, @(tr, in) struct( ...
                             'x', in.x_end, 'cpu', in.cpu, 'n_events', in.n_events, ...
                             'n_reject', in.n_reject, 'n_switch', in.n_switch));
            X = [S.x];   % species on the rows, runs on the columns
            cpu(j, i, a) = mean([S.cpu]);
            % (we put together all the species and all the runs)
            sd(j, i, a) = sqrt(mean((X(:) - x0s(a)).^2) / (x0s(a) * (1 - 1 / n)));
            if j == 1
                work(j, i, a) = m;
            elseif j == 2
                work(j, i, a) = (sum([S.n_events]) + sum([S.n_reject]) + 2 * m * sum([S.n_switch])) ...
                                / sum([S.n_events]);
            end
            fprintf('%-10s %9.4f s   sd / exact %.3f\n', meths{j, 1}, cpu(j, i, a), sd(j, i, a));
        end
        fprintf('propensities per event: SSA %.0f, RSSA %.1f\n', work(1, i, a), work(2, i, a));
    end
end

% save the results
labels = meths(:, 1);
save('results/exp07.mat', 'sizes', 'x0s', 'labels', 'cpu', 'sd', 'work', 'nrun');

% figure: one row for each x0, one panel per measure
m = sizes .* (sizes - 1);
figure('Position', [50 50 1400 750]);
tiledlayout(2, 3, 'TileSpacing', 'loose');
for a = 1:2
    nexttile;
    for j = 1:nm
        loglog(m, cpu(j, :, a), meths{j, 4}, 'Color', meths{j, 3}, 'LineWidth', 1.2, ...
               'DisplayName', labels{j});
        hold on
    end
    hold off
    xlabel('reactions');
    ylabel('mean time per run (s)');
    title(sprintf('x_0 = %d', x0s(a)), 'FontWeight', 'normal');
    grid on
    if a == 2
        lg = legend('Orientation', 'horizontal');
        lg.Layout.Tile = 'south';
    end

    nexttile;
    for j = 1:2
        loglog(m, work(j, :, a), meths{j, 4}, 'Color', meths{j, 3}, 'LineWidth', 1.2);
        hold on
    end
    hold off
    xlabel('reactions');
    ylabel('propensities per event');
    grid on

    nexttile;
    hold on
    for j = 1:nm
        plot(m, sd(j, :, a), meths{j, 4}, 'Color', meths{j, 3}, 'LineWidth', 1.2);
    end
    yline(1, 'k:');
    hold off
    set(gca, 'XScale', 'log');
    xlabel('reactions');
    ylabel('sd at the end / exact sd');
    ylim([-0.05 1.3]);
    grid on
end
exportgraphics(gcf, 'results/exp07.png');


function model = network(n, x0)
% S_i -> S_j for every i ~= j, rate S_i
[dst, src] = find(~eye(n));          % one reaction for each pair, src(r) -> dst(r)
m = numel(src);
eta_minus = full(sparse(src, 1:m, 1, n, m));
eta_plus  = full(sparse(dst, 1:m, 1, n, m));
J = eta_minus';                      % the rate of r is linear in S_src(r)
model = make_model('network', compose('S%d', 1:n), eta_minus, eta_plus, ...
                   @(t, V, p) V(src), @(t, V, p) J, struct(), x0 * ones(n, 1), [0 1]);
end
