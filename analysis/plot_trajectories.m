function h = plot_trajectories(trajs, model, opts)
%PLOT_TRAJECTORIES Plot quantile bands of an ensemble of trajectories.
arguments
    trajs
    model (1,1) struct
    opts (1,1) struct
end

ntraj = numel(trajs);
n = numel(model.species);
K = numel(trajs(1).t);
X = zeros(n, K, ntraj);
for i = 1:ntraj
    X(:,:,i) = trajs(i).X;
end
hold on;
h = gobjects(n,1);
for i = 1:n
    q = squeeze(prctile(X(i,:,:), [10 50 90], 3)).';
    t = trajs(1).t;
    fill([t fliplr(t)], [q(1,:) fliplr(q(3,:))], 0.8*[1 1 1], ...
        'EdgeColor','none','FaceAlpha',0.35,'HandleVisibility','off');
    h(i) = plot(t, q(2,:), 'LineWidth',1.5,'DisplayName',model.species{i});
end
if isfield(opts,'Omega')
    om = opts.Omega;
    if isscalar(om), om = om*ones(n,1); end
    yline(om(1),'k--','Threshold');
end
xlabel('Time');
ylabel('Population');
legend('Location','best');
hold off;
end
