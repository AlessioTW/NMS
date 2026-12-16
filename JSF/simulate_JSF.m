function [t_hist, V_hist, V_tout] = simulate_JSF(model)
    % Initialize solver options using model's time horizon
    opts = JSF_default_opts(model.tspan);

    % Optional reproducible RNG seed
    if ~isempty(opts.seed)
        rng(opts.seed);
    end
    t_cpu_start = tic;

    % Unpack model & opts
    V0         = model.x0(:);
    eta        = model.eta;
    p          = model.p;
    lambda_fn  = model.lambda;
    dlambda_fn = model.dlambda;

    tout       = opts.tout(:);
    t          = tout(1);
    T_end      = tout(end);
    dt_max     = opts.dt;
    Omega      = opts.Omega;
    max_cpu    = opts.max_cpu;

    [n, m] = size(eta);

    if isscalar(Omega)
        Omega = Omega * ones(n, 1);
    else
        Omega = Omega(:);
    end

    is_flowing = (V0 > Omega);

    V = double(V0);
    V(~is_flowing) = round(V(~is_flowing));

    % Initial classification of jump reactions:
    % R_J = { r_k | exists i s.t. V_i in V_J and (eta_{ik} ~= 0 or dlambda_k/dV_i ~= 0) }
    dlam_init = dlambda_fn(t, V, p); % m x n
    if any(~is_flowing)
        is_jump_rxn = any((eta(~is_flowing, :) ~= 0) | (dlam_init(:, ~is_flowing).' ~= 0), 1);
    else
        is_jump_rxn = false(1, m);
    end

    J = inf(1, m);
    num_jump_rxns = sum(is_jump_rxn);
    if num_jump_rxns > 0
        J(is_jump_rxn) = -log(rand(1, num_jump_rxns));
    end

    init_cap = ceil((T_end - t) / dt_max) + 100;
    t_hist = zeros(init_cap, 1);
    V_hist = zeros(init_cap, n);

    step_idx = 1;
    t_hist(step_idx) = t;
    V_hist(step_idx, :) = V.';

    while t < T_end
        if toc(t_cpu_start) > max_cpu
            warning('simulate_JSF:MaxCPU', 'Stopped early at t = %.4f due to max_cpu limit.', t);
            break;
        end

        dt = min(dt_max, T_end - t);

        % Step 2: Evaluate propensities and derivatives with (t, V, p)
        lam = lambda_fn(t, V, p);
        lam = lam(:).';
        lam_F = lam(~is_jump_rxn);
        lam_J = lam(is_jump_rxn);

        n_VF = sum(is_flowing);
        n_RJ = sum(is_jump_rxn);

        if n_VF > 0
            if ~isempty(lam_F)
                eta_FF = eta(is_flowing, ~is_jump_rxn);
                dVF_dt = eta_FF * lam_F.';
            else
                dVF_dt = zeros(n_VF, 1);
            end
        else
            dVF_dt = zeros(0, 1);
        end

        % Evaluate Jacobian (used for beta and reaction reclassification if needed)
        dlam_full = dlambda_fn(t, V, p); % m x n
        if n_RJ > 0 && n_VF > 0 && any(dVF_dt ~= 0)
            grand_lamb_VF = dlam_full(is_jump_rxn, is_flowing);
            beta = (grand_lamb_VF * dVF_dt).';
        else
            beta = zeros(1, n_RJ);
        end

        % Steps 3 & 4: Provisional jump clocks & earliest jump time
        J_active = J(is_jump_rxn);
        if n_RJ > 0
            J_prov = J_active - (lam_J .* dt + 0.5 * beta .* (dt^2));
        else
            J_prov = zeros(1, 0);
        end

        dtau_jump = inf;
        r_star = 0;

        if n_RJ > 0 && any(J_prov <= 0)
            jump_idx = find(is_jump_rxn);

            for a = 1:n_RJ
                if J_prov(a) <= 0
                    b_k = beta(a);
                    l_k = lam_J(a);
                    J_k = J_active(a);

                    if abs(b_k) < 1e-12
                        if l_k > 0
                            tau_k = J_k / l_k;
                        else
                            tau_k = inf;
                        end
                    else
                        discriminant = l_k^2 + 2 * b_k * J_k;
                        if discriminant >= 0
                            tau_k = (2 * J_k) / (l_k + sqrt(discriminant));
                        else
                            tau_k = inf;
                        end
                    end

                    if tau_k >= 0 && tau_k < dtau_jump
                        dtau_jump = tau_k;
                        r_star = jump_idx(a);
                    end
                end
            end
        end

        % Steps 5 & 6: Provisional flow integration & earliest threshold crossing
        dt_check = min(dt, dtau_jump);
        dtau_switch = inf;
        i_star = 0;

        if n_VF > 0 && any(dVF_dt < 0)
            flow_idx = find(is_flowing);
            VF_curr = V(flow_idx);
            Omega_F = Omega(is_flowing);

            VF_prov = VF_curr + dVF_dt * dt_check;
            crossed = (VF_prov <= Omega_F) & (dVF_dt < 0);

            if any(crossed)
                tau_all = inf(n_VF, 1);
                tau_all(crossed) = (Omega_F(crossed) - VF_curr(crossed)) ./ dVF_dt(crossed);

                [min_tau, local_idx] = min(tau_all);
                if min_tau >= 0 && min_tau < dtau_switch
                    dtau_switch = min_tau;
                    i_star = flow_idx(local_idx);
                end
            end
        end

        [dtau, event_idx] = min([dt, dtau_jump, dtau_switch]);

        % Step 7: Advance state & clocks, apply fired jump
        if n_VF > 0
            V(is_flowing) = V(is_flowing) + dVF_dt * dtau;
        end

        if n_RJ > 0
            J(is_jump_rxn) = J(is_jump_rxn) - (lam_J .* dtau + 0.5 * beta .* (dtau^2));
        end

        if event_idx == 2
            V = V + eta(:, r_star);
            J(r_star) = -log(rand());
        end

        % Step 8: Regime switching (Type 1, Type 2, Type 3) & reaction reclassification
        regime_changed = false;
        if event_idx == 3
            V(i_star) = Omega(i_star);
            is_flowing(i_star) = false;
            regime_changed = true;

        elseif event_idx == 2
            type1_mask = (~is_flowing) & (V > Omega);
            if any(type1_mask)
                is_flowing(type1_mask) = true;
                regime_changed = true;
            end

            type3_mask = is_flowing & (V <= Omega);
            if any(type3_mask)
                v_sub = V(type3_mask);
                v_floor = floor(v_sub);
                frac = v_sub - v_floor;

                V(type3_mask) = v_floor + (rand(size(v_sub)) < frac);
                is_flowing(type3_mask) = false;
                regime_changed = true;
            end
        end

        if regime_changed
            old_is_jump_rxn = is_jump_rxn;
            if any(~is_flowing)
                dlam_post = dlambda_fn(t + dtau, V, p); % Re-evaluate Jacobian at new state
                is_jump_rxn = any((eta(~is_flowing, :) ~= 0) | (dlam_post(:, ~is_flowing).' ~= 0), 1);
            else
                is_jump_rxn = false(1, m);
            end

            newly_jump = (~old_is_jump_rxn) & is_jump_rxn;
            if any(newly_jump)
                J(newly_jump) = -log(rand(1, sum(newly_jump)));
            end

            newly_flow = old_is_jump_rxn & (~is_jump_rxn);
            if any(newly_flow)
                J(newly_flow) = inf;
            end
        end

        % Step 9: Advance simulation time & record trajectory
        t = t + dtau;
        step_idx = step_idx + 1;

        if step_idx > size(t_hist, 1)
            t_hist = [t_hist; zeros(init_cap, 1)];
            V_hist = [V_hist; zeros(init_cap, n)];
        end

        t_hist(step_idx) = t;
        V_hist(step_idx, :) = V.';
    end

    % Trim unused preallocated rows
    t_hist = t_hist(1:step_idx);
    V_hist = V_hist(1:step_idx, :);

    % Extract state at each tout(i) using zero-order hold
    [t_unique, last_idx] = unique(t_hist, 'last');
    V_unique = V_hist(last_idx, :);
    V_tout = interp1(t_unique, V_unique, tout, 'previous', 'extrap');

    if t < T_end
        V_tout(tout > t, :) = nan;
    end
end