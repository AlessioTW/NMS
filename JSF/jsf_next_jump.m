function [dtau_jump, r_star] = jsf_next_jump(J, lam_J, beta, dt, is_jump_rxn)
% jsf_next_jump Finds the earliest jump firing time and corresponding reaction.
%
%   projects the active jump clocks forward over step dt using the
%   second-order approximation:
%       J_prov = J_active - (lam_J * dt + 0.5 * beta * dt^2)
%
%   For any reaction whose provisional clock reaches or drops below zero
%   (J_prov <= 0), it solves for the exact crossing time tau_k:
%       - Linear case (|beta_k| < 1e-12): tau_k = J_k / lam_k (if lam_k > 0)
%       - Quadratic case (stable form):   tau_k = 2*J_k / (lam_k + sqrt(lam_k^2 + 2*beta_k*J_k))
%
%   Inputs:
%       J           - [1 x m] Row vector of remaining jump clocks.
%       lam_J       - [1 x n_RJ] Propensities (alpha) for active jump reactions.
%       beta        - [1 x n_RJ] Quadratic drift coefficients for active jump reactions.
%       dt          - Scalar candidate time step.
%       is_jump_rxn - [1 x m] Logical mask for active jump reactions (R_J).
%
%   Outputs:
%       dtau_jump   - Scalar time until the earliest jump fires (inf if none fire).
%       r_star      - Reaction index (1..m) of the earliest firing jump (0 if none).

    n_RJ = sum(is_jump_rxn);
    dtau_jump = inf;
    r_star = 0;

    if n_RJ == 0
        return;
    end

    J_active = J(is_jump_rxn);
    J_prov = J_active - (lam_J .* dt + 0.5 * beta .* (dt^2));

    if any(J_prov <= 0)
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
end