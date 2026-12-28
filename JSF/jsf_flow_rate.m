function dVF_dt = jsf_flow_rate(eta, lam_F, is_flowing, is_jump_rxn)
% jsf_flow_rate Computes the continuous time derivative of flowing compartments.
%
%   evaluates the deterministic drift rate of the flowing compartments (V_F)
%   driven exclusively by the flow reactions (R_F = ~is_jump_rxn):
%       dV_F/dt = eta_FF * lambda_F.'
%
%   This rate is used for the forward Euler update of V_F, linear threshold
%   crossing checks (jsf_switch_time), and the clock drift term (jsf_clock_beta).
%
%   Inputs:
%       eta         - [n x m] Stoichiometry matrix (compartments x reactions).
%       lam_F       - [1 x n_RF] Row vector of propensities for flow reactions.
%       is_flowing  - [n x 1] Logical mask for continuous compartments (V_F).
%       is_jump_rxn - [1 x m] Logical mask for active jump reactions (R_J).
%
%   Output:
%       dVF_dt      - [n_VF x 1] Column vector of time derivatives for V_F.
%                     Returns zeros(n_VF, 1) if there are no flow reactions,
%                     or zeros(0, 1) if there are no flowing compartments.

    n_VF = sum(is_flowing);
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
end