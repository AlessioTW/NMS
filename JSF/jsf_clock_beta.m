function beta = jsf_clock_beta(dlam_full, dVF_dt, is_flowing, is_jump_rxn)
% jsf_clock_beta Computes the quadratic drift coefficient (beta) for jump clocks.
%
%   evaluates the directional derivative of the jump reaction propensities
%   with respect to the continuous (flowing) compartments:
%       beta = (d(lambda_J)/d(V_F) * dV_F/dt).'
%
%   This vector is used in the second-order clock update over step dt:
%       J_new = J - (dt / 2) * (2 * alpha + beta * dt)
%   where alpha = lambda_J are the current jump propensities.
%
%   Inputs:
%       dlam_full   - [m x n] Jacobian matrix of propensities (dlambda_k / dV_i).
%       dVF_dt      - [n_VF x 1] Time derivative of flowing compartments.
%       is_flowing  - [n x 1] Logical mask for continuous compartments (V_F).
%       is_jump_rxn - [1 x m] Logical mask for active jump reactions (R_J).
%
%   Output:
%       beta        - [1 x n_RJ] Row vector of drift coefficients for R_J.
%                     Returns zeros(1, n_RJ) if there are no active jump
%                     reactions, no flowing compartments, or dVF_dt == 0.

    n_RJ = sum(is_jump_rxn);
    n_VF = sum(is_flowing);
    if n_RJ > 0 && n_VF > 0 && any(dVF_dt ~= 0)
        grand_lamb_VF = dlam_full(is_jump_rxn, is_flowing);
        beta = (grand_lamb_VF * dVF_dt).';
    else
        beta = zeros(1, n_RJ);
    end
end