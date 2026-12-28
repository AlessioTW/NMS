function is_jump_rxn = jsf_partition(eta, dlam, is_flowing)
% jsf_partition Classifies reactions into jump reactions (R_J) and flow reactions (R_F).
%
%   identifies all reactions that must be simulated as discrete jumps because
%   they directly modify, or have a propensity that depends on, at least one
%   discrete (non-flowing) compartment V_i in V_J = ~is_flowing:
%       R_J = { r_k | exists i s.t. V_i in V_J and (eta_{ik} ~= 0 or dlambda_k/dV_i ~= 0) }
%
%   Inputs:
%       eta         - [n x m] Stoichiometry matrix (compartments x reactions).
%       dlam        - [m x n] Jacobian matrix of propensities (dlambda_k / dV_i).
%       is_flowing  - [n x 1] Logical mask for continuous compartments (V_F).
%
%   Output:
%       is_jump_rxn - [1 x m] Logical row vector where true indicates a jump
%                     reaction (R_J) and false indicates a flow reaction (R_F).
%                     Returns false(1, m) if all compartments are flowing.

    m = size(eta, 2);
    if any(~is_flowing)
        is_jump_rxn = any((eta(~is_flowing, :) ~= 0) | (dlam(:, ~is_flowing).' ~= 0), 1);
    else
        is_jump_rxn = false(1, m);
    end
end