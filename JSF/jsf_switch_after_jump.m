function [V, is_flowing, regime_changed] = jsf_switch_after_jump(V, is_flowing, Omega)
% jsf_switch_after_jump Handles Type 1 and Type 3 regime switches after a jump fires.
%
%   checks whether a discrete jump pushed any compartment across the switching
%   threshold Omega and updates its regime accordingly:
%       - Type 1 (V_J -> V_F): discrete compartment rises strictly above Omega
%         (V > Omega). Switched to flowing.
%       - Type 3 (V_F -> V_J): flowing compartment drops at or below Omega
%         (V <= Omega). Stochastically rounded to an integer and switched to discrete.
%
%   Inputs:
%       V              - [n x 1] Current state vector after applying the jump.
%       is_flowing     - [n x 1] Logical mask for continuous compartments (V_F).
%       Omega          - [n x 1] Switching threshold vector.
%
%   Outputs:
%       V              - [n x 1] Updated state vector (Type 3 entries rounded).
%       is_flowing     - [n x 1] Updated logical mask for flowing compartments.
%       regime_changed - Logical scalar, true if any compartment switched regime
%                        (triggers reaction reclassification in jsf_partition).

    regime_changed = false;

    type1_mask = (~is_flowing) & (V > Omega);
    if any(type1_mask)
        is_flowing(type1_mask) = true;
        regime_changed = true;
    end

    type3_mask = is_flowing & (V <= Omega);
    if any(type3_mask)
        V(type3_mask) = stochastic_round(V(type3_mask));
        is_flowing(type3_mask) = false;
        regime_changed = true;
    end
end

function v_rounded = stochastic_round(v_sub)
% STOCHASTIC_ROUND Rounds values to floor+1 with probability equal to the fractional part.
    v_floor = floor(v_sub);
    frac = v_sub - v_floor;
    v_rounded = v_floor + (rand(size(v_sub)) < frac);
end