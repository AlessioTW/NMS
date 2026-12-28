function [dtau_switch, i_star] = jsf_switch_time(V, dVF_dt, is_flowing, Omega, dt_check)
% JSF_SWITCH_TIME Finds the earliest Type 2 threshold crossing (V_F -> V_J).
%
%   linearly projects the continuous (flowing) compartments over step dt_check:
%       V_F_prov = V_F + dV_F/dt * dt_check
%
%   For any flowing compartment with negative drift (dV_F/dt < 0) that drops
%   at or below its switching threshold Omega, it computes the exact crossing time:
%       tau_i = (Omega_i - V_i) / (dV_F/dt)_i
%
%   Inputs:
%       V           - [n x 1] Current state vector.
%       dVF_dt      - [n_VF x 1] Time derivative of flowing compartments.
%       is_flowing  - [n x 1] Logical mask for continuous compartments (V_F).
%       Omega       - [n x 1] Switching threshold vector.
%       dt_check    - Scalar time horizon to check (typically min(dt, dtau_jump)).
%
%   Outputs:
%       dtau_switch - Scalar time until the earliest downward crossing (inf if none).
%       i_star      - Compartment index (1..n) that crosses first (0 if none).

    n_VF = sum(is_flowing);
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
end