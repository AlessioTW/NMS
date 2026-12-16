function [x, t_stop, left] = hrssa_fast_integrate(model, x, t, tau, lo, hi, fast, opts)
%HRSSA_FAST_INTEGRATE Integrates fast reactions from t to t+tau or interval exit.
%
%   Input:
%   model   struct from make_model
%   x       (n x 1) state at time t
%   t       (1 x 1) start time
%   tau     (1 x 1) integration duration
%   lo      (n x 1) lower bound of fluctuation interval
%   hi      (n x 1) upper bound of fluctuation interval
%   fast    (m x 1) boolean vector of fast reactions
%   opts    struct from hrssa_default_opts (uses ode, dt, RelTol, AbsTol, InitialStep)
%
%   Output:
%   x       (n x 1) state at t_stop
%   t_stop  (1 x 1) final time reached (t + tau if completed, or exit time)
%   left    (1 x 1) boolean, true if integration stopped early due to interval exit
arguments
    model (1,1) struct
    x     (:,1) double
    t     (1,1) double
    tau   (1,1) double {mustBeNonnegative}
    lo    (:,1) double
    hi    (:,1) double
    fast  (:,1) logical
    opts  (1,1) struct
end

t_target = t + tau;

% If no fast reactions or zero step, simulation goes on till t_target
if tau <= 0 || ~any(fast)
    t_stop = t_target;
    left   = false;
    return;
end

if strcmpi(opts.ode, 'euler')
    % Explicit Euler integration with fixed step opts.dt (for fair comparison with JSF)
    dt = opts.dt;
    t_curr = t;
    x_curr = x;
    left = false;

    while t_curr < t_target
        h = min(dt, t_target - t_curr); 
        % get step to do, min between dt and step to the end
        
        dx = hrssa_fast_rhs(t_curr, x_curr, model, fast);
        % get derivatives of current state wrt time 
        % at current time of fast reactions

        x_next = x_curr + h * dx;
        t_next = t_curr + h;
        % update both time and state

        % Check if state exited [lo, hi] (or became negative)
        if any(x_next < lo | x_next > hi | x_next < 0)
            x = max(0, x_next); % no negative values for state (quantities)
            t_stop = t_next; 
            left = true;
            return;
        end % then will recalculate state and propensities boxes

        x_curr = x_next;
        t_curr = t_next;
        % if we are inside the range, update both state and time value
    end

    x = x_curr;
    t_stop = t_target; 
    % we exited the while (without return) so we update both state and time
    % of stop, we assign t_target bc we are sure that we reached it
else
    % Default: adaptive RK45 (ode45) with event detection on [lo, hi] boundary
    ode_opts = odeset( ...
        'RelTol',      opts.RelTol, ... % relative tolerance setting
        'AbsTol',      opts.AbsTol, ... % absolute tolerance setting
        'InitialStep', min(opts.InitialStep, tau), ... % min between initialStep setting and tau
        'Events',      @(tt, xx) box_exit_event(xx, lo, hi)); 
        % to detect exit from boxes, 
        % integration will stop when a box is hitted.

     % prepare settings for ode45

    [T_ode, X_ode, te] = ode45(@(tt, xx) hrssa_fast_rhs(tt, xx, model, fast), ...
        [t, t_target], x, ode_opts);
    % integration of fast reactions from t to t_target
    % using settings prepared before
    % returns times in which ode45 has calculated the solution,
    % species values at times, and time in which boxes are being hit
    % (if present)

    x = max(0, X_ode(end, :)');
    % extract species values at the end of integration
    % transpose values
    % and remove negative values

    t_stop = T_ode(end);
    left = ~isempty(te) && (t_stop < t_target - 1e-12 * max(1, t_target));
    % to know if integration stopped before t + tau

end
end

% executed every time at every time step.
function [value, isterminal, direction] = box_exit_event(x, lo, hi)
% BOX_EXIT_EVENT Triggers when any species crosses lo or hi (or 0).
% value >= 0 while strictly inside [lo, hi]; crosses 0 when leaving the box.
margin_lo = min(x - lo); %get lowest value from difference vector x - lo
margin_hi = min(hi - x); %get lowest value from difference vector hi - x
margin_zero = min(x);

% value read and used every time ode45 calls box_exit_event function during integration
value = min([margin_lo, margin_hi, margin_zero]);
isterminal = 1; % terminate simulation when reaching boxes.
direction = -1; % check only if value goes beyond box.
end