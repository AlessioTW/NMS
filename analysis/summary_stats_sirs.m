function st = summary_stats_sirs(traj, info)
%SUMMARY_STATS_SIRS Statistics of one SIRS run (species S, I, R, C in this order).
%
%   Input:
%   traj    struct from a simulator (t, X)
%   info    struct from a simulator (t_extinct, cpu)
%
%   Output:
%   st      struct with
%             peak_time, peak_value   time and value of the maximum of I
%             infections              final value of C, the number of infections
%             cum_I                   integral of I  over time ( what the authors call)
%                                     cumulative infections (person-days)
%             outcome                 'early' if max I < 50, 'fadeout' if I = 0 at the end,
%                                     else 'endemic' (classes of the authors' Figure_6.m)
%             t_extinct               first time I drops to 0 (NaN if never)
%             cpu                     time of the run (s)
arguments
    traj (1,1) struct
    info (1,1) struct
end

I = traj.X(2, :);
[peak_value, j] = max(I);   % j = position of the peak in the grid

st.peak_time = traj.t(j);
st.peak_value = peak_value;
st.infections = traj.X(4, end);   % C only grows,  we take the last value
st.cum_I = trapz(traj.t, I);

% outcome classes
if peak_value < 50
    st.outcome = 'early';     % the infection never took off
elseif I(end) == 0
    st.outcome = 'fadeout';   % one epidemic and then it died out
else
    st.outcome = 'endemic';   % still infected people at the end
end

st.t_extinct = info.t_extinct(2);
st.cpu = info.cpu;
end
