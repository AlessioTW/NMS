function st = summary_stats_bd(traj, info)
%SUMMARY_STATS_BD Time to reach X=50 and first extinction time.
arguments
    traj (1,1) struct
    info (1,1) struct
end
idx = find(traj.X(1,:) >= 50, 1, 'first');
if isempty(idx)
    st.time_to_50 = NaN;
else
    st.time_to_50 = traj.t(idx);
end
st.time_extinct = info.t_extinct(1);
st.cpu = info.cpu;
end
