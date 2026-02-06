str_chann = 'H5'; 
s_idx = find(contains(c_Channels,str_chann));

v_amp = c_amp{s_idx};
v_amp = v_amp(~isoutlier(v_amp))';

v_Delay = c_delay{s_idx};
v_Delay = v_Delay(~isoutlier(v_Delay))';


v_dur = c_dur{s_idx};
v_dur = v_dur(~isoutlier(v_dur))';


v_slope  = c_slope{s_idx};
v_slope = v_slope(~isoutlier(v_slope))';

c_data = {v_amp,v_Delay,v_dur,v_slope};
violin(c_data,'xlabel',{'Amplitude (mV)','Delay (ms)','Duration (ms)','Slope'});
xtickangle(90);

ax = gca(); 
ax.LineWidth = 2; 
ax.FontSize = 15;