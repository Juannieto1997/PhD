clc;
str_chann = 'B8';
s_idx = find(contains(c_Channels,str_chann));

v_amp = c_amp{s_idx};
v_amp=v_amp';
%v_amp = v_amp(~isoutlier(v_amp));

v_Delay = c_delay{s_idx};
v_Delay =v_Delay';
%v_Delay = v_Delay(~isoutlier(v_Delay));


v_dur = c_dur{s_idx};
v_dur = v_dur';
%v_dur = v_dur(~isoutlier(v_dur));


v_slope  = c_slope{s_idx};
v_slope  = v_slope';
v_slope  = v_slope(~isnan(v_slope));
v_slope  = v_slope(~isinf(v_slope));
%v_slope = v_slope(~isoutlier(v_slope));