function [c_time,c_amp, c_delay,c_beg,c_end,c_dur,c_slope] = f_GetFeatures (c_cut,v_time,v_BaselineTime,s_StimTime,s_peakTime,v_SucRate)
v_details = find(v_SucRate);
s_size = length(v_details);
c_time = cell(1,s_size);
c_amp = cell(1,s_size);
c_delay = cell(1,s_size);
c_beg = cell(1,s_size);
c_end = cell(1,s_size);
c_dur = cell(1,s_size);
c_slope = cell(1,s_size);
for idxchan = 1:length(v_details)
    m_data = c_cut{v_details(idxchan)};
    v_baseline = mean(m_data(:,1:10)');
    m_data = m_data-v_baseline';
    v_mean= mean(m_data);
    [s_eFPTime]= f_EstimateTime(v_mean,v_time,v_BaselineTime,s_StimTime,s_peakTime);
    
    % plot(v_time,v_mean)
    % xline(s_eFPTime)
    % pause(0.5)
    % close all

    % Find the data for all the events on the channel
    [c_time{idxchan},c_amp{idxchan}, c_delay{idxchan},c_beg{idxchan},c_end{idxchan},c_dur{idxchan},c_slope{idxchan}]= ...
        f_FindParamsMat (m_data,v_time,v_BaselineTime,s_StimTime,s_eFPTime);
end 





