function v_filt = f_averageFilt(v_data,s_samp)
v_filt = zeros (1,length(v_data));
for idx = 1:length(v_data)
    s_start = floor(idx - s_samp/2);
    s_end = floor(idx + s_samp/2);
    if s_start<1
        s_start = 1; 
    end 
    if s_end > length(v_data)
        s_end = length(v_data); 
    end 
    s_win = v_data(s_start:s_end); 
    v_filt(idx) = mean(s_win);
end 