%% f_SuccessRate 
% Calcualte the success rate as the number of events where there is a
% deflection over a threshold in all the channels 
function v_SucRate = f_SuccessRate (c_cut,s_baselineSamp,s_thr,s_artTime,s_SRate)
%% ID the success rate in each channel 
v_SucRate = zeros(1,length(c_cut));
for idxChan = 1:length(c_cut)
    m_currChan = c_cut{idxChan,:}; % Current Channel 
    % Center each event in 0 (prevents low frequency noice)
    v_baseline = mean(m_currChan(:,1:s_baselineSamp),2); 
    m_Data = m_currChan -v_baseline;
    % Average activity to determine if there is an inital response
    v_mean = mean (m_Data); 
    %v_mean =m_Data;
    s_baseline = mean(v_mean(1:s_baselineSamp)); % Define Baseline activity
    s_ThrS = s_baseline + s_thr;
    % figure
    % plot(abs(v_mean))
    % hold on
    % yline(s_ThrS)
    % plot(v_mean(s_artTime:end))
    % close all
    s_max = max(abs(v_mean(s_artTime:end)));
    if s_max >= s_ThrS
        v_pos= f_SingleChanDetect (m_Data,s_baselineSamp,s_thr,s_artTime);
        v_SucRate(idxChan) = sum(v_pos)/length(v_pos);
    else
        v_SucRate(idxChan) = 0;
    end
end 

end 


function v_pos = f_SingleChanDetect (m_Data,s_baseline,s_thr,s_artTime)
% Centering the data in zero 
v_baseline = mean(m_Data(:,1:s_baseline),2); 
m_postStim = m_Data(:,s_artTime:end); % Segments after the stimulation based on the samples
v_Thr = v_baseline + s_thr; % Threshold for the detection 
v_max = max(abs(m_postStim'));
v_pos = v_max' > v_Thr;
end 