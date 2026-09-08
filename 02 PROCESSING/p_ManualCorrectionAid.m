%% p_ManualCorrectionAid 
% Temporal code to help witht the detection of the peaks when there is a
% lot of noise in the channels. 
%% Prepare workspace
% DO NOT clear all the variables since they are requiered to continue with
% the code (p_CutDataV2)
close all; 
s_IPI = 20.001; % Inter pulse interval in seconds. 
%% Plot initial detection for validation 
v_time = [0:length(v_DetetChan)-1]/s_SRate; % Time in s 
figure
% Plot the channel and the found peaks for stimulation 
plot(v_time,v_DetetChan); 
hold on 
plot(v_time(v_peaks),v_DetetChan(v_peaks),'*r')
%% Manually update stimulation points 
s_first = find(v_time ==4.2074); % CHANGE to the time of first stim 
%s_first = v_peaks(2);
v_locs = ceil([s_first:s_IPI*s_SRate:length(v_DetetChan)]); % set all the peaks acording to IPI
plot(v_time(v_locs),v_DetetChan(v_locs),'*g') % Plpt the new locations
v_peaks = v_locs;
%%
idxChan = 5;
v_DetetChan=m_data(idxChan,:);
v_peaks = f_PeakMovWindow (v_DetetChan(1:end-10),s_SRate,s_WinSize,s_threshold,s_NP,s_valWindow);
v_peaks = unique(v_peaks);
%%
v_peaks = v_locs;
v_peaks = sort(v_peaks);
v_peaks(7)=[];