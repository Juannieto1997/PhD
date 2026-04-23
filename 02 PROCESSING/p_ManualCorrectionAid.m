%% p_ManualCorrectionAid 
% Temporal code to help witht the detection of the peaks when there is a
% lot of noise in the channels. 
%% Prepare workspace
% DO NOT clear all the variables since they are requiered to continue with
% the code (p_CutDataV2)
close all; 
s_IPI = 20; % Inter pulse interval in seconds. 
%% Plot initial detection for validation 
v_time = [0:length(v_DetetChan)-1]/s_SRate; % Time in s 
figure
% Plot the channel and the found peaks for stimulation 
plot(v_time,v_DetetChan); 
hold on 
plot(v_time(v_peaks),v_DetetChan(v_peaks),'*r')
%% Manually update stimulation points 
s_first = find(v_time ==313.891); % CHANGE to the time of first stim 
v_locs = [s_first:s_IPI*s_SRate:length(v_DetetChan)]; % set all the peaks acording to IPI
plot(v_time(v_locs),v_DetetChan(v_locs),'*g') % Plpt the new locations
v_peaks = v_locs;
%%
v_DetetChan=m_data(68,:);
v_peaks = f_PeakMovWindow (v_DetetChan(1:end-10),s_SRate,s_WinSize,s_threshold,s_NP,s_valWindow);
%%
v_peaks = v_locs;
v_peaks(end)=[];