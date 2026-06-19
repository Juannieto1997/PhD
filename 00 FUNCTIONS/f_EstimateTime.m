function [s_eFPTime]=f_EstimateTime(v_Data,v_time,v_Baseline,s_Artifact,s_eFP)
%% Define initial variables 
s_Baseline = mean(v_Data(v_Baseline(1):v_Baseline(2))); % Baseline of the channel 
v_CentData = v_Data-s_Baseline; % Center data acording to the baseline
s_win = 8; % Window to anallize fot the eFP 
s_artCorr = 2.5; % Variable to remove the end of the artifact 
%% Calculate eFP 
if s_eFP-s_win < s_Artifact+s_artCorr
    s_lim = s_Artifact+s_artCorr;
else 
    s_lim =s_eFP-s_win;
end
[~,s_timeStart] = min(abs(v_time-(s_lim)));
s_timeEnd = find(v_time == v_time(s_timeStart)+s_win);
s_AmpStart = v_CentData(s_timeStart);
v_Beg = v_CentData(s_timeEnd:end)-s_AmpStart;
v_cross = find(v_Beg == 0);
v_cross = v_cross(v_cross>s_timeStart);
if isempty(v_cross)
    s_timeEnd = length(v_CentData);
else 
    s_timeEnd = v_cross(1);
end 
v_Win = v_CentData (s_timeStart:s_timeEnd); % Window to anallize the for the maximal point  
v_Wintime = v_time(s_timeStart:s_timeEnd); % Time of the window to analize
[~,s_max] = max(abs(v_Win));
s_eFPTime = v_Wintime(s_max); 
% plot(v_time,v_CentData)
% hold on 
% plot(v_Wintime,v_Win)
% yline(v_Win(s_max))
% xline(v_Wintime(s_max))
% pause(1)
% close all


