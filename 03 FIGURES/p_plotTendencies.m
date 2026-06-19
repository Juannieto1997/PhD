%% p_plotTendencies 
% Plot the tendencies of the data from the parameters, grouped by slice and
% pulse duration. 
%% Prepare workspace 
clc; close all; clear;
% Add functions path 
addpath('C:\Users\Juan\Documents\GitHub\PhD\00 FUNCTIONS')
% Variables 
str_ParamsFile = "C:\Users\Juan\Desktop\FUS Params2.csv";
str_ParamPlot = 'Slope';str_Units = 'uv/ms';
c_Color = {'b','g','b','m','c','y','k'};
%% Load Files 
uiopen(str_ParamsFile,1)
waitforbuttonpress() % Needed to stop before loading ... look for a better solution
%% Get Groups 
v_Psar = FUSParams2.P_sar;
v_Psar = replace(v_Psar,',','.');

v_Dur = FUSParams2.P_Dur; 
v_Dur = replace(v_Dur,',','.');
v_Param = FUSParams2.(str_ParamPlot);
v_slice = FUSParams2.Slice;
v_PsarN = [];
v_DurN =[];


for idx = 1:length(v_Psar)
    v_PsarN(idx) = str2num(v_Psar(idx)); 
    v_DurN(idx) = str2num(v_Dur(idx));
end 
v_UnPsar = unique(v_PsarN);
%% Generate Figures
for idxPsar = 1:length(v_UnPsar);
    s_currPressure = v_UnPsar(idxPsar); % current pressure 
    b_Psar  = v_PsarN == s_currPressure;
    v_CurrDur = v_DurN(b_Psar);
    v_UnDur = unique(v_CurrDur);
    %Validate multiple parameters
    if length(v_UnDur) <= 1
        continue 
    end 
%% Get Data 
v_Data = v_Param(b_Psar); 
v_CurrSlice = v_slice(b_Psar);
v_UnSlice = unique(v_CurrSlice);
c_legend = cell(1,length(v_UnSlice)*2);
for idxSlice = 1:length(v_UnSlice)
    c_legend{(idxSlice*2)-1} = string(v_UnSlice(idxSlice)) ;
    c_legend{(idxSlice*2)} = strcat('Mean Value ',string(v_UnSlice(idxSlice)) );
    b_slice = v_CurrSlice == v_UnSlice(idxSlice); 
    % Data for scatter plot 
    v_y = v_Data(b_slice);
    b_keep = find(v_y);
    v_y = v_y(b_keep);
    v_x = v_CurrDur(b_slice);
    v_x = v_x(b_keep);
    s=scatter(v_x,v_y);
    s.MarkerEdgeColor = c_Color{idxSlice};
    s.MarkerFaceAlpha = 0.5;
    hold on 
    % Get the statistics 
    v_CurrUnDur = unique(v_x);
    v_Mean = zeros (1,length(v_CurrUnDur));
    v_Std = zeros (1,length(v_CurrUnDur));
    for idxDur = 1:length(v_CurrUnDur)
        v_currSliceDur = v_y(v_x == v_CurrUnDur(idxDur));
        v_Mean(idxDur) = mean(v_currSliceDur); 
        v_Std(idxDur) = std(v_currSliceDur);
    end 
     e= errorbar(v_CurrUnDur,v_Mean,v_Std);
     e.Color = c_Color{idxSlice};
end 
str_title = strcat(str_ParamPlot,' at',' ',num2str(s_currPressure),'MPa \it{Psar}');
title(str_title)
xlabel('FUS Pulse Duration (us)')
ylabel(strcat('eFP',str_ParamPlot,' (',str_Units,')'))

legend(c_legend)

saveas(gcf,strcat(num2str(s_currPressure),str_ParamPlot,'.fig'))
close all
end 