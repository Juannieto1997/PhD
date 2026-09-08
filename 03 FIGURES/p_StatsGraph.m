clc; close all; clear; 

load('LFP_Vals.mat')
%% Define Variables 
s_thr = 14; % Threshold 
v_Highlights = [1,2,3,4,5]; % Experiments to highlight 
%Define cathegories of experiments 
c_Order = {'Electrical','FUS','All'}; 
c_Cat = reordercats(categorical(c_Order),c_Order);
%% Clean Data

% Eliminate values under threshold.
v_Keep = v_ALFP > s_thr;
v_CleanA = v_ALFP(v_Keep); 
v_CleanT = v_TLFP(v_Keep); 
v_CleanS = v_StimType(v_Keep); 
v_CleanE = v_Exp(v_Keep); 

m_ColHighlights = [4, 231, 98;...
                   245, 183, 0;...
                   0, 161, 228;...
                   220, 0, 115;...
                   137, 252, 0]/256;
figure()
f_PlotDist(v_CleanA,c_Cat,v_CleanS,v_CleanE,v_Highlights,v_ColElect,v_ColFus,m_ColHighlights);
figure()
f_PlotDist(v_CleanT,c_Cat,v_CleanS,v_CleanE,v_Highlights,v_ColElect,v_ColFus,m_ColHighlights);