%% p_SingleFileMatrix
% Create the view of the a single file
clc; close all; clear; 
addpath C:\Users\Juan\Documents\GitHub\PhD\FUNCTIONS
str_file ="C:\Users\juan\Desktop\Manually Validated Data\20250711S20010CutSegments.mat";;
v_Rfreq = [45 55];

load(str_file)
%c_cut{1,1} = c_cut{2,1};
% for idxc = 1:length(c_cut)
%     c_curr = c_cut{idxc}; 
%     v_size = size(c_curr); 
%     for idxs = 1:v_size(1)
%         c_curr(idxs,:) = f_FFTfilt (c_curr(idxs,:),s_SRate,v_Rfreq); 
%     end 
%     c_cut{idxc} = c_curr; 
% end 


f_MeanCompleteMatriz (c_cut,st_header.ChannOrder,'.\','',[0 2500])
xlim([0 2500])
ylim([-50 30])

idx = 1; 

c_CurrData = c_cut{idx,1};
v_time = (0:size(c_CurrData,2)-1)/s_SRate;
plot(v_time,c_CurrData,'Color',[95 15 64]/255)
hold on 
plot(v_time,mean(c_CurrData),'Color','k','LineWidth',3)

xlim([0 0.3])
ylim([-50 30])
