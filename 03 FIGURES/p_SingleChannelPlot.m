clc; close all; clear; 
addpath C:\Users\Juan\Documents\GitHub\PhD\FUNCTIONS
%str_file = 'E:\Data\USEXP\MC_RAW\20250211\20250211S1016CutSegments.mat';
str_file = "C:\Users\juan\Desktop\All Data\20241029S40007CutSegments.mat";
str_chann = 'G7'; 

load(str_file)

c_chann = st_header.ChannOrder; 
idxChan = find(contains(c_chann,str_chann),1);

m_data = c_cut{idxChan,:}; 
v_baseline = mean(m_data(:,1:10)');
m_data = m_data-v_baseline';
v_mean = mean(m_data); 
v_time = (0:size(m_data,2)-1)/s_SRate;
v_time = (v_time *1000)-10; 
figure 

v_var = std(m_data);

v_max = v_mean + v_var;
v_min = v_mean - v_var;

x = [v_time,fliplr(v_time)];
m_bet = [v_max, fliplr(v_min)];


figure
%fill(x,m_bet,'g')
%plot(v_time,v_max,color ='k',LineWidth=2)
hold on 
%plot(v_time,v_min,color ='k',LineWidth=2)
plot(v_time,v_mean,color ='k',LineWidth=2)
plot(v_time,m_data,color = [95 15 64]/256)
title(str_chann); 
xlabel ('time (ms)');
ylabel ('amplitude (uV)') 

xlim([v_time(1),60])
ylim([-900 250])


%xlim([-0.3 1])


