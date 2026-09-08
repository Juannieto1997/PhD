clc; close all; clear; 
addpath C:\Users\Juan\Documents\GitHub\PhD\00FUNCTIONS
%str_file = 'E:\Data\USEXP\MC_RAW\20250211\20250211S1016CutSegments.mat';
str_file = "C:\Users\juan\Desktop\Manually Validated Data\20250711S20001CutSegments.mat";
str_chann = 'G4' ;

load(str_file)

c_chann = st_header.ChannOrder; 
idxChan = find(contains(c_chann,str_chann),1);

m_data = c_cut{idxChan,:}; 
v_baseline = median(m_data(:,1:10)');
m_data = m_data-v_baseline';
s_size = size(m_data);
% for idx = 1:s_size(1) 
%     m_data(idx,:) = f_FFTfilt(m_data(idx,:),s_SRate,[45 55]);
% end 

v_mean = median(m_data); 
v_time = (0:size(m_data,2)-1)/s_SRate;
v_time = (v_time *1000)-10; 


v_var = std(m_data);

v_max = v_mean + v_var;
v_min = v_mean - v_var;

[r,q] = iqr(m_data);
v_max = q(1,:);
v_min = q(2,:);

x = [v_time,fliplr(v_time)]; 
m_bet = [v_max, fliplr(v_min)];

v_ax = [0,0];

figure
% v_ax(1) = subplot(2,1,1);
fill(x,m_bet,'g')
%plot(v_time,v_max,color ='k',LineWidth=2)
%plot(v_time,m_data,color = [95 15 64]/256)
hold on 
%plot(v_time,v_min,color ='k',LineWidth=2)
% s_size = size(m_data);
% for idx = 1:s_size(1);
%     v_temp = f_averageFilt(m_data(idx,:),50);
% plot(v_time,v_temp,color = [95 15 64]/256)
% end
plot(v_time,v_mean,color ='k',LineWidth=2)

title(str_chann); 
xlabel ('time (ms)');
ylabel ('amplitude (uV)') 

xlim([v_time(1),300])
ylim([-150 100])



print(gcf,'-vector','-dsvg','test.svg') % svg

%xlim([-0.3 1])


