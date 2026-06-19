%% p_ManualMatriz
% Updated version for the movie. 
clc; close all; clear; 
addpath C:\Users\Juan\Documents\GitHub\PhD\FUNCTIONS
str_file = "C:\Users\juan\Desktop\All Data\20240321S20002CutSegments.mat";
str_Img = "F:\Data\USEXP\MC_MCD\20250711\20250711S2.png";
%str_filename = strcat('20250211S1-FUS-D7-N',num2str(size(m_data,1)),'-800us-700mV-IPI15s-Long');
str_filename = strcat('Fig4-2-B');
%str_filename = 'water-Elec-stim';

v_duration = [0 60];%ms 

m_bgd = imread(str_Img);
% m_bgd = imrotate(m_bgd,-90);
m_bgd = m_bgd(615:1970,350:1700,:);
m_bgd = ones(100,100,3);
%imshow(m_bgd)
load(str_file)
v_caxis = [-5 15];
s_FPS = 25; 
v_Rfreq = [45 55];
for idxc = 1:length(c_cut)
    c_curr = c_cut{idxc}; 
    v_size = size(c_curr); 
    v_baseline = mean(mean(c_curr(:,1:10)));
    c_curr = c_curr - v_baseline';
    % for idxs = 1:v_size(1)
    %     c_curr(idxs,:) = f_FFTfilt (c_curr(idxs,:),s_SRate,v_Rfreq); 
    % end 
    c_cut{idxc} = c_curr; 
end 
v_dursamp = (v_duration/1000)*s_SRate;


for idx = 1:length(c_cut)
    m_data = c_cut{idx,1};
    m_av(idx,:) = mean(m_data(:,v_dursamp(1)+1:v_dursamp(2)));
    m_av(idx,:) = m_av(idx,:) - mean(m_av(idx,1:10));
    %Temp = m_data(1,v_dursamp(1)+1:v_dursamp(2))-m_data(2,71);
    % s_STD = std(Temp(1:20)); 
    % Temp(logical((Temp < 10).*(Temp > -10))) = 0;
    %m_av(idx,:) = Temp;
end 
%m_av = m_av(:,1:180);
v_size = size (m_av);

%str_filename = fullfile('C:\Users\Juan\Desktop\Temp',str_filename);

f_mkVid(m_av,m_bgd,st_header.ChannOrder,v_caxis,s_SRate,s_FPS,str_filename)