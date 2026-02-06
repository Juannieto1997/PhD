%% Prepare workspace 
clc; close all; clear % clear workspace 
% Paths and File type 
str_FunctPath = 'C:\Users\Juan\Documents\GitHub\PhD\00 FUNCTIONS'; % Folder with functions 
str_Ext = 'RawData.mat'; % Extension of the files to search for
[str_path]=uigetdir("D:"); % Select directory 
[c_Files] = f_SearchFiles (str_path,str_Ext); % Select the files with the correct extension

str_typeF = 'bandstopiir'; % badstopiir to remove 50Hz noice, IIR (not good for phase analysis)
v_FreqBand1 = [40 45]; % First cut of the filter
v_FreqBand2 = [55 60]; % Second cut of the filter 
s_RippleBand = 0.01; % ripple in db used the same for both ripples
s_Attenuation = 10; %dB 
str_Des = 'ellip';

v_freq = [45 55];

for idx = 1:length(c_Files)
    str_fullfile = fullfile(c_Files(idx).folder,c_Files(idx).name);
    load (str_fullfile)
 % 
 % d = designfilt('bandstopiir', ...       % Response type
 %       'PassbandFrequency1',v_FreqBand1(1), ...    % Frequency constraints
 %       'StopbandFrequency1',v_FreqBand1(2), ...
 %       'StopbandFrequency2',v_FreqBand2(1), ...
 %       'PassbandFrequency2',v_FreqBand2(2), ...
 %       'DesignMethod','chevy2', ...         % Design method
 %       'PassbandRipple1',s_RippleBand,...
 %       'StopbandAttenuation',s_Attenuation,...
 %       'PassbandRipple2',s_RippleBand,...
 %       'SampleRate',s_SampRate);   


d = designfilt('bandstopiir',...
    'PassbandFrequency1',v_FreqBand1(1),...
    'StopbandFrequency1',v_FreqBand1(2),...
    'StopbandFrequency2',v_FreqBand2(1),...
    'PassbandFrequency2',v_FreqBand2(2),...
    'PassbandRipple1',s_RippleBand,...
    'StopbandAttenuation',s_Attenuation,...
    'PassbandRipple2',s_RippleBand,...
    'SampleRate',s_SampRate,...
    'DesignMethod','cheby2');

    for idxChan = 1:120
        
        temp = filter(d,m_Data(idxChan,:));
        temp = filter(d,temp(end:-1:1));
        m_Data(idxChan,:) = temp(end:-1:1);

        %m_Data(idxChan,:) = f_FFTfilt(m_Data(idxChan,:),s_SampRate,v_freq);

    end 
    save(str_fullfile,'m_Data','s_SampRate','stru_Header')
end 