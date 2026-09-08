%% Preparation of the workspace 
clc, close all; clear; 
% Add functio folder to the path
addpath("C:\Users\Juan\Documents\GitHub\PhD\00 FUNCTIONS")
% Define extention to look for 
str_cut = 'CutSegments.mat';
str_Raw = 'RawData.mat';
% Find all files
[str_path]=uigetdir("D:\Data\");
[c_scut] = f_SearchFiles (str_path,str_cut);
[c_Raw] = f_SearchFiles (str_path,str_Raw);

%Triger type
str_type = 'vector';
% length of the segment to cut in seconds 
v_cutl = [0.01 1];



for idx = 1:length(c_scut)
    load(fullfile(str_path,c_scut(idx).name))
    load(fullfile(str_path,c_Raw(idx).name))
    v_peaks = c_cut{1,2};
    s_size = size(m_Data);
% %% Notch Filter
%     fi_Nothch = designfilt("bandstopiir", ...  % Response type
%     SampleRate=s_SRate, ...           % Sample rate
%     PassbandFrequency1=40, ...     % Frequency constraints
%     StopbandFrequency1=45, ...
%     StopbandFrequency2=55, ...
%     PassbandFrequency2=60, ...
%     PassbandRipple1=1, ...         % Magnitude constraints
%     StopbandAttenuation=70, ...
%     PassbandRipple2=1, ...
%     DesignMethod="ellip", ...      % Design method
%     MatchExactly="stopband");      % Design method options
% fprintf('Filtering Data this will take a while ... \n')
% m_notch = filter(fi_Nothch,m_Data(:,1:end)');
% m_notch = filter(fi_Nothch,m_notch(end:-1:1,:));
% m_notch = m_notch(end:-1:1,:)';
% fprintf('Done! \n')

% % High pass filter 
% fi_HighPass = designfilt("highpassiir", ...  % Response type
%     SampleRate=s_SRate, ...           % Sample rate
%     StopbandFrequency=1, ...     % Frequency constraints
%     PassbandFrequency=1.5, ...
%     StopbandAttenuation=25, ...    % Magnitude constraints
%     PassbandRipple=1, ...
%     DesignMethod="butter", ...      % Design method
%     MatchExactly="passband" ...   % Design method options
%     );
% fprintf('Filtering Data this will take a while ... \n')
% m_Hi = filter(fi_HighPass,m_Data(:,1:end)');
% m_Hi = filter(fi_HighPass,m_Hi(end:-1:1,:));
% m_Hi = m_Hi(end:-1:1,:)';
% fprintf('Done! \n')
% 
% 
% %% Apply both Filters 
% fprintf('Filtering Data this will take a while ... \n')
% m_Both = filter(fi_Nothch,m_Hi(:,1:end)');
% m_Both = filter(fi_Nothch,m_Both(end:-1:1,:));
% m_Both = m_Both(end:-1:1,:)';
% fprintf('Done!\n')
%%
    fprintf('Cutting all channels (Yes Finally although you guess it it is going to be long ) \n')
    for idxChan = 1:s_size(1)
        % Progress bar 
        f_Promsg (idxChan,s_size(1))
        v_data = m_Data (idxChan,:);
        [c_cut{idxChan,1},c_cut{idxChan,2}] = f_CutData (v_data,s_SRate,v_cutl.*s_SRate,str_type,v_peaks);
    end 

    fprintf('Saving data \n')
    save(fullfile(str_path,c_scut(idx).name),'c_cut','s_SRate','st_header','-v7.3')

    % fprintf(c_cut(idx).name)
    % fprintf('\n')
    % fprintf(c_Raw(idx).name)
    % fprintf('\n')
    % fprintf('----------\n')
end 
