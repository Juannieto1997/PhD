%% p_CutDataV3 
% Insert Description 
%% Prepare workspace 
clc; close all; clear; %clear Workspace
% Define Variables 
str_ParamFile = "C:\Users\Juan\Desktop\Sans nom 1.xls"; % File with params (PRF and channel)
str_ext = 'RawData.mat';%File extension to search
str_svExt = 'CutSegments.mat'; % File extension to save 

%Variables for detection 

v_FiltFreq = [0.1 10];
s_PeakDistance = 9;
s_DefPP = 10; %Min IPI in case there is no PRF in the files.
s_Corr = 0;
% Variables for cutting data 
v_cutl = [0.01 1]; % length of the segment to cut in seconds 

% Define Paths 
str_PathFig = uigetdir('.','Select Folder to store Figures');
str_PathSave = uigetdir('.','Select Folder to save the data');
str_PathRec = uigetdir('.','Select Folder containing the recordings');
[st_Files] = f_SearchFiles (str_PathRec,str_ext); % File search
c_names = {st_Files.name};
c_folder = {st_Files.folder};
% Reading Excel file
t_Params = readtable(str_ParamFile); 
c_ChannelsDetection = t_Params.Var1; % Manually selected Channel for detection 
c_FileNames = t_Params.Rec; % Name of the recording 
v_PP = t_Params.PulsePeriod_s_; %pulse period of the detection 
clearvars t_Params

% Clean Data 
b_ChannelDetection =  cellfun(@isempty, c_ChannelsDetection);
b_FilesDetection = cellfun(@isempty, c_FileNames);

b_Remove = logical(b_ChannelDetection+b_FilesDetection);
c_ChannelsDetection = c_ChannelsDetection(~b_Remove);
c_FileNames = c_FileNames(~b_Remove);
v_PP = v_PP(~b_Remove); 


for idxFile = 1:length(c_FileNames)
    %% Define File Constants 
    f_Promsg(idxFile,length(c_FileNames))
    
    % Select Files 
    str_CurrFile = c_FileNames{idxFile};
    c_CurrFile = split(str_CurrFile,'.');
    str_CurrFile = c_CurrFile{1};
    
    s_File = find(contains(c_names,str_CurrFile),1); % File ID 
    if  isempty(s_File)
        continue
    end 
    % Define File Names 
    str_fullfile = fullfile(c_folder{s_File},c_names{s_File}); % Read File 
    str_savefile = fullfile(str_PathSave,strcat(str_CurrFile,str_svExt)); % File to save
    str_figfile = fullfile(str_PathFig,strcat(str_CurrFile,c_ChannelsDetection{idxFile},'.fig'));

    %% Load Data
    fprintf('Loading File ... %s \n',c_names{s_File})
    st_Data  = load(str_fullfile); % Loading the data into the workspace
    % Defininf Varaibles to work with 
    m_data = st_Data.m_Data;
    s_SRate = st_Data.s_SampRate;
    st_header = st_Data.stru_Header;
    fprintf('Data Loaded Successfully :) \n')
    % Deleting the generated structure
    clear st_Data;
    % Print update message
    fprintf('Removing all variables that are no longer usefull \n (see you can do it! remove the negativity) \n')
    
    %% Cut Data
    % Find Channel Index 
    str_chann = c_ChannelsDetection{idxFile};
    c_chann = st_header.ChannOrder;
    idxChan = find(contains(c_chann,str_chann),1);

    v_DetectChannel = m_data(idxChan,:); %Channel for detection

    %validation for Electric stimulation

    if v_PP(idxFile) == 0
        s_PP= s_DefPP;
        s_NP = floor((length(v_DetectChannel)/s_SRate)/s_PP);
    else 
        s_PP= v_PP(idxFile);
        s_NP = floor((length(v_DetectChannel)/s_SRate)/s_PP);
    end 
    % Find Peaks for cutting 
    v_peaks = f_detectPeaks(...
        v_DetectChannel,...
        s_SRate,...
        v_FiltFreq,...
        s_PP,...
        s_PeakDistance,...
        s_NP);
    v_peaks = f_PeakMovWindow (...
        f_FFTfilt(v_DetectChannel,s_SRate,v_FiltFreq),...
        s_SRate,...
        s_PP,...
        10,...
        s_PP,...
        0.01);

    v_peaks = sort(unique(v_peaks));
    s_size = size(m_data);
    c_cut = cell(s_size(1),2);
    if isempty(v_peaks)
        continue
    end 
    % Cut all the data according to the peaks found in the channel with the
    % most activity
    
    fprintf('Cutting all channels (Yes Finally although you guess it it is going to be long ) \n')
    for idxChan = 1:s_size(1)
        % Progress bar
        f_Promsg (idxChan,s_size(1))
        v_data = m_data(idxChan,:);
        if v_PP(idxFile) == 0
             [c_cut{idxChan,1},c_cut{idxChan,2}] = f_CutData (v_data,s_SRate,v_cutl.*s_SRate,'vector',v_peaks);
        else 
            %[c_cut{idxChan,1},c_cut{idxChan,2}] = f_CutData (v_data,s_SRate,v_cutl.*s_SRate,'time',[v_peaks(1),s_PP+s_Corr]);
             [c_cut{idxChan,1},c_cut{idxChan,2}] = f_CutData (v_data,s_SRate,v_cutl.*s_SRate,'vector',v_peaks);
        end
    end 
    fprintf('Saving data \n')
    save(str_savefile,'c_cut','s_SRate','st_header','-v7.3')

    %% Plot Mean with Q
    idxChan = find(contains(c_chann,str_chann),1);
    m_Plot = c_cut{idxChan,1};% Data 2 plot
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Patch for ploting
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    v_sizeplot=size(m_Plot);
    if v_sizeplot(1)<=1
        continue
    end 
    %Center Data in 0
    v_baseline = mean(m_Plot(:,1:10)');
    m_Plot = m_Plot-v_baseline';
    v_mean = median(m_Plot); 
    %Time Vector
    v_time = (0:size(m_Plot,2)-1)/s_SRate;
    v_time = (v_time *1000)-10; 
    %Calculate Different Q 
    [r,q] = iqr(m_Plot);
    v_max = q(1,:);
    v_min = q(2,:);
    %Define Fill Area 
    x = [v_time,fliplr(v_time)];
    m_bet = [v_max, fliplr(v_min)];
    %Create Figure
    ax = [0,0];
    figure();
    ax(1)= subplot(2,1,1);
    fill(x,m_bet,'g')
    hold on 
    plot(v_time,v_mean)

    ax(2)= subplot(2,1,2);
    plot(v_time,m_Plot,Color=[95 15 64]/256)
    hold on 
    plot(v_time,v_mean,'k',LineWidth=2)

    linkaxes(ax,'xy')

    xlim([-10 300])
    title(strcat(str_CurrFile,c_ChannelsDetection{idxFile}))
    saveas(gcf,str_figfile)
    fprintf('Closing Figure \n')
    close all %Very important not to end with 100+Figures open!!!!!!
    fprintf('If you see the figure after this message is time to panic! \n')
end



