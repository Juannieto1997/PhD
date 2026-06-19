 %% P_ParamsplotV2
 %% Prepare workspace 
clc; close all; clear % clear workspace 
% Paths and File type 
str_FunctPath = 'C:\Users\Juan\Documents\GitHub\PhD\00 FUNCTIONS'; % Folder with functions 
%% Initialize Variables
% Variables for files
% Select folder using explorer
[str_path]=uigetdir("D:");
% get all folders ending with "RawData.mat"
% Extetion to look for
str_ext = 'Params.mat';
[st_Files] = f_SearchFiles (str_path,str_ext);
% Excel file with the experiment information 
str_exc = "C:\Users\Juan\Desktop\FUS Params.csv"; 
t_data = readtable (str_exc);
% Data Grouping 
s_group = 11;str_unitsG = '(MPa)'; % How will the data be groupled (same parameter for all 8= Freq,10 = Psapa,11 = Psar, 13 = duration)
s_treat = 13; str_nameT = 'FUS Pulse Duration'; str_unitsT = '(us)';% what is chanign in each case
s_Factor = 1000000; % Factor for unit correction 
% Variables for plot
str_Var = 'eFP Amplitude'; str_unitsV = '(uV)';str_param ='c_amp'; % Y label c_amp = amplitude; c_dur = Duration of eFP; c_delay = delay 
v_DataBox = []; 
v_TreaBox = [];
% Organization Variables 
s_NameL = 10; % Number of letter in the ID of the files
%% Get all the stimulation parameters 
c_ExRecs = table2cell(t_data(:,7)); %Names of the recordings in the excel file 
v_groups = table2array(t_data(:,s_group)); %To group by
v_treat = table2array(t_data(:,s_treat)).*s_Factor; % To compare Treatment 
%% Separate files according to the slice 
c_names = {st_Files.name};
c_folders = {st_Files.folder};
c_slices = cell(1,length(c_names));
% get all the slices in the files
for idxPat = 1:length(c_names); c_slices{idxPat} = c_names{idxPat}(1:s_NameL); end
c_slices = unique(c_slices); %Unique slices to use 
%% Manually Slices to plot 
c_slices = {'20240516S2'};
 %% Manually Remove Slices
% c_rem = {'20240417S3','20241204S2'};
% v_FilesIdx = find(contains(c_slices,c_rem));
% c_slices(v_FilesIdx) = [];
%% Remove unnecesary variables 
clearvars t_data
%% Process all the slices 
for idxSlice = 1:length(c_slices)
    str_Slice = c_slices{idxSlice}; % Get Current slice
    v_FilesIdx = find(contains(c_names,str_Slice)); % Index of all the recordings
    c_Recs = {c_names{v_FilesIdx}};  % Names of the recordings
    c_OrName = split(c_Recs,str_ext);
    for idxRec = 1:length(c_Recs); c_OrName{:,idxRec,1} = strcat(c_OrName{:,idxRec,1},'.mcd') ; end
    c_OrName = {c_OrName{:,:,1}};
    c_Fold = {c_folders{v_FilesIdx}};% Folders of the recordings 
    % Get Parameters from the slcie 
    v_ParamIdx = contains(c_ExRecs,c_OrName); %
    c_FUSFiles = {c_ExRecs{v_ParamIdx}}; % Files with FUS params 
    b_elect = ~contains(c_OrName,c_FUSFiles);
    c_ELEFiles = {c_OrName{b_elect}}; % If File not in FUS then Electric 
    if length(c_ELEFiles)>1
    c_ELEFiles = c_ELEFiles{end};
    end 
    v_CurrGroups = v_groups(v_ParamIdx); % Get all groups 
    v_unGroup = unique(v_CurrGroups); % unique groups 
    v_TreatsSlice = v_treat(v_ParamIdx); % Variability in groups 
    %% Process each group
    for idxGroup = 1:length(v_unGroup)
        s_currGroup = v_CurrGroups(idxGroup); 
        v_groupIdx = find(v_CurrGroups ==s_currGroup );
        v_currTreats = v_TreatsSlice(v_groupIdx); %Tratment of the data 
        c_currRec = {c_FUSFiles{v_groupIdx}};
        c_currRec = [c_currRec,c_ELEFiles]; % Get all the files to use 
        %% Load Data
        % Variables to store current data 
        c_channs = cell(1,length(c_currRec));
        c_Data = cell(1,length(c_currRec));
        v_nChans = zeros(1,length(c_currRec));
        % Loading data 
        for idxFile = 1:length(c_currRec)
            str_currRec = strcat(c_currRec{idxFile}(1:end-4),str_ext);
            str_currFile = c_names{contains(c_names,str_currRec)};
            str_currFolder = c_folders{contains(c_names,str_currRec)};
            str_loadFile = fullfile(str_currFolder,str_currFile);
            % Load Current File and params 
            try
                st_rec = load(str_loadFile);
                c_channs{idxFile} = st_rec.c_Channels;
                c_Data{idxFile} = st_rec.(str_param);
                v_nChans(idxFile) = length(st_rec.c_Channels);
            catch
                continue
            end
        end 
        %% Process individual channels 
        c_SharedChans = f_IDRepChans(v_nChans,c_channs); % Get repeated channels in the recordings
        for idxChan =  1:length(c_SharedChans)
            str_currChan = c_SharedChans{idxChan}; 
            % Initialize variables for plot
            c_PlotData = cell(1,length(c_channs));
            c_TreatLabel = cell(1,length(c_channs));
            % Extract info from the corresponding channel
            for idxFile = 1:length(c_channs)
                c_CurrFile = c_channs{idxFile}; 
                v_idxChan = contains(c_CurrFile,str_currChan);
                v_tempData = c_Data{idxFile}{v_idxChan};
                b_out= isoutlier(v_tempData);
                c_PlotData{idxFile} = v_tempData(~b_out);
            end 
            % Set names for x axis 
            for idxTreat = 1:length(v_currTreats); c_TreatLabel{idxTreat} = num2str(v_currTreats(idxTreat));end
            c_TreatLabel(length(v_currTreats)+1:end) = {'Electric'};
            %% Make Violin PLot 
            str_titleChan = split(str_currChan,'_');
            str_Title = strcat(str_Slice,'Group',num2str(s_currGroup),str_unitsG,'Channel',str_titleChan{end});
            
            c_TreatLabel(2:end) = {c_TreatLabel{1:end-1}};
            c_TreatLabel(1) = {'Electric'};
            
            temp = c_PlotData(end);
            c_PlotData (2:end) = {c_PlotData{1:end-1}};
            c_PlotData(1)= temp;


            figure()
            title(str_Title);
            set(gcf, 'Units', 'Normalized', 'OuterPosition', [0, 0.04, 1, 0.96]);
            try
                violin(c_PlotData,'xlabel',c_TreatLabel);
            catch
                close all;
                continue
            end
            if length(c_TreatLabel)> 5
            set(gca,'XtickLabel',c_TreatLabel)
            end 
            set(gca,'FontSize',30)
            xtickangle(90);
            xlabel(strcat(str_nameT,str_unitsT))
            ylabel(strcat(str_Var,str_unitsV))
            %% Save Figure 
            str_saveName = strcat(str_Title,'.png');
            saveas(gcf,fullfile(str_currFolder,str_saveName));

            fig = gcf;
            str_saveName = strcat(str_Title,'.svg');
            print(fig,fullfile(str_currFolder,str_saveName),'-dsvg');

            close all; 
        end 

    end 
end 