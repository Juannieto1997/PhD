%% p_FeatExtract
% Code to extract the features from the pre cut data, it assumes the data
% has a baselina then artifact and after the stim for the extraction. for
% formating check the p_CutDataV2.mat file to generate segments. 
%% Prepare workspace 
clc; close all; clear % clear workspace 
% Paths and File type 
str_FunctPath = 'C:\Users\Juan\Documents\GitHub\PhD\00 FUNCTIONS'; % Folder with functions 
addpath(str_FunctPath)
str_Ext = 'CutSegments.mat'; % Extension of the files to search for
str_Save = 'Params.mat';
% Functional variables 
s_Baseline = 3; % number of ms to take as baseline 
s_NameL = 10; % Number of letter in the ID of the files
s_SuccThr = 7; %Threshold in uV for the success rate 
s_Baseline = 100; % Number of samples to take as baseline
s_artTime = 0.02; % Time in seconds before the end of the artifact 
s_StimTime = 10; % time for the artifact in miliseconds 
s_peakTime = 15; % Aproximate time of the maximal response in ms 
v_BaselineTime = [2 5];% time of for the baseline in ms 
%% Params for manual changes 
 %str_ModSlices = {'20240313S1','20240321S2','20240417S3','20240424S3','20240516S2','20241028S2','20241029S4','20241204S2','20250711S2'};
 %str_modChanns = {{'E7'},{'G7'},{'k7'},{'E3'},{'H3'},{'E5'},{'K7'},{'H7'},{'F6'}};
 str_ModSlices = {'20240516S2'};
 str_modChanns = {{'E5'}};
%% Select Files to use
[str_path]=uigetdir("D:"); % Select directory 
[c_Files] = f_SearchFiles (str_path,str_Ext); % Select the files with the correct extension
%% Separate files according to the slice 
c_names = {c_Files.name};
c_folders = {c_Files.folder};
c_slice = cell(1,length(c_names));
% get all the slices in the files 
for idx = 1:length(c_names); c_slice{idx} = c_names{idx}(1:s_NameL); end 
c_slice = unique(c_slice);

%% Process each slice 
for idxSlice = 1:length(c_slice)
    %%
    str_currSlice = c_slice{idxSlice}; %select current slice 
    v_FilesIdx = find(contains(c_names,str_currSlice));
    c_currSlice = {c_names{v_FilesIdx}};
    c_Folder = {c_folders{v_FilesIdx}};
    %% Process each Recording 
    for idxRec = 1:length(c_currSlice)
        %% Load File
        str_RecPath = fullfile(c_Folder{idxRec},c_currSlice{idxRec}); 
        try 
            st_rec = load(str_RecPath);
            c_cut = st_rec.c_cut; %Cut segments acording to the stim
            s_Srate = st_rec.s_SRate; % Sample rate 
            c_Chann = st_rec.st_header.ChannOrder; % Channels 
        catch 
            continue
        end 
        %% Extract Success rate 
        try
        v_SucRate = f_SuccessRate (c_cut,s_Baseline,s_SuccThr,s_artTime*s_Srate,s_Srate);
        catch 
            continue
        end 
        % Add Channels manualy selected 
        try 
        b_mod = contains(str_ModSlices,str_currSlice);
        if any(b_mod)
            c_channelsAdd = str_modChanns{b_mod}; 
            for idxChanMod = 1:length(c_channelsAdd)
                str_chann = c_channelsAdd{idxChanMod};
                s_idx = find(contains(c_Chann,str_chann));
                v_SucRate(s_idx) = 1; 
            end
        end 
        catch 
        end 
        %% Feture Extraction
        v_time = ((0:size(c_cut{1,1},2)-1)/s_Srate)*1000;
        [c_time,c_amp, c_delay,c_beg,c_end,c_dur,c_slope] = f_GetFeatures (...
            c_cut,...
            v_time,...
            v_BaselineTime,...
            s_StimTime,...
            s_peakTime,...
            v_SucRate);
        %% Save the results 
        str_name = split(str_RecPath,str_Ext);
        str_name = strcat(str_name{1},str_Save);
        c_Channels = {c_Chann{find(v_SucRate)}};
        save(str_name,"c_Channels","s_Srate","c_slope","c_dur","c_end","c_beg","c_delay","c_amp","c_time","v_SucRate")
        fprintf(str_name)   
        fprintf('\n')
    end 
end 