%% prepare workspace 
clc; close all; clear; 
% Add functions folder
str_function = 'C:\Users\Juan\Documents\GitHub\PhD\00 FUNCTIONS'; 
addpath(str_function)
% select folder to analyze. 
str_Folder = uigetdir("D:\Figures\");
% Search for files in the folder 
str_ext = 'Params.mat';
[st_files] = f_SearchFiles (str_Folder,str_ext);
% Initialize variables 
v_minDelay = zeros(1,length(st_files));
c_minDelay = cell(1,length(st_files));
v_maxAmp= zeros(1,length(st_files)); 
c_maxAmp = cell(1,length(st_files));
c_names = {st_files.name}; 
%%  Identify channels to analyse 
for idxFile = 1:length(st_files)
    f_Promsg(idxFile,length(st_files))
    
    % Select current file 
    str_currFolder = st_files(idxFile).folder;
    str_name = st_files(idxFile).name; 
    str_FullName = fullfile(str_currFolder,str_name);
    
    % load data 
    try 
        load(str_FullName)
    catch
        str_errMsg = strcat('Could not load file ',str_name,'\n Skipping to next \n'); 
        fprintf(str_errMsg)
        continue 
    end 
    %% Identify channels of interest 
    % fist channel to responde 
    v_mean = zeros(1,length(c_delay));
    for idxchann = 1:length(v_mean)
        v_mean(idxchann) = mean(c_delay{idxchann}); 
    end 
    v_mean = v_mean(v_mean>3);
    chanmin = c_Channels(v_mean>3);
    [~,v_minDelay(idxFile)] = min(v_mean);
    c_minDelay{idxFile} = chanmin{v_minDelay(idxFile)};
    % Maximun amplitude 
    v_mean = zeros(1,length(c_amp));
    for idxchann = 1:length(v_mean)
        v_mean(idxchann) = mean(c_delay{idxchann}); 
    end 
    [~,v_maxAmp(idxFile)] = max(v_mean);
     c_maxAmp{idxFile} = c_Channels{v_maxAmp(idxFile)};
    
end 

table (c_names',c_maxAmp',c_minDelay')