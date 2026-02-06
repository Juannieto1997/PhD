clc;close all; clear;
addpath 'C:\Users\Juan\Documents\GitHub\PhD\FUNCTIONS'
% Variables for files
% Select folder using explorer
[str_path]=uigetdir("D:")
% get all folders ending with "RawData.mat"
% Extetion to look for
str_ext = 'RawData.mat';
str_Cut = 'CutSegments.mat';
[c_Raw] = f_SearchFiles (str_path,str_ext);
[c_Seg] = f_SearchFiles (str_path,str_Cut);
% Params for cuting 
str_type = 'vector';
v_cutl = [0.01 0.2];
 


for idx = 2:length(c_Raw)
    % Load Raw Data 
    load(fullfile(c_Raw(idx).folder,c_Raw(idx).name))
    str_FileName = fullfile(c_Seg(idx).folder,c_Seg(idx).name); 
    load(str_FileName)

    s_size = size(m_Data);
    for idxChan = 1:s_size(1)
         v_data = m_Data(idxChan,:);
        [c_cut{idxChan,1},c_cut{idxChan,2}] = ...
            f_CutData (v_data,s_SampRate,v_cutl*s_SampRate,str_type,c_cut{idxChan,2})
    end 
    save(str_FileName,'c_cut','s_SRate','st_header','-v7.3')
end 
%%
plot(m_Data(1,:))
hold on 
xline(c_cut{1,2})