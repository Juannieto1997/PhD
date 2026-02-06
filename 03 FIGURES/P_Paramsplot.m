%% P_Paramsplot

%% Prepare workspace 
clc; close all; clear % clear workspace 
% Paths and File type 
str_FunctPath = 'C:\Users\Juan\Documents\GitHub\PhD\00 FUNCTIONS'; % Folder with functions 
str_Ext = 'Params.mat'; % Extension of the files to search for
str_param = 'c_amp';
% Variables 
s_NameL = 10; % Number of letter in the ID of the files
%% Select Files to use
[str_path]=uigetdir("D:"); % Select directory 
[c_Files] = f_SearchFiles (str_path,str_Ext); % Select the files with the correct extension
%% Separate files according to the slice 
c_names = {c_Files.name};
c_folders = {c_Files.folder};
c_slice = cell(1,length(c_names));
% get all the slices in the files
for idxPat = 1:length(c_names); c_slice{idxPat} = c_names{idxPat}(1:s_NameL); end
c_slice = unique(c_slice);
%% Process each slice
for idxSlice = 1:length(c_slice)
    %%
    str_currSlice = c_slice{idxSlice}; %select current slice
    v_FilesIdx = find(contains(c_names,str_currSlice));
    c_currSlice = {c_names{v_FilesIdx}};
    c_Folder = {c_folders{v_FilesIdx}};
    %% Process each Recording
    c_channs = cell(1,length(c_currSlice));
    c_Data = cell(1,length(c_currSlice));
    v_nChans = zeros(1,length(c_currSlice));
    for idxRec = 1:length(c_currSlice)
        %% Load File
        str_RecPath = fullfile(c_Folder{idxRec},c_currSlice{idxRec});
        try 
            st_rec = load(str_RecPath);
            c_channs{idxRec} = st_rec.c_Channels; 
            c_Data{idxRec} = st_rec.(str_param);
            v_nChans(idxRec) = length(st_rec.c_Channels);
        catch 
            continue
        end 
    end
    %% Identify which channels will be used
    [~,s_leastResp] = min(v_nChans(find(v_nChans))); %Validate non 0 resps
    c_LeasResp = c_channs{s_leastResp};
    v_keep = zeros(1,length(c_LeasResp));
    c_rest = c_channs;
    c_rest(s_leastResp) =[];
    for idxPat = 1:length(c_LeasResp)
        str_currChan = c_LeasResp{idxPat};
        v_contained = zeros(1,length(c_rest));
        for idxrest = 1:length(c_rest)
            v_contained(idxrest) = any(find(contains(c_rest{idxrest},str_currChan)));
        end 
        v_keep(idxPat) = all(v_contained);
    end 
    c_SharedChans = {c_LeasResp{logical(v_keep)}};
    %% Make Figure 
    % Extract data from cell 
    for idxChan = 1:length(c_SharedChans)
        str_currChan = c_SharedChans{idxChan}; 
        c_Plot = cell(1,length(c_channs)); 
        for idxFile = 1:length(c_channs)
            m_temp = c_Data{idxFile}{find(contains(c_channs{idxFile},str_currChan))};
            v_out = isoutlier(m_temp);
            c_Plot{idxFile} = m_temp(~v_out);
            
        end 
        c_labels = split(c_currSlice,str_Ext);

        figure()
        violin(c_Plot,'xlabel',{c_labels{:,:,1}},'FontSize',7)
        xtickangle(90)
        title(str_currSlice)
        set(gcf, 'Units', 'Normalized', 'OuterPosition', [0, 0.04, 1, 0.96]);
        str_SaveName = split(str_param,'_'); 
        str_SaveName =fullfile(c_Folder{idxRec},strcat(str_currSlice,str_SaveName{end},str_currChan,'.png')); 
        saveas(gcf,str_SaveName)
        close all
    end 
end
