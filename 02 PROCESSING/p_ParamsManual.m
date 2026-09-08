%% Initialize Variables
clc;close all; clear;
addpath 'C:\Users\Juan\Documents\GitHub\PhD\FUNCTIONS'
% Variables for files
% Select folder using explorer
[str_path]=uigetdir("D:");
% get all folders ending with "RawData.mat"
% Extetion to look for
str_ext = 'CutSegments.mat';
[c_Files] = f_SearchFiles (str_path,str_ext);
s_Cutoff = 14;
for idx = 227:length(c_Files)
    str_currFile = c_Files(idx).name; 
    str_currFolder = c_Files(idx).folder;
    fprintf(strcat('Current File: ',str_currFile,'\n'));
    load(fullfile(str_currFolder,str_currFile))
    
    c_channels = st_header.ChannOrder;
    
    str_chann = 'D7' ;
    idxChan = find(contains(c_channels,str_chann),1);

    m_data = c_cut{idxChan,1};
    s_size = size(m_data);
    v_mean = mean(m_data);
    v_time = ((0:s_size(2)-1)/(s_SRate/1000))-10;

    v_times = c_cut{idxChan,2};
    v_prf = diff(sort(v_times))/s_SRate;

    plot(v_time,v_mean)
    xlim([-10 300])

    v_Alfp = [2 40]; 
    v_baseline = [40 45];
    b_pos = true;

    b_Alp = logical((v_time>v_Alfp(1)) .* (v_time < v_Alfp(2)));
    b_Baseline = logical((v_time>v_baseline(1)) .* (v_time < v_baseline(2)));
    
    v_currA = zeros(1,s_size(1));
    v_currT = zeros(1,s_size(1));

    for idxStim = 1:s_size(1)
        v_currData = m_data(idxStim,:);
        v_max = v_currData(b_Alp);
        v_timeMax = v_time(b_Alp);
        s_min = mean(v_currData(b_Baseline));
        if b_pos
            [s_A,s_Idx] = max(v_max); 
        else 
            [s_A,s_Idx] = min(v_max);
        end 
        v_currA(idxStim) = s_A - s_min;
        v_DataBaseline = v_currData(find(v_time == v_timeMax(s_Idx)):end);
        v_timeBaseline = v_time(find(v_time == v_timeMax(s_Idx)):end);
        m_cross=f_zeroCross(v_DataBaseline-s_min);
        if isempty(m_cross)
            continue
        end 
        v_currT(idxStim) = v_timeBaseline(m_cross(1,1));
    end 
    
    v_currA = abs(v_currA)';
    v_currT = v_currT';

    b_remove = v_currT==0;
    v_currA(b_remove) = [];
    v_currT(b_remove) = [];
    s_Alfp = mean(v_currA(v_currA>=s_Cutoff));
    s_Tlfp = mean(v_currT(v_currA>=s_Cutoff));



    fprintf(strcat('PRF = ',num2str(mode(v_prf)),' (s) \n'))
    fprintf(strcat('ALFP = ',num2str(s_Alfp),' (uV) \n'))
    fprintf(strcat('TLFP = ',num2str(s_Tlfp),' (ms) \n'))
    fprintf(strcat('N = ',num2str(length(v_currA)),' (uV) \n'))
    fprintf(strcat('NRESP = ',num2str(sum(v_currA>=s_Cutoff)),' (uV) \n'))


end 
