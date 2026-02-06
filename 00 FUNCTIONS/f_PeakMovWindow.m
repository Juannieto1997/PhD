function v_peaks = f_PeakMovWindow (v_Channel,s_SampleRate,s_WinSize,s_threshold,s_IPI,s_ValWin)
%% f_PeakMovWindow
% Function to detect the peaks in a vector using a moving window without
% overlap 
% INPUTS: 
% v_Channel = Channerl for the peak detection 
% s_SampleRate = Sample rate of the data 
% s_WinSize = size for the window in s 
% s_threshold = number of standard deviations tu use in the peak detection
        % threshold 
% s_IPI = Time interval between pulses 
% s_ValWin = window size for the peak validation
% OUTPUT: 
% v_peaks = detected peaks in each window
%% prepare variables for analysis 
s_wimSamp = floor(s_WinSize*s_SampleRate); % Set the window as an integer in samples 
s_len = length(v_Channel); % lengt of the data
v_FiltFreq = [40 60];
s_NP = ceil(s_WinSize/s_IPI);
v_peaks = [];
%% prepare dedata 
v_Filter = f_FFTfilt (v_Channel,s_SampleRate,v_FiltFreq); % filter data
v_diff = diff(v_Filter); % Differentiate the signal
%v_cuad = v_diff.^2; % elevate to the square the data 
v_cuad = abs(v_Filter);
%% cut data for peak detection 
s_mod = mod(length(v_cuad),s_wimSamp); 
v_lastWin = v_cuad(end-s_mod:end);
v_data = v_cuad(1:end-s_mod);
m_data = reshape(v_data,[s_wimSamp,floor(length(v_data)/s_wimSamp)])';
%% Detect peaks in each window 
for idxwin = 1:size(m_data,1)
    v_currData = m_data(idxwin,:);
    s_STD = std(v_currData); 
    s_mean = mean(v_currData);
    s_Threshold = s_mean + (s_STD*s_threshold); 
    [~,v_locs] = findpeaks(v_currData,'MinPeakHeight',s_Threshold,'MinPeakDistance',s_WinSize,'NPeaks',s_NP); 
    v_peaks =[v_peaks,v_locs + ((idxwin-1)*s_wimSamp)]; 
end 
% Detect the peaks in the last part of the signal 
v_currData = v_lastWin;
s_STD = std(v_currData);
s_mean = mean(v_currData);
s_Threshold = s_mean + (s_STD*s_threshold);
[~,v_locs] = findpeaks(v_currData,'MinPeakHeight',s_Threshold,'MinPeakDistance',s_WinSize,'NPeaks',s_NP);
v_peaks =[v_peaks,v_locs + (idxwin*s_wimSamp)];
%% Peak position Validation 
v_cuad = v_Channel.^2; % Square the raw data to its square. 
s_ValSamp = ceil((s_ValWin*s_SampleRate)/2); % Define the window for validation
for idxPeak = 1:length(v_peaks)
    s_currPeak = v_peaks(idxPeak);
    % Define the window to validate 
    v_stop = [s_currPeak-s_ValSamp,s_currPeak+s_ValSamp];
    if v_stop(1)<=0
        v_stop(1) = 1;
    end 
    if v_stop(2) > length(v_cuad)
        v_stop(2) = length(v_cuad);
    end 
    v_currWin = v_cuad(v_stop(1):v_stop(2)); % Window to validate peaks
    % Adjust the max acording to the raw data 
    [~,s_maxIdx] = max(v_currWin);
    v_peaks(idxPeak) = v_stop(1) + s_maxIdx-1;
end 