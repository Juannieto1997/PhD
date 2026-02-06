str_chann = 'H2';

s_idxStim =2; 

idxChan = find(contains(c_Channels,str_chann));
idxChan= idxChan(end);
v_AmpTime = c_time{idxChan}; 
s_amp = v_AmpTime(s_idxStim);
v_Beg = c_beg{idxChan};
s_Beg= v_Beg(s_idxStim);
v_End = c_end{idxChan}; 
s_End = v_End(s_idxStim);

idxChan = find(contains(stru_Header.ChannOrder,str_chann));
idxChan= idxChan(end);
m_data = c_cut{idxChan,1};


v_Data = m_data(s_idxStim,:); 
v_time = 0:length(v_Data)-1; 
v_time = (v_time/s_Srate)*1000;

figure()

plot(v_time,v_Data)
hold on 
xline(s_amp,color='k',LineWidth=2)
xline(s_Beg,color='g',LineWidth=2)
xline(s_End,color='r',LineWidth=2)

xlabel('Time (ms)','FontSize',24)
ylabel('Amplitude (uV)',FontSize=24)

legend({'Raw Data','Max Point','Begining of eFP','End of eFP'})

xlim([v_time(1),60])