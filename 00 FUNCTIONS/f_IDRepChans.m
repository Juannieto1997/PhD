function c_SharedChans = f_IDRepChans(v_nChans,c_channs)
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