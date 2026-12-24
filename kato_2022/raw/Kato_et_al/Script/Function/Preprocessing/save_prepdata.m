function out = save_prepdata(BaseDir,SubIDs,prep_type)
% save group data in .mat file

rej_type = 'v1'; 
nEvent = 10;
ChNum = [2 3 6 7 9 10 16 17 21 22];

for sub = 1:length(SubIDs)
    load([BaseDir '/ProcData/EEG/' SubIDs{sub} '/prep/PreprocessedData_' prep_type '.mat'],'EEG')
    
    erp_tmp  = EEG.data;
    times    = EEG.times;
    rej      = EEG.BadTrial;
    log_tmp  = EEG.log;
    
    % the trials whose RT were NaN (no response) were regarded as 0 (did not sense odors)
    ind_i            = isnan(log_tmp(:,4));
    log_tmp(ind_i,3) = 0;
    
    % for decoding analysis
    switch rej_type
        case {'v1'}
            rejIdx = log_tmp(:,3) == 0 |rej.Blink_abs100';
    end
    erp   = erp_tmp(:,:,~rejIdx);
    log   = log_tmp(~rejIdx,:);
    times = times - 60; % correct PID delay
    save([BaseDir '/ProcData/EEG/' SubIDs{sub} '/' prep_type '_' rej_type],'erp','times','log','-v7.3')
    
    % averaging across trials for plotting ERP waveforms and source-level analysis
    erp = nan(70,length(times),nEvent); % ch x time x sub x cond
  
    for event = 1:nEvent
        Idx     = log_tmp(:,2) == ChNum(event);
        rej_ch  = rej.EachCh_abs80(:,Idx);
        rej_blk = rej.Blink_abs100(Idx);
        data    = erp_tmp(1:70,:,Idx);
        % remove trials containing artifact
        for ch = 1:70
            erp(ch,:,event) = mean(data(ch,:,~rej_ch(ch,:) & ~rej_blk),3,'omitnan'); % ch x time x sub x cond
        end
    end
    save([BaseDir '/ProcData/EEG/' SubIDs{sub} '/' prep_type '_ave'],'erp','times','-v7.3')
end
end