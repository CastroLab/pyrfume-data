
function out = main_processing(BaseDir,SubIDs, prep_type)
% 1. Lowcut filter
% 2. epoch 
% 3. Remove bad channel (detected by PREP)
% 4. Subtract bad ICs
% 5. Baseline correction
% 6. Interpolate removed bad channel
% 7. temporal down-sampling 

LowcutFreq    = 0.2;        % cut off frequency = 0.1 Hz.
HighcutFreq   = 30;         
EpochRange    = [-2.2 3.2]; % sec
Trigger       = [2 3 6 7 9 10 16 17 21 22];
EventCodes    = Trigger + 65280; % Trigger(Channle Number)
PotCriteria   = 80;         % Criteria of potential (μV) 
RejectRange   = [-0.5 1.5]; % sec
BaseRange     = [-500 0];
SampRate      = [2048 500]; % [Orogimal rate, new rate]

for sub = 1:length(SubIDs)
    % load PREPed data
    load([BaseDir '/ProcData/EEG/' SubIDs{sub} '/prep/postPREP'],'EEG')
    % Lowcut filter
    EEG = pop_eegfiltnew(EEG,LowcutFreq);
    EEG = eeg_checkset( EEG );
    % Epoching
    EEG.EventCodes  = EventCodes;
    EEG             = pop_epoch( EEG, num2cell(EEG.EventCodes), EpochRange);
    EEG             = eeg_checkset( EEG );
    EEG_AllCh       = EEG; % Low cut, epoching
    
    % Remove bad channel
    InvalidCh       = unique(EEG.InterpChbyPREP);
    EEG             = pop_select(EEG,'nochannel',InvalidCh);
    EEG             = eeg_checkset( EEG );
    % Copy the results of ICA-MARA
    load([BaseDir '/ProcData/EEG/' SubIDs{sub} '/prep/postMARA'],'EEG_MARA') % load EEG_MARA
    
    EEG.icasphere                = EEG_MARA.icasphere;
    EEG.icaweights               = EEG_MARA.icaweights;
    EEG                          = eeg_checkset( EEG );
    EEG.reject.gcompreject       = double(EEG_MARA.reject.MARAinfo.posterior_artefactprob > 0.9); % Threshold of MARA probabiliry: 90%
    % Subtract IC component
    components = find(EEG.reject.gcompreject == 1);
    EEGtmp     = pop_subcomp(EEG,components,0);
    % Insert zero to removed channels 
    for ii = 1:length(InvalidCh)
        ch          = InvalidCh(ii);
        EEGtmp.data = cat(1,EEGtmp.data(1:ch - 1,:,:),zeros(1,size(EEGtmp.data,2),size(EEGtmp.data,3)),EEGtmp.data(ch:end,:,:));
    end
    EEG      = EEG_AllCh;
    EEG.data = EEGtmp.data;
    EEG      = eeg_checkset( EEG );
    
    % Bad channel interpolation
    EEG      = eeg_interp(EEG,InvalidCh,'spherical');
    % Baseline correction
    EEG      = pop_rmbase(EEG, BaseRange);
    
    % Low-pass filter
    EEG = pop_eegfiltnew(EEG,0,HighcutFreq);
    EEG = eeg_checkset( EEG );
    
    % Downsampling
    EEG = pop_resample(EEG,SampRate(2));
    EEG = eeg_checkset( EEG );
    
    %  convert to average reference
    EEG = pop_reref( EEG, [], 'keepref', 'on' ,'exclude', [65:70]);
    EEG = eeg_checkset( EEG );
    
    % Bad channel detection
    tmp1                                               = pop_eegthresh(EEG,1,[1:64 69 70],PotCriteria * (-1),PotCriteria,RejectRange(1),RejectRange(2),0,0);
    EEG.BadTrial.(['EachCh_abs' num2str(PotCriteria)]) = tmp1.reject.rejthreshE;
    
    % Eye blink detection
    tmp                        = EEG;
    tmp.data(67,:,:)           = tmp.data(67,:,:) - tmp.data(68,:,:);
    tmp1                       = pop_eegthresh(tmp,1,67 ,-100,100,RejectRange(1),RejectRange(2),0,0);% blink
    EEG.BadTrial.Blink_abs100  = tmp1.reject.rejthresh;
    
    save([BaseDir '/ProcData/EEG/' SubIDs{sub} '/prep/PreprocessedData_' prep_type ],'EEG')
end
end