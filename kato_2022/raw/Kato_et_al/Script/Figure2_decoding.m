%{
This is the script for reproducing Fig.2B-D (pair-wise decoding)
of the paper titled: Spatiotemporal dynamics of odor representations in the human brain revealed by EEG decoding.
Each sub-section of the script can be run independently.

Written by 
Mugihiko KATO and Toshiki OKUMURA
Touhara lab
Grad. Sch. of Agricultural and Life Sciences
University of Tokyo, Tokyo
January 20. 2022
%}

%% 
%--------------------------------%
% pairwise subject-wise decoding %
%--------------------------------%
clear;clc
BaseDir      = pwd; % directory of 'Kato_et_al'
addpath(genpath([BaseDir '/Script']))

SubIDs = {'KM26_s01' 'KM26_s02' 'KM26_s03' 'KM26_s04' 'KM26_s05'...
          'KM26_s06' 'KM26_s08' 'KM26_s09' 'KM32_s01' 'KM32_s02'...
          'KM32_s05' 'KM32_s07' 'KM32_s08' 'KM32_s09' 'KM32_s10'...
          'KM32_s11' 'KM32_s12' 'KM32_s13' 'KM32_s14' 'KM32_s15' 'KM32_s16' 'KM32_s17'};
% parameter settings
cfg.type             = 'odor10_v1';
cfg.times2cal        = [-200 1500];
cfg.CvType           = 'holdout'; % method for cross-validation 
cfg.nCV              = 60;        % should be specified if CvType = 'holdout'
cfg.TrainRatio       = 0.9;       % should be specified if CvType = 'holdout'
cfg.FeatureWindow    = 20;        % number of time-points after resampling
cfg.DecStepWidth     = 5;         % number of time-points after resampling
cfg.time_resolution  = 100;       % sampling rate after resampling (Hz)
cfg.NormMethod       = 'scale';   % method for normalizing
cfg.LambdaCandidates = 2.^linspace(-15,15,11);
cfg.rand             = 0;         % 1,perfom also randomized training;0, only corect training
cfg.avetest          = 0;

foldername = 'pairwise_subjectwise';
mkdir([BaseDir '/Analysis/Decoding/' foldername])

for sub = 1:length(SubIDs) 
    % load EEG data
    load([BaseDir '/ProcData/EEG/' SubIDs{sub} '/erp_v1.mat'])
    timesind = knnsearch(times',[cfg.times2cal(1) - (cfg.FeatureWindow - 1)*1000/cfg.time_resolution;cfg.times2cal(2)]);
    erp      = erp(1:64,timesind(1):timesind(2),:);
    times    = times(timesind(1):timesind(2));
    
    cfg.erp   = permute(erp,[3,1,2]);
    cfg.log   = log;
    cfg.times = times;

    cfg       = DecodingFormat(cfg);     % cfg.eventIdx
    cfg       = DecodingDownsample(cfg); % temporal downsample
    
    for jj = 1:length(cfg.EventLabels) - 1
        for kk = jj + 1:length(cfg.EventLabels)

            erp_1 = cfg.erp(cfg.eventIdx(:,jj),:,:);
            erp_2 = cfg.erp(cfg.eventIdx(:,kk),:,:);

            % make MVPA structure
            MVPA    = cfg;
            MVPA.x  = cat(1,erp_1,erp_2);
            MVPA.y  = cat(1,-ones(size(erp_1,1),1),ones(size(erp_2,1),1));

            % classification
            MVPA    = DecodingEEG(MVPA);
            
            % save
            mvpa_tmp     = MVPA;
            MVPA         = [];
            MVPA.accs    = mvpa_tmp.accs;
            MVPA.times   = round(mvpa_tmp.times);
            MVPA.lambdas = mvpa_tmp.lambdas; 
            save([BaseDir '/Analysis/Decoding/' foldername '/' SubIDs{sub} '_' cfg.EventLabels{jj} 'vs' cfg.EventLabels{kk} '.mat'],'MVPA','-v7.3')
        end
    end
end

% save group data 
EventLabels = {'1-2' '1-8' '4-2' '4-6' '7-16' '7-2' '6-10' '6-17' '9-2' '10-8'};
folder      = [BaseDir '/Analysis/' foldername]; %enter fofder name

for sub = 1:length(SubIDs) 
    ind = 1;
    for jj = 1:length(EventLabels) - 1
        for kk = 1 + jj:length(EventLabels)
            if exist([folder '/' SubIDs{sub} '_' EventLabels{jj} 'vs' EventLabels{kk} '.mat'],'file')
                load([folder '/' SubIDs{sub} '_' EventLabels{jj} 'vs' EventLabels{kk} '.mat'])
            else
                load([folder '/' SubIDs{sub} '_' EventLabels{kk} 'vs' EventLabels{jj} '.mat'])
            end
            
            if ind == 1 && sub == 1
                Accs        = nan(length(MVPA.times),length(SubIDs),nchoosek(length(EventLabels),2)); 
                TitleLabels = cell(nchoosek(length(EventLabels),2),1);
            end
            if sub == 1
                TitleLabels{ind,1} = [EventLabels{jj} 'vs' EventLabels{kk}];
            end
            accs            = reshape(cell2mat(MVPA.accs), size(Accs,1),length(MVPA.accs));
            Accs(:,sub,ind) = mean(accs,2);
            ind = ind + 1;
        end
    end
end

times = MVPA.times;
save([folder '/GroupAccs.mat'], 'Accs','times','TitleLabels', '-v7.3')

% make brain RDM for tRSA
rdm_brain     = Accs *100;
rdm_brain(rdm_brain <50) = 50;
rdm_brain     = permute(rdm_brain ,[3 1 2]);

save([folder '/rdm_brain.mat'],'rdm_brain','times','-v7.3')

%%
%---------------------------------%
% pairwise cross-subject decoding %
%---------------------------------%
clear;clc
BaseDir      = pwd; % directory of 'Kato_et_al'
addpath(genpath([BaseDir '/Script']))

SubIDs = {'KM26_s01' 'KM26_s02' 'KM26_s03' 'KM26_s04' 'KM26_s05'...
          'KM26_s06' 'KM26_s08' 'KM26_s09' 'KM32_s01' 'KM32_s02'...
          'KM32_s05' 'KM32_s07' 'KM32_s08' 'KM32_s09' 'KM32_s10'...
          'KM32_s11' 'KM32_s12' 'KM32_s13' 'KM32_s14' 'KM32_s15' 'KM32_s16' 'KM32_s17'};
% parameter settings
cfg.type             = 'odor10_v1';
cfg.times2cal        = [-200 1500];
cfg.CvType           = 'LOSO';    % % method for cross-validation 
cfg.FeatureWindow    = 20;        % number of time-points after resampling
cfg.DecStepWidth     = 5;         % number of time-points after resampling
cfg.time_resolution  = 100;       % sampling rate after resampling (Hz)
cfg.NormMethod       = 'scale';   % method for normalizing
cfg.LambdaCandidates = 2.^linspace(-15,15,11);
cfg.rand             = 0;         % 1,perfom also randomized training;0, only corect training 
cfg.avetest          = 0;

foldername = 'pairwise_crosssubject';
mkdir([BaseDir '/Analysis/Decoding/' foldername])

for sub = 1:length(SubIDs)
    % load eeg data
    load([BaseDir '/ProcData/EEG/' SubIDs{sub} '/erp_v1.mat'])
    erp = erp(1:64,:,:); % ch x time x trial
    if sub == 1
        erp_gp = erp;
        log_gp = log;
        subNo  = ones(size(erp,3),1);
    else
        erp_gp = cat(3,erp_gp,erp);
        log_gp = cat(1,log_gp,log);
        subNo  = cat(1,subNo,ones(size(erp,3),1)*sub);
    end
end
timesind = knnsearch(times',[cfg.times2cal(1) - (cfg.FeatureWindow - 1)*1000/cfg.time_resolution;cfg.times2cal(2)]);
times    = times(timesind(1):timesind(2));

cfg.erp   = double(permute(erp_gp(:,timesind(1):timesind(2),:),[3,1,2]));
cfg.log   = log_gp;
cfg.times = times;
clear erp_gp log_gp

cfg = DecodingFormat(cfg);    % cfg.eventIdx
cfg = DecodingDownsample(cfg);% temporal downsample

for jj = 1:length(cfg.EventLabels) - 1
    for kk = jj + 1:length(cfg.EventLabels)

        erp_1 = cfg.erp(cfg.eventIdx(:,jj),:,:);
        erp_2 = cfg.erp(cfg.eventIdx(:,kk),:,:);

        % make MVPA structure
        MVPA           = cfg;
        MVPA.x         = cat(1,erp_1,erp_2);
        MVPA.y         = cat(1,-ones(size(erp_1,1),1),ones(size(erp_2,1),1));
        MVPA.sess_info = cat(1,subNo(cfg.eventIdx(:,jj)),subNo(cfg.eventIdx(:,kk)));
        MVPA.nCV       = length(unique(MVPA.sess_info));
        % classification
        MVPA           = DecodingEEG(MVPA);

        % save
        mvpa_tmp     = MVPA;
        MVPA         = [];
        MVPA.accs    = mvpa_tmp.accs;
        MVPA.times   = round(mvpa_tmp.times);
        MVPA.lambdas = mvpa_tmp.lambdas;
        save([BaseDir '/Analysis/Decoding/' foldername '/' cfg.EventLabels{jj} 'vs' cfg.EventLabels{kk} '.mat'],'mvpa','-v7.3')
    end
end

% save group data   
EventLabels = {'1-2' '1-8' '4-2' '4-6' '7-16' '7-2' '6-10' '6-17' '9-2' '10-8'};
folder      = [BaseDir '/Analysis/Decoding/' foldername]; %enter fofder name
ind = 1;
for jj = 1:length(EventLabels) - 1
    for kk = 1 + jj:length(EventLabels)
        if exist([folder '/' EventLabels{jj} 'vs' EventLabels{kk} '.mat'],'file')
            load([folder '/' EventLabels{jj} 'vs' EventLabels{kk} '.mat'])
        else
            load([folder '/' EventLabels{kk} 'vs' EventLabels{jj} '.mat'])
        end
        if ind == 1
            Accs  = nan(length(MVPA.times),length(MVPA.accs),nchoosek(length(EventLabels),2)); 
            TitleLabels = cell(nchoosek(length(EventLabels),2),1);
        end
        TitleLabels{ind,1} = [EventLabels{jj} 'vs' EventLabels{kk}];
        accs               = reshape(cell2mat(MVPA.accs), size(Accs,1),size(Accs,2));
        Accs(:,:,ind)      = accs;
        ind = ind + 1;
    end
end
times = MVPA.times;
save([folder '/GroupAccs.mat'], 'Accs','times','TitleLabels', '-v7.3')
 
% make brain RDM for tRSA
rdm_brain     = Accs *100;
rdm_brain(rdm_brain <50) = 50;
rdm_brain     = permute(rdm_brain ,[3 1 2]);

save([folder '/rdm_brain.mat'],'rdm_brain','times','-v7.3')
%% plot Fig.2B and C
%------------------------------%
% plot time-course of accuracy %
%------------------------------%

clear;clc
BaseDir      = pwd;
addpath(genpath([BaseDir '/Script']))

folder      = [BaseDir '/Analysis/Decoding/pairwise_subjectwise']; % enter fofder name ('/pairwise_subjectwise' or '/pairwise_crosssubject')
load([folder '/GroupAccs.mat']) % CV x time x sub x comp

accs    = squeeze(mean(Accs,3))'.*100;
ave     = mean(accs,1);
se      = std(accs,0,1)./sqrt(size(accs,1));
ave_ci  = [ave + 1.96*se;ave - 1.96*se];

[~,p,~,s]  = ttest(accs,50,'Tail','right');

figure
t1 = floor(times(1)  /100)*100;
t2 = ceil( times(end)/100)*100;

plot([t1,t2],[50,50],':k','LineWidth',1);hold on
plot([0 0],[30 70],'k:','LineWidth',1);hold on

fill([times flip(times,2) ], [ave_ci(2,:), flip(ave_ci(1,:),2)],...
    [1 0 0], 'EdgeColor', 'none', 'FaceAlpha', 0.5); hold on

axis([t1,t2,30,70])
plot(times,ave, 'r','LineWidth',1);hold on

[p_c,h] = bonf_holm(p);
plotsigline(h,times,'r',47,0.01)

xlabel('time (ms)')
ylabel('accuracy (%)')
xlim([times(1) times(end)])
ylim([45 60])
box off
%% Fig.2D
%----------------%
% plot brain RDM %
%----------------%
clear;clc
BaseDir      = pwd;
addpath(genpath([BaseDir '/Script']))

OdLabel  = {'Ally' 'Fru' 'Cit' 'Lin' 'Van' 'Ace' 'Hex' 'Pin' 'Cyc' '4Pe'};
time2use = [-200 1500]; 
plottp   = [9 13 17 21]; % 200, 400, 600, 800 ms

load([BaseDir '/Analysis/Decoding/pairwise_subjectwise/GroupAccs.mat'])
RDM_subwise  = squeeze(mean(Accs,2))'*100;
load([BaseDir '/Analysis/Decoding/pairwise_crosssubject/GroupAccs.mat'])
RDM_crosssub = squeeze(mean(Accs,2))'*100;

RDM2plot = zeros(length(OdLabel),length(OdLabel));
for tm = 1:length(plottp) % tm = 3 plottp = 10
    figure
    tmp1 = triu(squareform(RDM_subwise(:,plottp(tm))),1);
    tmp2 = tril(squareform(RDM_crosssub(:,plottp(tm))),-1);
    
    RDM2plot                = tmp1 + tmp2;
    RDM2plot(RDM2plot == 0) = NaN;
    h = imagesc(RDM2plot);
    h.AlphaData    = isfinite(RDM2plot); 
    h.Parent.Color = 'k';
    caxis([50 57])
    
    if tm == 1
        xticklabels(OdLabel)
        yticklabels(OdLabel)
        ax = gca;
        ax.FontSize = 7;
    else
        xticklabels([])
        yticklabels([])
    end
    axis square
    ax = gca;
    ax.FontSize = 7;
    ax.LineWidth = 1;
    ax.FontName  = 'Arial';
end


%% 
%-------------------------------------------------------------%
% make null distribution of brain RDM (subject-wise) for tRSA %
%-------------------------------------------------------------%
clear;clc
cd('I:/Kato_et_al2')
BaseDir      = pwd;
addpath(genpath([BaseDir '/Script']))

SubIDs      = {'KM26_s01' 'KM26_s02' 'KM26_s03' 'KM26_s04' 'KM26_s05'...
               'KM26_s06' 'KM26_s08' 'KM26_s09' 'KM32_s01' 'KM32_s02'...
               'KM32_s05' 'KM32_s07' 'KM32_s08' 'KM32_s09' 'KM32_s10'...
               'KM32_s11' 'KM32_s12' 'KM32_s13' 'KM32_s14' 'KM32_s15' 'KM32_s16' 'KM32_s17'};
EventLabels = {'1-2' '1-8' '4-2' '4-6' '7-16' '7-2' '6-10' '6-17' '9-2' '10-8'};
folder      = [BaseDir '/Analysis/Decoding/pairwise_subjectwise']; 
nPerm       = 10000; % number of permutation

for pm = 1:nPerm
    if pm ~= 1,fprintf(1,repmat('\b',1,proc));end
    proc = fprintf(1,'Processing ... %d / %d ',pm,nPerm);
    
    EventLabels_pm = EventLabels(randperm(length(EventLabels)));
    for ii = 1:length(SubIDs)
        ind = 1;
        for jj = 1:length(EventLabels) - 1
            for kk = 1 + jj:length(EventLabels)
                if exist([folder '/' SubIDs{ii} '_' EventLabels_pm{jj} 'vs' EventLabels_pm{kk} '.mat'],'file')
                    load([folder '/' SubIDs{ii} '_' EventLabels_pm{jj} 'vs' EventLabels_pm{kk} '.mat'])
                else
                    load([folder '/' SubIDs{ii} '_' EventLabels_pm{kk} 'vs' EventLabels_pm{jj} '.mat'])
                end
                accs     = reshape(cell2mat(MVPA.accs),[],length(MVPA.accs))' .* 100; % convert to percent
                if ind == 1
                    dist            = mean(accs,1); 
                    dist(dist < 50) = 50;
                else
                    tmp           = mean(accs,1);
                    tmp(tmp < 50) = 50;
                    dist          = cat(1,dist,tmp);
                end
                ind = ind + 1;
            end
        end
        
        if pm == 1 && ii == 1
            rdm_brain = nan(nchoosek(length(EventLabels),2),length(MVPA.times),nPerm,length(SubIDs));
        end
        rdm_brain(:,:,pm,ii) = dist;
    end   
end
rdm_brain = mean(rdm_barin,4); % average across subjects
times     = MVPA.times;
save([folder '/rdm_brain_null.mat'],'rdm_brain','times','-v7.3')

%% 
%--------------------------------------------------------------%
% make null distribution of brain RDM (cross-subject) for tRSA %
%--------------------------------------------------------------%

clear;clc
cd('I:/Kato_et_al')
BaseDir      = pwd;
addpath(genpath([BaseDir '/Script']))

EventLabels = {'1-2' '1-8' '4-2' '4-6' '7-16' '7-2' '6-10' '6-17' '9-2' '10-8'};
nPerm       = 10000; % number of permutation
folder      = [BaseDir '/Decoding_results/pairwise_crosssubject']; %enter fofder name

for pm = 1:nPerm
    if pm ~= 1,fprintf(1,repmat('\b',1,proc));end
    proc = fprintf(1,'Processing ... %d / %d ',pm,nPerm);
    
    EventLabels_pm = EventLabels(randperm(length(EventLabels)));
    ind = 1;
    for jj = 1:length(EventLabels) - 1
        for kk = 1 + jj:length(EventLabels)
            if exist([folder '/' EventLabels_pm{jj} 'vs' EventLabels_pm{kk} '.mat'],'file')
                load([folder '/' EventLabels_pm{jj} 'vs' EventLabels_pm{kk} '.mat'])
            else
                load([folder '/' EventLabels_pm{kk} 'vs' EventLabels_pm{jj} '.mat'])
            end
            accs     = reshape(cell2mat(MVPA.accs),[],length(MVPA.accs))' .* 100; % convert to percent
            if ind == 1
                dist            = mean(accs,1); 
                dist(dist < 50) = 50;
            else
                tmp             = mean(accs,1);
                tmp(tmp < 50)   = 50;
                dist            = cat(1,dist,tmp);
            end
            ind = ind + 1;
        end
    end  
    if pm == 1
        rdm_brain = nan(nchoosek(length(EventLabels),2),length(MVPA.times),nPerm);
    end
    rdm_brain(:,:,pm) = dist;
end

times  = MVPA.times;
save([folder '/rdm_brain_null.mat'],'rdm_brain','times','-v7.3')
