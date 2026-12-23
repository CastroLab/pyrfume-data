%{
This is the script for reproducing Fig.S3 (multiclass decoding)
of the paper titled: Spatiotemporal dynamics of odor representations in the human brain revealed by EEG decoding.
Each sub-section of the script can be run independently.
As data were randomly splitted into test and train set, the results slightly change every time.  

Written by  
Mugihiko KATO
Touhara lab
Grad. Sch. of Agricultural and Life Sciences
University of Tokyo, Tokyo
January 20. 2022
%}

%% Figure.S3; multi-class decoding
%-----------------------%
% subject-wise decoding %
%-----------------------%

clear;clc
BaseDir      = pwd;
addpath(genpath([BaseDir '/Script']))

% pyversion('C:/Users/81907/AppData/Local/Programs/Python/Python39/python.exe'); % python path

SubIDs = {'KM26_s01' 'KM26_s02' 'KM26_s03' 'KM26_s04' 'KM26_s05'...
          'KM26_s06' 'KM26_s08' 'KM26_s09' 'KM32_s01' 'KM32_s02'...
          'KM32_s05' 'KM32_s07' 'KM32_s08' 'KM32_s09' 'KM32_s10'...
          'KM32_s11' 'KM32_s12' 'KM32_s13' 'KM32_s14' 'KM32_s15' 'KM32_s16' 'KM32_s17'};
% parameter settings
cfg.type             = 'odor10_v1';
cfg.times2cal        = [-200 1500];
cfg.nCV              = 60;        % should be specified if CvType = 'holdout'
cfg.TrainRatio       = 0.9;       % should be specified if CvType = 'holdout'
cfg.FeatureWindow    = 20;        % number of time-points after resampling
cfg.DecStepWidth     = 5;         % number of time-points after resampling
cfg.time_resolution  = 100;       % sampling rate after resampling (Hz)
cfg.LambdaCandidates = 2.^linspace(-3,12,6);

np         = py.importlib.import_module('numpy'); % inport python module
param_grid = py.dict(pyargs('C',np.array(cfg.LambdaCandidates)));

foldername = 'multiclass_subjectwise';
mkdir([BaseDir '/Analysis/Decoding/' foldername])

for sub = 1:length(SubIDs)
    % load eeg data
    load([BaseDir '/ProcData/EEG/' SubIDs{sub} '/erp_v1.mat'])
    timesind  = knnsearch(times',[cfg.times2cal(1) - (cfg.FeatureWindow - 1)*1000/cfg.time_resolution;cfg.times2cal(2)]);
    erp       = erp(1:64,timesind(1):timesind(2),:);
    times     = times(timesind(1):timesind(2));

    cfg.erp   = permute(erp,[3,1,2]);
    cfg.log   = log;
    cfg.times = times;

    cfg       = DecodingFormat(cfg);    % cfg.eventIdx
    cfg       = DecodingDownsample(cfg);% temporal downsample
    cfg       = concat_timepoint(cfg);  % concatenate time-point

    y  = nan(size(cfg.erp,1),1);
    for trial = 1:size(cfg.erp,1)
        y(trial)  = find(cfg.eventIdx(trial,:));
    end
    y     = np.array(y);

    confmat = nan(length(cfg.EventLabels),length(cfg.EventLabels),length(cfg.times),cfg.nCV);
    for time = 1:length(cfg.times) 
        x  = mat2ndarray(cfg.erp(:,:,time));
        for cv = 1:cfg.nCV
            % splitting data
            split = py.sklearn.model_selection.train_test_split(x,y,pyargs('test_size',0.1,'stratify',y)); % stratified
            xT = np.squeeze(np.array(split(1))); % Training
            xV = np.squeeze(np.array(split(2))); % Validation
            yT = np.squeeze(np.array(split(3)));
            yV = np.squeeze(np.array(split(4)));

            % scaling
            sc = py.sklearn.preprocessing.MinMaxScaler();
            sc.fit(xT);
            xT_scaled = sc.transform(xT);
            xV_scaled = sc.transform(xV);

            % logistic regression
            logreg              = py.sklearn.linear_model.LogisticRegression(pyargs('max_iter',200,'verbose',0));
            logreg_cv           = py.sklearn.model_selection.GridSearchCV(logreg,param_grid,pyargs('n_jobs',1,'verbose',0));
            logreg_cv.fit(xT_scaled, yT);
            best_param          = py.getattr(logreg_cv,'best_estimator_'); % getattr: get attribute named "best_estimator_"
            Vpred               = best_param.predict(xV_scaled);

            % save confusion matrix
            confmat_tmp         = py.sklearn.metrics.confusion_matrix(yV,Vpred); % confusion matrix
            confmat(:,:,time,cv)= ndarray2mat(confmat_tmp);
        end
    end
    times = round(cfg.times)';
    save([BaseDir '/Analysis/Decoding/' foldername '/' SubIDs{sub} '.mat'],'confmat','times','-v7.3')
end

% save group data
for sub = 1:length(SubIDs)
    load([folder '/' SubIDs{sub} '.mat'])
    if sub == 1
        Confmat = nan(length(EventLabels),length(EventLabels),length(times),length(SubIDs));
    end
       Confmat(:,:,:,sub) = sum(confmat,4);
end
save([folder '/GroupConfmat.mat'], 'Confmat','times', '-v7.3')

%%
%------------------------%
% cross-subject decoding %
%------------------------%
clear;clc
BaseDir      = pwd;
addpath(genpath([BaseDir '/Script']))

% pyversion('C:/Users/81907/AppData/Local/Programs/Python/Python39/python.exe'); % python path

SubIDs = {'KM26_s01' 'KM26_s02' 'KM26_s03' 'KM26_s04' 'KM26_s05'...
          'KM26_s06' 'KM26_s08' 'KM26_s09' 'KM32_s01' 'KM32_s02'...
          'KM32_s05' 'KM32_s07' 'KM32_s08' 'KM32_s09' 'KM32_s10'...
          'KM32_s11' 'KM32_s12' 'KM32_s13' 'KM32_s14' 'KM32_s15' 'KM32_s16' 'KM32_s17'};
% parameter settings
cfg.type             = 'odor10_v1';
cfg.times2cal        = [-200 1500];
cfg.FeatureWindow    = 20;        % number of time-points after resampling
cfg.DecStepWidth     = 5;         % number of time-points after resampling
cfg.time_resolution  = 100;       % sampling rate after resampling (Hz)
cfg.LambdaCandidates = 2.^linspace(-3,12,6);

np         = py.importlib.import_module('numpy'); % inport python module
param_grid = py.dict(pyargs('C',np.array(cfg.LambdaCandidates)));

foldername = 'multiclass_crosssubject';
mkdir([BaseDir '/Analysis/Decoding/' foldername])

% load eeg data
for sub = 1:length(SubIDs)
    load([BaseDir '/ProcData/EEG/' SubIDs{sub} '/erp_v1.mat'])
    timesind  = knnsearch(times',[cfg.times2cal(1) - (cfg.FeatureWindow - 1)*1000/cfg.time_resolution;cfg.times2cal(2)]);
    erp       = erp(1:64,timesind(1):timesind(2),:);
    times     = times(timesind(1):timesind(2));
     
    if sub == 1
        erp_group = erp;
        log_group = log;
        subIdx    = ones(size(erp,3),1);
    else
        erp_group = cat(3,erp_group,erp);
        log_group = cat(1,log_group,log);
        subIdx    = cat(1,subIdx,ones(size(erp,3),1)*sub);
    end
end

cfg.erp   = double(permute(erp_group,[3,1,2]));
cfg.log   = log_group;
cfg.times = times;

cfg       = DecodingFormat(cfg);    % cfg.eventIdx
cfg       = DecodingDownsample(cfg);% temporal downsample
cfg       = concat_timepoint(cfg);  % concatenate time-point

y  = nan(size(cfg.erp,1),1);
for trial = 1:size(cfg.erp,1)
    y(trial)  = find(cfg.eventIdx(trial,:));
end

confmat = nan(length(cfg.EventLabels),length(cfg.EventLabels),length(cfg.times),length(SubIDs));
for time = 1:length(cfg.times)
    x  = cfg.erp(:,:,time);
    for cv = 1:length(SubIDs)
        % splitting data
        valIdx = subIdx == cv; % validation set
        xT = mat2ndarray(x(~valIdx,:));
        xV = mat2ndarray(x(valIdx,:));
        yT = np.array(y(~valIdx));
        yV = np.array(y(valIdx));

        % scaling
        sc = py.sklearn.preprocessing.MinMaxScaler();
        sc.fit(xT);
        xT_scaled = sc.transform(xT);
        xV_scaled = sc.transform(xV);

        % logistic regression
        logreg              = py.sklearn.linear_model.LogisticRegression(pyargs('max_iter',200,'verbose',0));
        logreg_cv           = py.sklearn.model_selection.GridSearchCV(logreg,param_grid,pyargs('n_jobs',1,'verbose',0));
        logreg_cv.fit(xT_scaled, yT);
        best_param          = py.getattr(logreg_cv,'best_estimator_'); % getattr: get attribute named "best_estimator_"
        Vpred               = best_param.predict(xV_scaled);

        % save confusion matrix
        confmat_tmp         = py.sklearn.metrics.confusion_matrix(yV,Vpred); % confusion matrix
        confmat(:,:,time,cv)= ndarray2mat(confmat_tmp);
    end
end
times   = round(cfg.times)';
Confmat = confmat;
save([BaseDir '/Analysis/Decoding/' foldername '/GroupConfmat.mat'],'Confmat','times','-v7.3')

%% Fig.S5
%------------------------------%
% plot time-course of accuracy %
%------------------------------%
clear;clc
BaseDir      = pwd;
addpath(genpath([BaseDir '/Script']))

EventLabels = {'1-2' '1-8' '4-2' '4-6' '7-16' '7-2' '6-10' '6-17' '9-2' '10-8'};
folder      = [BaseDir '/Analysis/Decoding/multiclass_subjectwise2']; % (/multiclass_subjectwise or /multiclass_crosssubject)
load([folder '/GroupConfmat.mat'])

Accs = nan(size(Confmat,4),length(times)); % sub x time
for sub = 1:size(Confmat,4) 
    for time = 1:length(times)
        Accs(sub,time) = sum(diag(Confmat(:,:,time,sub)))/sum(sum(Confmat(:,:,time,sub)))*100;
    end
end

ave     = mean(Accs,1);
se      = std(Accs,0,1)./sqrt(size(Accs,1));
ave_ci  = [ave + 1.96*se;ave - 1.96*se];

[~,p,~,s] = ttest(Accs,10,'Tail','Right');
tval      = s.tstat;

figure 
t1 = floor(times(1)  /100)*100;
t2 = ceil( times(end)/100)*100;

plot([t1,t2],[10,10],':k','LineWidth',1);hold on
plot([0 0],[0 20],'k:','LineWidth',1);hold on

fill([times' flip(times',2) ], [ave_ci(2,:), flip(ave_ci(1,:),2)],...
    [1 0 0], 'EdgeColor', 'none', 'FaceAlpha', 0.5); hold on

axis([t1,t2,30,70])
plot(times,ave, 'r','LineWidth',1);hold on

[p_c,h] = bonf_holm(p);
plotsigline(h,times,'r',8.5,0.01)

xlabel('time (ms)')
ylabel('accuracy (%)')
xlim([times(1) times(end)])
ylim([8 15])
box off

ax           = gca;
ax.FontSize  = 7;
ax.TickDir   = 'out';
ax.LineWidth = 1;
ax.FontName  = 'Arial';

%------------------------------%
%     plot confusion matrix    %
%------------------------------%

plottimeIdx        = 11; % 300 ms
confmat_plot       = sum(Confmat(:,:,plottimeIdx,:),4);
confmat_plot_ratio = confmat_plot./sum(confmat_plot,2)*100;
figure
imagesc(confmat_plot_ratio);hold on
caxis([10 13])
xticklabels(EventLabels)
yticklabels(EventLabels)

