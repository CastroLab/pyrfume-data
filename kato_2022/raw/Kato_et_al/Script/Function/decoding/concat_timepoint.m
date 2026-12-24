function cfg = concat_timepoint(cfg)

times_tmp = cfg.times;
erp_tmp   = cfg.erp;

for ii = 1:cfg.FeatureWindow
    if ii == 1
        tmp = erp_tmp;
    else
        tmp = cat(2,tmp,circshift(erp_tmp,-ii + 1,3));
    end
end
tmp(:,:,1:cfg.FeatureWindow - 1)    = [];
erp_tmp                             = tmp(:,:,1:cfg.DecStepWidth:end);clear tmp
times_tmp(1:cfg.FeatureWindow - 1)  = [];
times_tmp                           = times_tmp(1:cfg.DecStepWidth:end);

cfg.erp   = erp_tmp;
cfg.times = times_tmp;
end


