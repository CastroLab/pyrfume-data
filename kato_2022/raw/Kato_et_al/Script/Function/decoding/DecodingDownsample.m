function cfg = DecodingDownsample(cfg)

% time info
t1       = cfg.times(1);
t2       = cfg.times(end);
new_rate = cfg.time_resolution; % Hz
old_rate = 500; % Hz

% downsample data
cfg.erp    = resample(cfg.erp,new_rate,old_rate,'Dimension',3);
cfg.times  = t1:1000/new_rate:t2;
end
