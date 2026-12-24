function cfg = DecodingFormat(cfg)

log  = cfg.log;
switch cfg.type
    case {'odor10_v1'}
        event           = log(:,2);
        eventNo         = unique(event);
        cfg.EventLabels = {'1-2' '1-8' '4-2' '4-6' '7-16' '7-2' '6-10' '6-17' '9-2' '10-8'};
end

for ii = 1:length(eventNo)
    eventIdx_tmp = event == eventNo(ii);
    if ii == 1
        eventIdx = eventIdx_tmp;
    else
        eventIdx = cat(2,eventIdx,eventIdx_tmp);
    end
end
cfg.eventIdx = eventIdx;
end




