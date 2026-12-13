function file = FLiPS_experimentFile(kind,DataName,setting,value)
% Relative result path (also used by the verification manifest).
% Preserve the historical parameter ordering for PV configurations.
    ds=char(DataName); kind=string(kind); setting=string(setting);
    base=regexp(ds,'^(FLOSS|UCR)','match','once');
    assert(~isempty(base),'Unsupported experiment dataset: %s',ds);
    switch kind
        case "ablation"
            assert(any(setting==["Adaptive (FLiPS)","Fixed-median","Global"]), ...
                'Unknown ablation scope.');
            assert(~isempty(regexp(ds,'^(FLOSS|UCR)([2-5]|_up(4|9|14|19|24))?$','once')), ...
                'Unsupported ablation dataset.');
            family='Repeat';
            if contains(ds,'_up'), family='upsampling'; end
            file=fullfile('ablation',family,base,ds,[char(setting),'.csv']);
        case "sensitivity"
            assert(~isempty(regexp(ds,'^(FLOSS|UCR)([2-5]|_up(4|9|14|19|24)|_noise(0\.5|1|2|3|4|5|10))?$','once')), ...
                'Unsupported sensitivity dataset.');
            validateattributes(value,{'numeric'},{'vector','real','finite','integer','nonempty'});
            switch setting
                case "LNNS"
                    validateattributes(value,{'numeric'},{'scalar','positive'});
                    folder='LNNS'; label=sprintf('%d',value);
                case "Poly"
                    validateattributes(value,{'numeric'},{'scalar','positive'});
                    folder='PolyDim'; label=sprintf('%d',value);
                case "PVnumber"
                    assert(all(ismember(value,[-4,-2,2,4])) && ...
                        numel(unique(value))==numel(value),'Invalid PV configuration.');
                    folder='PVnumber';
                    label=strtrim(sprintf('%d ',value));
                    if numel(value)>1, label=['(',label,')']; end
                otherwise
                    error('Unknown sensitivity type: %s',setting);
            end
            if strcmp(ds,base)
                file=fullfile('sensitivity',folder,base,['FLiPS_',label,'.csv']);
            else
                file=fullfile('sensitivity',folder,base,ds,['FLiPS_',label,'.csv']);
            end
        otherwise
            error('Unknown experiment type.');
    end
end
