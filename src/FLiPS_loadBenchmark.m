function Dataset = FLiPS_loadBenchmark(DataSetName, row, id)
% Construct the fields required by the submitted FLiPS implementation.
% The raw data and all numerical fields are double, as in the original MAT.
    DataSetName = char(DataSetName);
    file_name = [row.name,'.txt'];
    file = fullfile('..','data',DataSetName,file_name);
    if ~isempty(regexp(DataSetName, '^Controllability_(Amp|Supp|Dynamics)_(shapeGT|attrGT)$', 'once')) && ~isfile(file)
        folder = regexprep(DataSetName,'^Controllability','controllability');
        % The submitted data are nested, with lower-case initial c.
        candidates = {fullfile('..','data',folder,file_name), ...
            fullfile('..','data',DataSetName,DataSetName,file_name), ...
            fullfile('..','data',DataSetName,folder,file_name), ...
            fullfile('..','data',folder,DataSetName,file_name), ...
            fullfile('..','data',folder,folder,file_name)};
        for k = 1:numel(candidates)
            if isfile(candidates{k}), file = candidates{k}; break; end
        end
    end
    assert(isfile(file),'Missing benchmark series: %s',file);
    [data, count, errmsg, nextindex] = sscanf(fileread(file),'%f'); %#ok<ASGLU>
    assert(count>0 && all(isfinite(data)), 'Invalid time series: %s',file);
    assert(isempty(errmsg),'Cannot parse time series: %s (%s)',file,errmsg);
    data = double(data(:));
    % The metadata value takes precedence; missing margin defaults to 1%.
    margin = floor(numel(data)/100);
    if isfield(row,'margin') && ~isempty(row.margin)
        m = row.margin;
        assert(isnumeric(m) && isscalar(m) && isreal(m), 'Invalid margin: %s',file);
        if ~isnan(m)
            assert(isfinite(m) && m>=0 && m==floor(m), 'Invalid margin: %s',file);
            margin = m;
        end
    end
    assert(all(row.changePointList<numel(data)), 'GT outside series: %s',file);
    Dataset = struct('data',data,'id',double(id),'id_str',sprintf('%02d',id), ...
        'dataset',DataSetName,'name',row.name,'file_name',file_name, ...
        'window_length',row.window_length,'changePointList',row.changePointList, ...
        'margin',margin);
end
