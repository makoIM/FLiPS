function metadata = FLiPS_benchmarkMetadata(DataSetName)
% Read required metadata. Margin is optional; NaN means unspecified.
% Current Folder: SupportPage/src. CSV row number is the legacy ID.
    DataSetName = char(DataSetName);
    assert(FLiPS_isTXTBenchmark(DataSetName),'Unsupported benchmark.');
    file = fullfile('..','data',DataSetName,'meta_data.csv');
    isControl = ~isempty(regexp(DataSetName, '^Controllability_(Amp|Supp|Dynamics)_(shapeGT|attrGT)$', 'once'));
    if isControl
        % Submitted ZIP uses lower-case initial c; support either layout on Linux.
        folder = regexprep(DataSetName,'^Controllability','controllability');
        if ~isfile(file), file = fullfile('..','data',folder,'meta_data.csv'); end
    end
    expected = 32;
    if isControl, expected = 234; end
    if strncmp(DataSetName,'UCR',3), expected = 75; end
    isRealData = any(strcmp(DataSetName,{'mHealth','MIT-BIH-Arr','MIT-BIH-VE'}));
    switch DataSetName
        case 'mHealth', expected = 90;
        case 'MIT-BIH-Arr', expected = 96;
        case 'MIT-BIH-VE', expected = 22;
    end
    metadata = readMetadata(file,expected,isRealData || isControl);
end

function metadata = readMetadata(file,expected,allowZeroWindow)
    assert(isfile(file),'Missing metadata: %s',file);
    lines = regexp(fileread(file),'\r\n|\n|\r','split');
    header = strtrim(lines{1});
    if ~isempty(header) && header(1)==char(65279), header=header(2:end); end
    hasMargin = strcmp(header,'name,Window_size,margin,true_cps');
    assert(hasMargin || strcmp(header,'name,Window_size,true_cps'), ...
        'Unexpected metadata header: %s',file);
    metadata = struct('name',{},'window_length',{},'margin',{},'changePointList',{});
    for k = 2:numel(lines)
        s = strtrim(lines{k});
        if isempty(s), continue; end
        % Split the scalar fields from the bracketed CP list (which may contain commas).
        t = regexp(s,'^(.*),("?\[[0-9, ]*\]"?)$','tokens','once');
        assert(~isempty(t),'Invalid metadata row %d in %s.',k,file);
        v = strsplit(t{1},',','CollapseDelimiters',false);
        assert(numel(v)==2+hasMargin,'Invalid metadata row %d in %s.',k,file);
        name = strtrim(v{1});
        assert(~isempty(regexp(name,'^[A-Za-z0-9_-]+$','once')), ...
            'Invalid name at row %d in %s.',k,file);
        w = str2double(strtrim(v{2}));
        assert(isreal(w) && isfinite(w) && (w>0 || (allowZeroWindow && w==0)) && w==floor(w), ...
            'Invalid Window_size at row %d in %s.',k,file);
        m = NaN;
        if hasMargin
            ms = strtrim(v{3});
            if numel(ms)>=2 && ms(1)=='"' && ms(end)=='"'
                ms = strtrim(ms(2:end-1));
            end
            if ~isempty(ms) && ~strcmpi(ms,'NaN')
                m = str2double(ms);
                assert(isreal(m) && isfinite(m) && m>=0 && m==floor(m), ...
                    'Invalid margin at row %d in %s.',k,file);
            end
        end
        cpstr = t{2};
        if cpstr(1)=='"' && cpstr(end)=='"'
            cpstr = cpstr(2:end-1);
        end
        assert(~isempty(regexp(cpstr,'^\[\s*(?:\d+\s*(?:,\s*\d+\s*)*)?\]$','once')), ...
            'Invalid true_cps at row %d in %s.',k,file);
        cp = double(sscanf(strrep(cpstr(2:end-1),',',' '),'%d'));
        cp = cp(:);
        if isempty(cp), cp = []; end
        assert(all(cp>0) && all(diff(cp)>0), ...
            'Invalid CP order at row %d in %s.',k,file);
        metadata(end+1) = struct('name',name,'window_length',w, ...
            'margin',m,'changePointList',cp); %#ok<AGROW>
    end
    assert(numel(metadata)==expected && numel(unique({metadata.name}))==expected, ...
        'Unexpected number of series or duplicate names in %s.',file);
    % CSV row order is the legacy ID order.
end
