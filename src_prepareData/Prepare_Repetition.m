function Prepare_Repetition(dataDir, outputDir)
% Recreate the original repetition experiment from prepared TXT benchmarks.
% Current Folder: SupportPage/src_prepareData
% Prepare_Repetition('../data','../data');
% MATLAB only. Does not overwrite existing datasets.
    if nargin < 1, dataDir = '../data'; end
    if nargin < 2, outputDir = dataDir; end
    dataDir = char(dataDir); outputDir = char(outputDir);
    groups = {'FLOSS','UCR'};
    counts = [32,75];
    if ~isfolder(outputDir), mkdir(outputDir); end
    for b = 1:2
        for k = 2:5
            dst = fullfile(outputDir,[groups{b},num2str(k)]);
            assert(~isfolder(dst) && ~isfile(dst), 'Output exists: %s',dst);
        end
    end
    stage = tempname(outputDir); mkdir(stage);
    clean = onCleanup(@() rmdir(stage,'s')); %#ok<NASGU>
    total = 0;
    for b = 1:2
        ds = groups{b};
        source = fullfile(dataDir,ds);
        rows = readMetadata(fullfile(source,'meta_data.csv'),counts(b));
        for k = 2:5
            dst = fullfile(stage,[ds,num2str(k)]);
            mkdir(dst);
            fid = fopen(fullfile(dst,'meta_data.csv'),'wb');
            assert(fid>=0,'Cannot create metadata: %s',dst);
            closeMeta = onCleanup(@() fclose(fid));
            fprintf(fid,'name,Window_size,margin,true_cps\r\n');
            for i = 1:numel(rows)
                row = rows(i);
                fn = fullfile(source,[row.name,'.txt']);
                [x,n,err] = sscanf(fileread(fn),'%f');
                assert(n>0 && isempty(err) && all(isfinite(x)),'Invalid series: %s',fn);
                x = double(x(:));
                % Retain the effective Original margin, including a specified zero.
                margin = row.margin;
                if isnan(margin), margin = floor(n/100); end
                assert(all(row.changePointList<n),'GT outside original series: %s',fn);
                y = repmat(x,k,1);
                % Legacy rule: no seam labels for a series with no original CP.
                gt = row.changePointList;
                if ~isempty(gt)
                    for j = 1:k-1
                        gt = [gt; j*n; j*n+row.changePointList]; %#ok<AGROW>
                    end
                end
                assert(all(diff(gt)>0) && all(gt<k*n),'Invalid repeated GT: %s',fn);
                writeSeries(fullfile(dst,[row.name,'.txt']),y);
                cpstr = sprintf('%d,',gt);
                if ~isempty(cpstr), cpstr(end)=[]; end
                fprintf(fid,'%s,%d,%d,"[%s]"\r\n',row.name,row.window_length,margin,cpstr);
                total = total+numel(y);
            end
            clear closeMeta;
            fprintf('%s%d: %d series staged\n',ds,k,numel(rows));
        end
    end
    for b = 1:2
        for k = 2:5
            name = [groups{b},num2str(k)];
            dst = fullfile(outputDir,name);
            assert(~isfolder(dst) && ~isfile(dst),'Output exists: %s',dst);
            [ok,msg] = movefile(fullfile(stage,name),dst);
            assert(ok,'%s',msg);
        end
    end
    fprintf('Repetition preparation completed: 428 series, %d samples.\n',total);
end

function metadata = readMetadata(file,expected)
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
        assert(isreal(w) && isfinite(w) && w>0 && w==floor(w), ...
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

function writeSeries(file,x)
    fid = fopen(file,'w');
    assert(fid>=0,'Cannot write: %s',file);
    clean = onCleanup(@() fclose(fid)); %#ok<NASGU>
    fprintf(fid,'%.17g\n',x);
end
