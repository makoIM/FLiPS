function Prepare_Upsampling(dataDir, outputDir, datasetName)
% Reproduce the linear interpolation protocol in Data_FLOSS_19.m.
% Current Folder: SupportPage/src_prepareData.
% Prepare_Upsampling('../data','../data'); % all ten datasets
% Prepare_Upsampling('../data','../data','FLOSS_up4'); % one dataset
% The suffix is the number of inserted samples, not the sampling factor.
% MATLAB only. Existing output datasets are never overwritten.
    if nargin < 1, dataDir = '../data'; end
    if nargin < 2, outputDir = dataDir; end
    if nargin < 3, datasetName = "all"; end
    dataDir=char(dataDir); outputDir=char(outputDir);
    sets={'FLOSS_up4','FLOSS_up9','FLOSS_up14','FLOSS_up19','FLOSS_up24', ...
          'UCR_up4','UCR_up9','UCR_up14','UCR_up19','UCR_up24'};
    datasetName=string(datasetName);
    assert(isscalar(datasetName) && ~ismissing(datasetName),'Invalid dataset.');
    if ~strcmpi(datasetName,"all")
        assert(any(strcmp(sets,char(datasetName))),'Invalid upsampling dataset.');
        sets={char(datasetName)};
    end
    if ~isfolder(outputDir), mkdir(outputDir); end
    for i=1:numel(sets)
        dst=fullfile(outputDir,sets{i});
        assert(~isfolder(dst) && ~isfile(dst),'Output exists: %s',dst);
    end
    stage=tempname(outputDir); mkdir(stage);
    clean=onCleanup(@() rmdir(stage,'s')); %#ok<NASGU>
    total=0; totalSeries=0;
    for j=1:numel(sets)
        ds=sets{j};
        tok=regexp(ds,'^(FLOSS|UCR)_up(4|9|14|19|24)$','tokens','once');
        b=tok{1}; k=str2double(tok{2})+1;
        source=fullfile(dataDir,b);
        expected=32; if strcmp(b,'UCR'), expected=75; end
        rows=readMetadata(fullfile(source,'meta_data.csv'),expected);
        dst=fullfile(stage,ds); mkdir(dst);
        fid=fopen(fullfile(dst,'meta_data.csv'),'wb');
        assert(fid>=0,'Cannot create metadata: %s',dst);
        closeMeta=onCleanup(@() fclose(fid));
        fprintf(fid,'name,Window_size,margin,true_cps\r\n');
        for i=1:numel(rows)
            row=rows(i);
            fn=fullfile(source,[row.name,'.txt']);
            [x,n,err]=sscanf(fileread(fn),'%f');
            assert(n>0 && isempty(err) && all(isfinite(x)),'Invalid series: %s',fn);
            x=double(x(:));
            assert(all(row.changePointList<n),'GT outside original series: %s',fn);
            % Preserve the exact legacy MATLAB interpolation expression.
            if n<=1
                y=x;
            else
                t=(1:n).';
                ti=(1:1/k:n).';
                y=interp1(t,x,ti,"linear");
            end
            Nnew=k*(n-1)+1;
            assert(numel(y)==Nnew && all(isfinite(y)), 'Invalid interpolation: %s',fn);
            gt=(row.changePointList(:)-1)*k+1;
            assert(all(diff(gt)>0) && all(gt<Nnew),'Invalid mapped GT: %s',fn);
            % Original upsampling protocol uses the NEW series length.
            margin=floor(Nnew*0.01);
            win=round(row.window_length*(Nnew/n));
            writeSeries(fullfile(dst,[row.name,'.txt']),y);
            cpstr=sprintf('%d,',gt);
            if ~isempty(cpstr), cpstr(end)=[]; end
            fprintf(fid,'%s,%d,%d,"[%s]"\r\n',row.name,win,margin,cpstr);
            total=total+Nnew; totalSeries=totalSeries+1;
        end
        clear closeMeta;
        fprintf('%s: %d series staged (sampling factor %d)\n',ds,numel(rows),k);
    end
    for j=1:numel(sets)
        name=sets{j}; dst=fullfile(outputDir,name);
        assert(~isfolder(dst) && ~isfile(dst),'Output exists: %s',dst);
        [ok,msg]=movefile(fullfile(stage,name),dst);
        assert(ok,'%s',msg);
    end
    fprintf('Upsampling preparation completed: %d series, %d samples.\n',totalSeries,total);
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
