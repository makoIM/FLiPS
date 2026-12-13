function Prepare_Noise(dataDir, deltaDir, outputDir)
% Prepare_Noise  Reconstruct the archived FLiPS noisy benchmarks in MATLAB.
% Run from SupportPage/src_prepareData, after Prepare_Benchmarks:
%   Prepare_Noise('../data','../noise_delta','../data');
% Uses the existing FLiPS-noise-delta-v1 manifest and binary differences.
% No Python, external commands, or additional MATLAB toolboxes are needed.
% Requires MATLAB with its standard JVM (for SHA-256) and jsondecode.
% Original files and existing output folders are never overwritten.

    if nargin ~= 3
        error('Usage: Prepare_Noise(dataDir, deltaDir, outputDir)');
    end
    dataDir = char(dataDir); deltaDir = char(deltaDir); outputDir = char(outputDir);
    assert(usejava('jvm'), 'Start MATLAB with its standard JVM for SHA-256 verification.');
    manifestFile = fullfile(deltaDir,'manifest.json');
    assert(exist(manifestFile,'file')==2, 'Missing manifest: %s',manifestFile);
    doc = jsondecode(fileread(manifestFile));
    assert(strcmp(doc.format,'FLiPS-noise-delta-v1'), 'Unsupported delta format.');
    levels = doc.levels;
    if isstring(levels), levels = cellstr(levels); end
    assert(iscell(levels) && ~isempty(levels) && ...
        all(ismember(levels,{'0.5','1','2','3','4','5','10'})) && ...
        numel(unique(levels))==numel(levels), 'Invalid levels in manifest.');
    records = doc.series;
    kinds = {'FLOSS','UCR'};
    counts = [32,75];
    assert(numel(records)==sum(counts)*numel(levels), 'Unexpected manifest record count.');
    folders = cell(1,numel(kinds)*numel(levels));
    k = 0;
    for b = 1:numel(kinds)
        for j = 1:numel(levels)
            k = k+1;
            folders{k} = [kinds{b} '_noise' levels{j}];
            dst = fullfile(outputDir,folders{k});
            assert(exist(dst,'file')==0 && exist(dst,'dir')==0, ...
                'Output already exists: %s. Move the old generated folder aside first.',dst);
        end
    end
    if ~exist(outputDir,'dir'), [ok,msg] = mkdir(outputDir); assert(ok,'%s',msg); end
    stage = tempname(outputDir);
    [ok,msg] = mkdir(stage); assert(ok,'%s',msg);
    cleanup = onCleanup(@() removeStage(stage)); %#ok<NASGU>
    totalSeries = 0; totalSamples = 0;
    for b = 1:numel(kinds)
        kind = kinds{b};
        baseDir = fullfile(dataDir,kind);
        metaFile = fullfile(baseDir,'meta_data.csv');
        rows = readMetadata(metaFile,counts(b));
        % Load each original once. The manifest verifies its numerical identity.
        orig = cell(1,numel(rows));
        origHash = cell(1,numel(rows));
        firstFolder = [kind '_noise' levels{1}];
        firstRecords = records(strcmp({records.folder},firstFolder));
        assert(numel(firstRecords)==numel(rows),'Missing records: %s',firstFolder);
        for i = 1:numel(rows)
            rec = firstRecords(i);
            checkRecord(rec,rows(i),kind,levels{1},firstFolder,i);
            p = fullfile(baseDir,[rows(i).name '.txt']);
            orig{i} = readOriginal(p,rec);
            origHash{i} = numericHash(orig{i});
        end
        for j = 1:numel(levels)
            level = levels{j};
            folder = [kind '_noise' level];
            recs = records(strcmp({records.folder},folder));
            assert(numel(recs)==numel(rows),'Missing records: %s',folder);
            dst = fullfile(stage,folder);
            [ok,msg] = mkdir(dst); assert(ok,'%s',msg);
            for i = 1:numel(rows)
                row = rows(i); rec = recs(i); name = row.name;
                checkRecord(rec,row,kind,level,folder,i);
                x = orig{i}; n = numel(x);
                assert(n==rec.samples && strcmp(origHash{i},rec.original_sha256), ...
                    'Original fingerprint mismatch: %s/%s',folder,name);
                d = readDelta(fullfile(deltaDir,folder,[name '.delta.bin']),n,rec.delta_sha256);
                if ~isempty(rec.rounding_sha256)
                    r = readDelta(fullfile(deltaDir,folder,[name '.rounding.bin']),n,rec.rounding_sha256);
                    assert(nnz(r)==rec.corrections,'Correction count mismatch: %s/%s',folder,name);
                else
                    assert(rec.corrections==0,'Missing correction: %s/%s',folder,name);
                    r = zeros(n,1);
                end
                % Keep the two additions separate (binary64 rounding).
                y = x + d;
                y = y + r;
                assert(strcmp(numericHash(y),rec.target_sha256), ...
                    'Reconstructed fingerprint mismatch: %s/%s',folder,name);
                p = fullfile(dst,[name '.txt']);
                writeSeries(p,y);
                % Verify using the same sscanf parser as FLiPS_loadBenchmark.
                [back,count,err] = sscanf(fileread(p),'%f');
                if count~=n || ~isempty(err) || ~strcmp(numericHash(back),rec.target_sha256)
                    % Alternate decimal representation if MATLAB's formatter/parser
                    % does not round-trip the first representation exactly.
                    writeSeriesJava(p,y);
                    [back,count,err] = sscanf(fileread(p),'%f');
                end
                assert(count==n && isempty(err) && strcmp(numericHash(back),rec.target_sha256), ...
                    'MATLAB TXT round-trip mismatch: %s/%s',folder,name);
                totalSeries = totalSeries+1; totalSamples = totalSamples+n;
            end
            [ok,msg] = copyfile(metaFile,fullfile(dst,'meta_data.csv')); assert(ok,'%s',msg);
            fprintf('%s: %d/%d verified series (SHA-256 PASS)\n',folder,numel(rows),numel(rows));
        end
    end
    % Publish only after all files have passed verification.
    for i = 1:numel(folders)
        dst = fullfile(outputDir,folders{i});
        assert(exist(dst,'file')==0 && exist(dst,'dir')==0,'Output already exists: %s',dst);
        [ok,msg] = movefile(fullfile(stage,folders{i}),dst);
        assert(ok,'Cannot publish %s: %s',dst,msg);
    end
    fprintf('Noise reconstruction completed: %d series, %d samples.\n',totalSeries,totalSamples);
end

function rows = readMetadata(p,expected)
    assert(exist(p,'file')==2,'Missing original metadata: %s. Run Prepare_Benchmarks first.',p);
    lines = regexp(fileread(p),'\r\n|\n|\r','split');
    header = strtrim(lines{1});
    if ~isempty(header) && double(header(1))==65279, header = header(2:end); end
    assert(strcmp(header,'name,Window_size,margin,true_cps'),'Unexpected metadata header: %s',p);
    rows = struct('name',{},'window_size',{},'margin',{},'true_cps',{});
    for i = 2:numel(lines)
        s = strtrim(lines{i});
        if isempty(s), continue; end
        t = regexp(s,'^([A-Za-z0-9_-]+),(\d+),(\d+),"?(\[[0-9, ]*\])"?$','tokens','once');
        assert(~isempty(t),'Invalid metadata row %d: %s',i,p);
        cp = double(sscanf(strrep(t{4}(2:end-1),',',' '),'%d'));
        w = str2double(t{2}); m = str2double(t{3});
        assert(w>0 && m>=0 && all(cp>0) && all(diff(cp)>0),'Invalid metadata row %d: %s',i,p);
        rows(end+1) = struct('name',t{1},'window_size',w,'margin',m,'true_cps',cp(:)); %#ok<AGROW>
    end
    assert(numel(rows)==expected && numel(unique({rows.name}))==expected, ...
        'Unexpected series count or duplicate names: %s',p);
end

function checkRecord(rec,row,kind,level,folder,i)
    assert(strcmp(rec.dataset,kind) && strcmp(rec.level,level) && strcmp(rec.folder,folder) && ...
        rec.id==i && strcmp(rec.name,row.name), 'Dataset/ID mismatch: %s, row %d',folder,i);
    assert(rec.window_size==row.window_size && rec.margin==row.margin && ...
        isequal(double(rec.true_cps(:)),double(row.true_cps(:))), ...
        'Metadata mismatch: %s/%s',folder,row.name);
    assert(rec.samples>0 && rec.samples==floor(rec.samples) && ...
        row.margin==floor(rec.samples/100) && all(row.true_cps<rec.samples), ...
        'Length/margin/CP mismatch: %s/%s',folder,row.name);
end

function x = readOriginal(p,rec)
    assert(exist(p,'file')==2,'Missing original TXT: %s',p);
    raw = fileread(p);
    [x,count,err] = sscanf(raw,'%f');
    x = x(:);
    if count~=rec.samples || ~isempty(err) || ~strcmp(numericHash(x),rec.original_sha256)
        % Java's standard correctly-rounded decimal parser is an in-process
        % fallback for platforms whose sscanf differs by a last bit.
        tokens = regexp(strtrim(raw),'\s+','split');
        assert(numel(tokens)==rec.samples,'Original length mismatch: %s',p);
        x = zeros(rec.samples,1);
        for i = 1:numel(tokens)
            x(i) = javaMethod('parseDouble','java.lang.Double',tokens{i});
        end
    end
    assert(numel(x)==rec.samples && all(isfinite(x)) && ...
        strcmp(numericHash(x),rec.original_sha256), ...
        'Original fingerprint mismatch: %s. Check the downloaded benchmark version.',p);
end

function v = readDelta(p,n,expectedHash)
    fid = fopen(p,'rb'); assert(fid>=0,'Missing delta file: %s',p);
    c = onCleanup(@() fclose(fid)); %#ok<NASGU>
    raw = fread(fid,Inf,'*uint8');
    assert(numel(raw)==8*n,'Incorrect binary length: %s',p);
    assert(strcmp(byteHash(raw),expectedHash),'Delta checksum mismatch: %s',p);
    v = typecast(raw,'double');
    [~,~,endian] = computer;
    if endian=='B', v = swapbytes(v); end
    v = v(:);
    assert(all(isfinite(v)),'Nonfinite delta: %s',p);
end

function h = numericHash(x)
    x = double(x(:));
    assert(all(isfinite(x)),'Nonfinite numerical samples.');
    x(x==0) = 0; % canonical signed zero, as in the v2 manifest
    [~,~,endian] = computer;
    if endian=='B', x = swapbytes(x); end
    h = byteHash(typecast(x,'uint8'));
end

function h = byteHash(raw)
    md = javaMethod('getInstance','java.security.MessageDigest','SHA-256');
    md.update(typecast(uint8(raw(:)),'int8'));
    bytes = typecast(md.digest(),'uint8');
    h = lower(reshape(dec2hex(bytes,2).',1,[]));
end

function writeSeries(p,y)
    fid = fopen(p,'wb'); assert(fid>=0,'Cannot create TXT: %s',p);
    c = onCleanup(@() fclose(fid)); %#ok<NASGU>
    fprintf(fid,'%.17g\n',y);
    [msg,errnum] = ferror(fid); assert(errnum==0,'TXT write error: %s',msg);
end

function writeSeriesJava(p,y)
    fid = fopen(p,'wb'); assert(fid>=0,'Cannot create TXT: %s',p);
    c = onCleanup(@() fclose(fid)); %#ok<NASGU>
    for i = 1:numel(y)
        s = char(javaMethod('toString','java.lang.Double',y(i)));
        fprintf(fid,'%s\n',s);
    end
    [msg,errnum] = ferror(fid); assert(errnum==0,'TXT write error: %s',msg);
end

function removeStage(p)
    if exist(p,'dir'), rmdir(p,'s'); end
end
