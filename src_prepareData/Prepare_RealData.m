function Prepare_RealData(originalRoot, outputDir)
% Prepare the three physiological datasets from ClaSS-preprocessed TXT.
% Run from SupportPage/src_prepareData:
% Prepare_RealData('../original/realData/datasets','../data');
% Source: <originalRoot>/<dataset>/meta_data.csv and
%         <originalRoot>/<dataset>/<dataset>/<name>.txt (or flat TXT).
% The reference metadata included with this script records the paper inputs.
% No raw-signal preprocessing, resampling or normalization is performed.
% MATLAB only; no Python or additional toolboxes.
    if nargin<1, originalRoot='../original/realData/datasets'; end
    if nargin<2, outputDir='../data'; end
    sets={'mHealth','MIT-BIH-Arr','MIT-BIH-VE'};
    expected=[90,96,22];
    referenceRoot=fullfile(fileparts(mfilename('fullpath')),'reference_metadata');
    for d=1:numel(sets)
        dst=fullfile(outputDir,sets{d});
        assert(~exist(dst,'file') && ~isfolder(dst), ...
            'Output already exists: %s. Use a fresh directory.',dst);
    end
    if ~isfolder(outputDir), mkdir(outputDir); end
    stage=tempname(outputDir); mkdir(stage);
    cleaner=onCleanup(@() removeStage(stage)); %#ok<NASGU>
    for d=1:numel(sets)
        ds=sets{d}; src=fullfile(originalRoot,ds);
        referenceFile=fullfile(referenceRoot,ds,'meta_data.csv');
        sourceFile=fullfile(src,'meta_data.csv');
        ref=readMeta(referenceFile,expected(d));
        rows=readMeta(sourceFile,expected(d));
        assert(isequal(rows,ref), ...
            'Source metadata differs from the paper reference: %s',ds);
        txtDir=fullfile(src,ds);
        if ~isfolder(txtDir), txtDir=src; end
        out=fullfile(stage,ds); mkdir(out);
        fid=fopen(fullfile(out,'meta_data.csv'),'wb');
        assert(fid>=0,'Cannot create output metadata: %s',out);
        closeFile=onCleanup(@() fclose(fid));
        fprintf(fid,'name,Window_size,margin,true_cps\r\n');
        total=0;
        for i=1:numel(rows)
            row=rows(i);
            in=fullfile(txtDir,[row.name,'.txt']);
            assert(isfile(in),'Missing prepared TXT: %s',in);
            raw=fileread(in);
            [x,count,err,pos]=sscanf(raw,'%f');
            assert(count>0 && isempty(err) && all(isfinite(x)) && ...
                isempty(strtrim(raw(pos:end))), 'Invalid numeric TXT: %s',in);
            N=numel(x);
            assert(all(row.cp<N),'GT outside series: %s',in);
            % Legacy real-data metadata used 0 as the automatic margin flag.
            margin=row.margin;
            if margin==0, margin=floor(N/100); end
            target=fullfile(out,[row.name,'.txt']);
            [ok,msg]=copyfile(in,target); assert(ok,'%s',msg);
            cpstr=sprintf('%d,',row.cp);
            if ~isempty(cpstr), cpstr(end)=[]; end
            fprintf(fid,'%s,%d,%d,"[%s]"\r\n',row.name,row.win,margin,cpstr);
            total=total+N;
        end
        clear closeFile
        fprintf('%s: %d series, %d samples; metadata matched.\n', ...
            ds,numel(rows),total);
    end
    % Publish outputs only after all three datasets were prepared.
    for d=1:numel(sets)
        [ok,msg]=movefile(fullfile(stage,sets{d}),fullfile(outputDir,sets{d}));
        assert(ok,'%s',msg);
    end
    disp('Real-data preparation completed: 208 series.');
end

function rows=readMeta(file,expected)
    assert(isfile(file),'Missing metadata: %s',file);
    s=fileread(file);
    s=strrep(s,sprintf('\r\n'),sprintf('\n'));
    s=strrep(s,sprintf('\r'),sprintf('\n'));
    if ~isempty(s) && s(1)==char(65279), s=s(2:end); end
    newline=find(s==sprintf('\n'),1);
    assert(~isempty(newline) && ...
        strcmp(strtrim(s(1:newline-1)),'name,Window_size,margin,true_cps'), ...
        'Unexpected metadata header: %s',file);
    s=s(newline+1:end);
    % CP lists can span physical lines inside a quoted CSV field.
    pat='(?m)^([^,\n]+),[ \t]*(\d+),[ \t]*(\d+),[ \t]*"([^"]*)"[ \t]*$';
    [st,en,tok]=regexp(s,pat,'start','end','tokens');
    assert(~isempty(tok),'No metadata records: %s',file);
    rows=struct('name',{},'win',{},'margin',{},'cp',{});
    prev=0;
    for i=1:numel(tok)
        assert(isempty(strtrim(s(prev+1:st(i)-1))), ...
            'Unparsed metadata before record %d: %s',i,file);
        prev=en(i);
        t=tok{i};
        name=strtrim(t{1});
        assert(~isempty(regexp(name,'^[A-Za-z0-9_-]+$','once')), ...
            'Invalid series name: %s',name);
        w=str2double(t{2}); m=str2double(t{3});
        assert(isfinite(w) && w>=0 && w==floor(w) && ...
            isfinite(m) && m>=0 && m==floor(m), 'Invalid metadata: %s',name);
        cps=strtrim(t{4});
        assert(~isempty(regexp(cps,'^\[\s*(?:\d+\s*(?:,\s*\d+\s*)*)?\]$','once')), ...
            'Invalid true_cps: %s',name);
        cp=double(sscanf(strrep(cps(2:end-1),',',' '),'%d'));
        cp=cp(:);
        if isempty(cp), cp=[]; end
        assert(all(cp>0) && all(diff(cp)>0),'Invalid CP order: %s',name);
        row=struct('name',name,'win',w,'margin',m,'cp',cp);
        idx=find(strcmp({rows.name},name),1);
        if isempty(idx)
            rows(end+1)=row; %#ok<AGROW>
        else
            assert(isequal(rows(idx),row),'Conflicting duplicate: %s',name);
        end
    end
    assert(isempty(strtrim(s(prev+1:end))),'Unparsed metadata tail: %s',file);
    assert(numel(rows)==expected,'Unexpected unique series count: %s',file);
    % Match legacy filename/ID order, verified against the Evidence CSVs.
    [~,ix]=sortrows(double(char({rows.name})));
    rows=rows(ix);
end

function removeStage(stage)
    if isfolder(stage), rmdir(stage,'s'); end
end
