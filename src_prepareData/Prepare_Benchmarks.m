function Prepare_Benchmarks(flossZip, ucrZip, outputDir)
% Prepare_Benchmarks  Generate FLOSS and UCR TXT + meta_data.csv.
% Run from src, for example:
% Prepare_Benchmarks('../original/datasets_seg.zip', ...
%   '../original/time-series-segmentation-benchmark-main.zip','../data');
% Requires MATLAB R2016b or later. No additional toolboxes.
% Source archives are read only. Existing dataset folders are protected.
    if exist(fullfile(outputDir,'FLOSS'),'dir') || exist(fullfile(outputDir,'UCR'),'dir')
        error('FLOSS or UCR already exists. Use a fresh output directory.');
    end
    tmp = tempname;
    mkdir(tmp);
    cleanup = onCleanup(@() rmdir(tmp,'s')); %#ok<NASGU>
    unzip(flossZip, fullfile(tmp,'floss'));
    unzip(ucrZip, fullfile(tmp,'ucr'));
    a = dir(fullfile(tmp,'floss','datasets_seg','*.txt'));
    F = struct('name',{},'win',{},'cp',{},'path',{});
    for i = 1:numel(a)
        [~,stem] = fileparts(a(i).name);
        t = regexp(stem,'^(.+?)_(\d+)((?:_\d+)*)$','tokens','once');
        if isempty(t), error('Invalid FLOSS filename: %s',stem); end
        name = t{1};
        if strcmp(stem,'RoboticDogActivityY_64_4000')
            name = 'RoboticDogActivityZ';
        end
        cp = [];
        if numel(t) >= 3 && ~isempty(t{3})
            cp = sscanf(strrep(t{3},'_',' '),'%d').';
        end
        F(end+1) = struct('name',name,'win',str2double(t{2}), ...
            'cp',cp,'path',fullfile(a(i).folder,a(i).name)); %#ok<AGROW>
    end
    d = dir(fullfile(tmp,'ucr','*','tssb','datasets','desc.txt'));
    if numel(d) ~= 1, error('Expected one tssb/datasets/desc.txt.'); end
    lines = regexp(fileread(fullfile(d(1).folder,d(1).name)),'\r\n|\n|\r','split');
    U = struct('name',{},'win',{},'cp',{},'path',{});
    for i = 1:numel(lines)
        if isempty(strtrim(lines{i})), continue; end
        t = strsplit(strtrim(lines{i}),',','CollapseDelimiters',false);
        name = strtrim(t{1});
        cp = str2double(t(3:end));
        U(end+1) = struct('name',name,'win',str2double(t{2}), ...
            'cp',cp,'path',fullfile(d(1).folder,[name '.txt'])); %#ok<AGROW>
    end
    stage = fullfile(tmp,'output'); mkdir(stage);
    writeDataset(F,fullfile(stage,'FLOSS'),32);
    writeDataset(U,fullfile(stage,'UCR'),75);
    if ~exist(outputDir,'dir'), mkdir(outputDir); end
    [ok,msg] = movefile(fullfile(stage,'FLOSS'),fullfile(outputDir,'FLOSS'));
    if ~ok, error('%s',msg); end
    [ok,msg] = movefile(fullfile(stage,'UCR'),fullfile(outputDir,'UCR'));
    if ~ok, error('%s',msg); end
end

function writeDataset(E,dst,expected)
    names = {E.name};
    assert(numel(E)==expected && numel(unique(names))==expected, ...
        'Unexpected series count or duplicate names.');
    % Explicit ASCII ordering, independent of locale; row position = legacy ID.
    [~,ix] = sortrows(double(char(names)));
    E = E(ix);
    mkdir(dst);
    fid = fopen(fullfile(dst,'meta_data.csv'),'wb');
    assert(fid>=0,'Cannot create metadata.');
    closeFile = onCleanup(@() fclose(fid)); %#ok<NASGU>
    fprintf(fid,'name,Window_size,margin,true_cps\r\n');
    samples = 0;
    for i = 1:numel(E)
        e = E(i);
        assert(~isempty(regexp(e.name,'^[A-Za-z0-9_-]+$','once')),'Invalid name.');
        x = sscanf(fileread(e.path),'%f');
        N = numel(x);
        assert(N>0 && all(isfinite(x)), 'Invalid data: %s', e.name);
        assert(isfinite(e.win) && e.win>0 && e.win==floor(e.win) && ...
            all(isfinite(e.cp)) && all(e.cp==floor(e.cp)) && ...
            all(e.cp>0 & e.cp<N) && all(diff(e.cp)>0),'Invalid metadata: %s',e.name);
        [ok,msg] = copyfile(e.path,fullfile(dst,[e.name '.txt']));
        if ~ok, error('%s',msg); end
        cp = sprintf('%d,',e.cp);
        if ~isempty(cp), cp(end)=[]; end
        fprintf(fid,'%s,%d,%d,"[%s]"\r\n',e.name,e.win,floor(N/100),cp);
        samples = samples+N;
    end
    fprintf('%s: %d series, %d samples\n',dst,numel(E),samples);
end
