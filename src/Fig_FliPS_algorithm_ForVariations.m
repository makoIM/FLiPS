function fig = Fig_FliPS_algorithm_ForVariations(Option, Alg_num, Panel)
% Draw paper figures from the archived public results.
% Current Folder: src/
%
% Fig_FliPS_algorithm_ForVariations("repeat",1,"f1"); % Figure 9
% Fig_FliPS_algorithm_ForVariations("repeat",1);      % Figure S25, top
% Fig_FliPS_algorithm_ForVariations("repeat",2);      % Figure S25, middle
% Fig_FliPS_algorithm_ForVariations("repeat",3);      % Figure S25, bottom
% Fig_FliPS_algorithm_ForVariations("upsampling",1);  % Original public call
% Fig_FliPS_algorithm_ForVariations("upsampling",1,"f1"); % Figure 10
%
% The original paper's plotting functions and line styles are retained.
% Group 1 uses the existing comparison tables. Repetition groups 2 and 3
% use the individual result CSVs, with the standard benchmark at factor 1.
% This function does not modify any CSV files.

  if nargin < 2 || isempty(Alg_num), Alg_num = 1; end
  if nargin < 3 || isempty(Panel), Panel = "all"; end
  Option = lower(string(Option));
  Panel = lower(string(Panel));
  validatestring(Option, {'repeat','upsampling'});
  validatestring(Panel, {'all','f1','coverage'});
  validateattributes(Alg_num, {'numeric'}, {'scalar','integer','>=',1,'<=',3});
  if Option == "upsampling" && Alg_num ~= 1
      error('The existing public upsampling mode supports group 1 only.');
  end

  BaseDir = '../results';
  %% common parameters (original paper)
  Pos = [100 100 1200 300];
  Pos2 = [100 100 800 300];
  plotTitles = {'F1 on UTSA','F1 on TSSB','Coverage on UTSA','Coverage on TSSB'};
  yLim = [0 1];
  yLabelText = '';

  switch Alg_num
      case 1
          AlgNameCell = {'FLiPS','ClaSS','FLOSS','ClaSP','FLiPS-K'};
      case 2
          AlgNameCell = {'FLiPS','ChangeFinder','DDM','Window'};
      case 3
          AlgNameCell = {'FLiPS','ADWIN','HDDM','AutoPlait','PELT'};
  end

  if Option == "repeat"
      xLabelText = 'Repetition factor';
      factors = 1:5;
      RelativeDir = 'Repeat';
  else
      xLabelText = 'Upsampling factor';
      factors = [1 5 10 15 20 25];
      RelativeDir = 'upsampling';
  end

  % Keep group 1's archived comparison values, including the factor-1
  % FLiPS-K configuration. The corrected ClaSP tables must be installed.
  % For the additional groups, read exact per-series CSV paths.
  [Tf1F, TcovF] = readComparison(BaseDir, RelativeDir, 'FLOSS', ...
      factors, Alg_num, AlgNameCell, 32);
  [Tf1U, TcovU] = readComparison(BaseDir, RelativeDir, 'UCR', ...
      factors, Alg_num, AlgNameCell, 75);
  T4 = {Tf1F,Tf1U,TcovF,TcovU};

  % Four horizontal plots + right legend (Supplementary).
  % Two horizontal plots + right legend (main paper).
  switch Panel
      case "all"
          fig = plot4TablesWithLegendRight(T4, plotTitles, ...
              xLabelText, yLabelText, yLim, Pos);
      case "f1"
          fig = plot2TablesWithLegendRight(T4(1:2), plotTitles(1:2), ...
              xLabelText, yLabelText, yLim, Pos2);
      case "coverage"
          fig = plot2TablesWithLegendRight(T4(3:4), plotTitles(3:4), ...
              xLabelText, yLabelText, yLim, Pos2);
  end
end

function [Tf1,Tcov] = readComparison(BaseDir, RelativeDir, Family, ...
        factors, Alg_num, AlgNameCell, expectedN)
    folder = fullfile(BaseDir, RelativeDir, Family);
    A = readtable(fullfile(folder,'0_compare_f1.csv'), ...
        'TextType','string','VariableNamingRule','preserve');
    B = readtable(fullfile(folder,'0_compare_coverage.csv'), ...
        'TextType','string','VariableNamingRule','preserve');

    % Match archived condition rows explicitly; do not rely on order.
    keys = repmat(string(Family),numel(factors),1);
    for j = 2:numel(factors)
        if strcmp(RelativeDir,'Repeat')
            keys(j) = string(Family) + string(factors(j));
        else
            keys(j) = string(Family) + "_up" + string(factors(j)-1);
        end
    end
    [ok,ia] = ismember(keys,string(A.Row));
    [okB,ib] = ismember(keys,string(B.Row));
    assert(all(ok) && all(okB) && height(A)==numel(keys) && ...
        height(B)==numel(keys) && numel(unique(ia))==numel(keys) && ...
        numel(unique(ib))==numel(keys), ...
        'Unexpected comparison rows in %s.',folder);
    A = A(ia,:);
    B = B(ib,:);

    n = numel(factors);
    F1 = zeros(n,numel(AlgNameCell));
    Cov = F1;

    % Use the archived reference curve identically in every group.
    F1(:,1) = A.FLiPS;
    Cov(:,1) = B.FLiPS;
    if Alg_num == 1
        for i = 2:numel(AlgNameCell)
            colA = find(strcmpi(A.Properties.VariableNames,AlgNameCell{i}));
            colB = find(strcmpi(B.Properties.VariableNames,AlgNameCell{i}));
            assert(isscalar(colA) && isscalar(colB), ...
                'Missing or ambiguous algorithm column in %s.',folder);
            F1(:,i) = A{:,colA};
            Cov(:,i) = B{:,colB};
        end
    else
        for j = 1:n
            if j == 1
                scoreDir = fullfile(BaseDir,'baseline','each',Family);
            else
                scoreDir = fullfile(folder,char(keys(j)));
            end
            for i = 2:numel(AlgNameCell)
                % Resolve only a case-insensitive exact filename inside
                % the designated directory (e.g., Pelt.csv vs PELT.csv).
                D = dir(fullfile(scoreDir,'*.csv'));
                m = strcmpi({D.name},[AlgNameCell{i},'.csv']);
                assert(nnz(m)==1, ...
                    'Missing or ambiguous CSV for %s in %s.', ...
                    AlgNameCell{i},scoreDir);
                file = fullfile(scoreDir,D(m).name);
                [F1(j,i),Cov(j,i)] = meanScores(file,expectedN);
            end
        end
    end
    assert(all(isfinite(F1(:))) && all(isfinite(Cov(:))), ...
        'Non-finite scores in %s.',folder);
    rows = cellstr(string(factors(:)));
    Tf1 = array2table(F1,'RowNames',rows,'VariableNames',AlgNameCell);
    Tcov = array2table(Cov,'RowNames',rows,'VariableNames',AlgNameCell);
end

function [f1,cov] = meanScores(file,expectedN)
    % The public result CSVs have eight columns, optionally followed by
    % RunTime. CP lists may contain many quoted commas and very long fields.
    % Read only the first field and the trailing numerical fields, without
    % relying on readtable's automatic header/type detection.
    fid = fopen(file,'rt','n','UTF-8');
    assert(fid >= 0,'Cannot open %s.',file);
    cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>

    line = fgetl(fid);
    assert(ischar(line),'Empty CSV: %s.',file);
    line = strrep(line,char(65279),''); % optional UTF-8 BOM
    header = strip(strtrim(split(string(line),',')),'both','"');
    required = ["name";"true_cps";"found_cps";"ts_length"; ...
                "margin";"alpha";"f1_score";"covering_score"];
    assert(isequal(header(:),required) || ...
        isequal(header(:),[required;"RunTime"]), ...
        'Unexpected CSV header in %s: %s',file,line);
    nTail = numel(header)-6;

    names = strings(0,1);
    f = zeros(0,1);
    c = zeros(0,1);
    while true
        line = fgetl(fid);
        if ~ischar(line), break; end
        if isempty(strtrim(line)), continue; end

        first = find(line==',',1,'first');
        last = find(line==',',nTail,'last');
        assert(~isempty(first) && numel(last)==nTail && ...
            first < last(1), 'Malformed CSV row in %s.',file);

        % The series name is the first field; the last two or three
        % fields are F1, Coverage, and optional RunTime.
        name = strip(strtrim(string(line(1:first-1))),'both','"');
        tail = strip(strtrim(split(string(line(last(1)+1:end)),',')), ...
            'both','"');
        assert(numel(tail)==nTail,'Malformed score fields in %s.',file);

        names(end+1,1) = name; %#ok<AGROW>
        f(end+1,1) = str2double(tail(1)); %#ok<AGROW>
        c(end+1,1) = str2double(tail(2)); %#ok<AGROW>
    end

    % A historical file may have one final unnamed aggregate row.
    if numel(names)==expectedN+1 && ...
            (ismissing(names(end)) || strlength(names(end))==0)
        names(end) = [];
        f(end) = [];
        c(end) = [];
    end

    assert(numel(names)==expectedN && numel(unique(names))==expectedN && ...
        all(~ismissing(names)) && all(strlength(names)>0), ...
        'Unexpected series count or duplicate series in %s.',file);
    assert(all(isfinite(f)) && all(isfinite(c)) && ...
        all(f>=0 & f<=1) && all(c>=0 & c<=1), ...
        'Invalid per-series scores in %s.',file);
    f1 = mean(f);
    cov = mean(c);
end

function  fig = plot4TablesWithLegendRight(T4, plotTitles, xLabelText, yLabelText, yLim,Pos)
%{
T4 = {T_f1, T_cov, T_f1_alt, T_cov_alt};
plotTitles = {'F1 (FLOSS)','Coverage (FLOSS)','F1 (FLUSS)','Coverage (FLUSS)'};

fig = plot4TablesWithLegendRight(T4, plotTitles, ...
    'Repeat concat. count', 'Score', [0 1]);

exportgraphics(fig, 'summary_4plots.svg', 'ContentType','vector');
savefig(fig, 'summary_4plots.fig');

%}

% plot4TablesWithLegendRight
% Plot 4 line charts side-by-side (no legends inside),
% and place a shared legend (from VariableNames) in a dedicated tile on the right.
%
% Inputs
%   T4         : 1x4 cell array of tables. Each table is N x K.
%                VariableNames are algorithm names (common across all tables).
%   plotTitles : 1x4 cell array of subplot titles.
%   xLabelText : (optional) x-axis label. default: 'Repeat concat. count'
%   yLabelText : (optional) y-axis label. default: 'Score'
%   yLim       : (optional) 1x2 numeric. Fixed ylim for all plots.
%
% Output
%   fig : figure handle

% ---- validation ----
if ~iscell(T4) || numel(T4) ~= 4
    error('T4 must be a 1x4 cell array of tables.');
end
if ~iscell(plotTitles) || numel(plotTitles) ~= 4
    error('plotTitles must be a 1x4 cell array.');
end
if nargin < 3 || isempty(xLabelText), xLabelText = ''; end
if nargin < 4 || isempty(yLabelText), yLabelText = ''; end
useFixedYLim = (nargin >= 5) && ~isempty(yLim);

% ---- determine algorithms from first table ----
T1 = T4{1};
if ~istable(T1)
    error('Each element of T4 must be a table.');
end

algNames = T1.Properties.VariableNames;
K = min(numel(algNames), 5);

% ---- styles ----
S = getLineStylesUpTo5();

% ---- figure & layout ----
fig = figure('Color', 'w','Units','pixels','Position',Pos);
% t = tiledlayout(fig, 1, 5, 'TileSpacing','compact', 'Padding','compact');
t = tiledlayout(fig, 1, 5);
ax = gobjects(1,4);

% ---- plot each table ----
for i = 1:4
    Ti = T4{i};
    if ~istable(Ti)
        error('T4{%d} is not a table.', i);
    end
    if ~isequal(Ti.Properties.VariableNames(1:K), algNames(1:K))
        error('VariableNames of T4{%d} do not match those of T4{1}.', i);
    end

    [x, Y] = extractXYFromTable(Ti, K);

    ax(i) = nexttile(t, i);
    hold(ax(i),'on'); grid(ax(i),'on');

    for k = 1:K
        plot(ax(i), x, Y(:,k), ...
            'Color', S(k).Color, ...
            'LineStyle', S(k).LineStyle, ...
            'Marker', S(k).Marker, ...
            'LineWidth', S(k).LineWidth, ...
            'MarkerSize', S(k).MarkerSize, ...
            'MarkerFaceColor', S(k).MarkerFaceColor, ...
            'MarkerEdgeColor', S(k).MarkerEdgeColor);
    end

    set(ax(i), 'FontSize', 14, 'LineWidth', 1.0);
    xlabel(ax(i), xLabelText);
    ylabel(ax(i), yLabelText);
    title(ax(i), plotTitles{i}, 'FontSize', 16);

    if ~isempty(x)
        xlim(ax(i), [min(x) max(x)]);
    end
    if useFixedYLim
        ylim(ax(i), yLim);
    end
end

% ---- unify y-limits if not fixed ----
if ~useFixedYLim
    yl = cell2mat(arrayfun(@(a) ylim(a), ax, 'UniformOutput', false)');
    ylim(ax, [min(yl(:,1)) max(yl(:,2))]);
end

% ---- legend-only tile ----
axL = nexttile(t, 5);
axis(axL,'off'); hold(axL,'on');

h = gobjects(1,K);
for k = 1:K
    h(k) = plot(axL, nan, nan, ...
        'Color', S(k).Color, ...
        'LineStyle', S(k).LineStyle, ...
        'Marker', S(k).Marker, ...
        'LineWidth', S(k).LineWidth, ...
        'MarkerSize', S(k).MarkerSize, ...
        'MarkerFaceColor', S(k).MarkerFaceColor, ...
        'MarkerEdgeColor', S(k).MarkerEdgeColor);
end

lgd = legend(axL, h, algNames(1:K), 'Location','west');
lgd.FontSize = 16;
lgd.Box = 'on';

% widen figure slightly for legend
fig.Position(3) = fig.Position(3) * 1.35;

end

function [x, Y] = extractXYFromTable(T, K)
% Extract x and Y from table
N = height(T);

% 1) numeric RowNames
x = [];
if ~isempty(T.Properties.RowNames)
    rn = str2double(T.Properties.RowNames);
    if all(isfinite(rn))
        x = rn(:);
    end
end

% 2) fallback
if isempty(x)
    x = (1:N).';
end

Y = T{:, 1:K};
if ~isnumeric(Y)
    error('Table data must be numeric.');
end
end


function S = getLineStylesUpTo5()
% Style definitions (1st emphasized)
C = [
    0.00 0.45 0.70
    0.90 0.62 0.00
    0.00 0.62 0.45
    0.80 0.47 0.65
    0.35 0.35 0.35
];
LS = {'-','--','-.',':','-'};
MK = {'o','s','^','d','v'};
LW = [3.0, 2.2, 2.0, 2.0, 2.0];
MS = [9,   8,   8,   8,   8];

% tuned version
C = [
    0.00 0.45 0.70
    0.90 0.62 0.00
    0.00 0.62 0.45
    0.80 0.47 0.65
    0.00 0.45 0.70
];
LS = {'-','--','-.','-',':'};
MK = {'o','s','^','d','o'};
LW = [1.5, 2.2, 2.0, 1.5, 2.0];
MS = [9,   8,   8,   8,   8];

for i = 1:5
    S(i).Color = C(i,:);
    S(i).LineStyle = LS{i};
    S(i).Marker = MK{i};
    S(i).LineWidth = LW(i);
    S(i).MarkerSize = MS(i);
    S(i).MarkerFaceColor = C(i,:);
    S(i).MarkerEdgeColor = C(i,:);
end
end

function fig = plot2TablesWithLegendRight( ...
    T2, plotTitles, xLabelText, yLabelText, yLim, Pos, ...
    xTicks, xTickLabels)
%PLOT2TABLESWITHLEGENDRIGHT
% Plot two tables as side-by-side line charts,
% with a shared legend placed in a dedicated tile on the right.
%
% Example:
%
%   T2 = {T_f1, T_cov};
%   plotTitles = {'F1 on TSSB', 'Coverage on TSSB'};
%
%   fig = plot2TablesWithLegendRight( ...
%       T2, ...
%       plotTitles, ...
%       'Repeat concat. count', ...
%       'Score', ...
%       [0 1], ...
%       [100 100 1100 350], ...
%       1:5, ...
%       {'1', '2', '3', '4', '5'});
%
%   exportgraphics( ...
%       fig, ...
%       'summary_2plots.svg', ...
%       'ContentType', 'vector');
%
%   savefig(fig, 'summary_2plots.fig');
%
% Inputs
%   T2          : 1x2 cell array of tables.
%                 Each table is N x K.
%                 VariableNames are algorithm names and must be common
%                 across the two tables.
%
%   plotTitles  : 1x2 cell array or string array of subplot titles.
%
%   xLabelText  : Optional x-axis label. Default: ''.
%
%   yLabelText  : Optional y-axis label. Default: ''.
%
%   yLim        : Optional 1x2 numeric vector.
%                 Fixed y-axis range shared by both plots.
%
%   Pos         : Optional figure position:
%                 [left bottom width height].
%
%   xTicks      : Optional x-axis tick positions.
%
%   xTickLabels : Optional x-axis tick labels.
%
% Output
%   fig         : Figure handle.


%% =========================================================
% Input validation and defaults
%% =========================================================

if ~iscell(T2) || numel(T2) ~= 2
    error('T2 must be a 1x2 cell array of tables.');
end

if ~(iscell(plotTitles) || isstring(plotTitles)) || ...
        numel(plotTitles) ~= 2
    error('plotTitles must contain exactly two titles.');
end

if nargin < 3 || isempty(xLabelText)
    xLabelText = '';
end

if nargin < 4 || isempty(yLabelText)
    yLabelText = '';
end

useFixedYLim = nargin >= 5 && ~isempty(yLim);

if useFixedYLim
    validateattributes( ...
        yLim, ...
        {'numeric'}, ...
        {'vector', 'numel', 2, 'finite', 'increasing'}, ...
        mfilename, ...
        'yLim');
end

if nargin < 6 || isempty(Pos)
    Pos = [100 100 1100 350];
end

if nargin < 7
    xTicks = [];
end

if nargin < 8
    xTickLabels = [];
end


%% =========================================================
% Determine algorithm names
%% =========================================================

T1 = T2{1};

if ~istable(T1)
    error('Each element of T2 must be a table.');
end

algNames = T1.Properties.VariableNames;

% Plot at most five algorithms, consistent with the original function.
K = min(numel(algNames), 5);

if K == 0
    error('The input tables contain no variables to plot.');
end


%% =========================================================
% Plot styles
%% =========================================================

S = getLineStylesUpTo5();


%% =========================================================
% Figure and layout
%% =========================================================

fig = figure( ...
    'Color', 'w', ...
    'Units', 'pixels', ...
    'Position', Pos);

% Tile 1: first graph
% Tile 2: second graph
% Tile 3: shared legend
t = tiledlayout( ...
    fig, ...
    1, ...
    3, ...
    'TileSpacing', 'compact', ...
    'Padding', 'compact');

ax = gobjects(1, 2);


%% =========================================================
% Plot the two tables
%% =========================================================

for i = 1:2

    Ti = T2{i};

    if ~istable(Ti)
        error('T2{%d} is not a table.', i);
    end

    if width(Ti) < K
        error( ...
            'T2{%d} has fewer than %d variables.', ...
            i, K);
    end

    if ~isequal( ...
            Ti.Properties.VariableNames(1:K), ...
            algNames(1:K))
        error( ...
            ['VariableNames of T2{%d} do not match ' ...
             'those of T2{1}.'], ...
            i);
    end

    [x, Y] = extractXYFromTable(Ti, K);

    if size(Y, 2) < K
        error( ...
            'The extracted data from T2{%d} have fewer than %d series.', ...
            i, K);
    end

    ax(i) = nexttile(t, i);

    hold(ax(i), 'on');
    grid(ax(i), 'on');
    box(ax(i), 'on');

    for k = 1:K

        plot( ...
            ax(i), ...
            x, ...
            Y(:, k), ...
            'Color', S(k).Color, ...
            'LineStyle', S(k).LineStyle, ...
            'Marker', S(k).Marker, ...
            'LineWidth', S(k).LineWidth, ...
            'MarkerSize', S(k).MarkerSize, ...
            'MarkerFaceColor', S(k).MarkerFaceColor, ...
            'MarkerEdgeColor', S(k).MarkerEdgeColor);

    end

    set( ...
        ax(i), ...
        'FontSize', 14, ...
        'LineWidth', 1.0);

    xlabel(ax(i), xLabelText);
    ylabel(ax(i), yLabelText);

    title( ...
        ax(i), ...
        plotTitles{i}, ...
        'FontSize', 16);

    if ~isempty(x)

        xMin = min(x);
        xMax = max(x);

        if xMin == xMax
            xlim(ax(i), [xMin - 0.5, xMax + 0.5]);
        else
            xlim(ax(i), [xMin, xMax]);
        end

    end

    if ~isempty(xTicks)
        xticks(ax(i), xTicks);
    end

    if ~isempty(xTickLabels)
        xticklabels(ax(i), xTickLabels);
    end

    if useFixedYLim
        ylim(ax(i), yLim);
    end

end


%% =========================================================
% Unify y-axis limits when yLim is not specified
%% =========================================================

if ~useFixedYLim

    yLimits = zeros(2, 2);

    for i = 1:2
        yLimits(i, :) = ylim(ax(i));
    end

    commonYLim = [ ...
        min(yLimits(:, 1)), ...
        max(yLimits(:, 2)) ...
    ];

    ylim(ax, commonYLim);

end


%% =========================================================
% Legend-only tile
%% =========================================================

axLegend = nexttile(t, 3);

axis(axLegend, 'off');
hold(axLegend, 'on');

legendHandles = gobjects(1, K);

for k = 1:K

    legendHandles(k) = plot( ...
        axLegend, ...
        nan, ...
        nan, ...
        'Color', S(k).Color, ...
        'LineStyle', S(k).LineStyle, ...
        'Marker', S(k).Marker, ...
        'LineWidth', S(k).LineWidth, ...
        'MarkerSize', S(k).MarkerSize, ...
        'MarkerFaceColor', S(k).MarkerFaceColor, ...
        'MarkerEdgeColor', S(k).MarkerEdgeColor);

end

lgd = legend( ...
    axLegend, ...
    legendHandles, ...
    algNames(1:K), ...
    'Location', 'west');

lgd.FontSize = 16;
lgd.Box = 'on';

end
