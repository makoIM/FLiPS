function Fig_FLiPS_FourVariations(Option)
%{
cd ./src;
Fig_FLiPS_FourVariations("runTimeSecMean");
Fig_FLiPS_FourVariations("runTimeRatio");
Fig_FLiPS_FourVariations("LNNS");
Fig_FLiPS_FourVariations("PolyDim");
Fig_FLiPS_FourVariations("PVnumber");
%}

  %% common parameters
  Pos =  [100 100 1200 300]; 
  AblationType =  Option; 
  ResultBaseDir = '../results';
  %% repeat concatenation
  if Option == "runTimeRatio"
    OutputDir = ResultBaseDir; 
    TypeCsvXlabTtl_1 = {"Repeat"...
                   ,[ResultBaseDir,'/runtime/repeat/FLOSS/','runTime_relativeMean.csv'] ...
                   ,'Repeat concat. count'...
                   ,'Repeat (FLOSS)'};
    TypeCsvXlabTtl_2 = {"Repeat"...
                   ,[ResultBaseDir,'/runtime/repeat/UCR/','runTime_relativeMean.csv'] ...
                   ,'Repeat concat. count'...
                   ,'Repeat (UCR) '};
    TypeCsvXlabTtl_3 = { "upsampling"...
                   ,[ResultBaseDir,'/runtime/upsampling/FLOSS/','runTime_relativeMean.csv'] ...
                   ,'Upsampling factor' ...
                   'Upsampling (FLOSS)',};
    TypeCsvXlabTtl_4 = { "upsampling"...
                    ,[ResultBaseDir,'/runtime/upsampling/UCR/','runTime_relativeMean.csv'] ...
                   ,'Upsampling factor'...
                   ,'Upsampling (UCR)'};
    TypeCsvXlabTtl_cell = {TypeCsvXlabTtl_1,TypeCsvXlabTtl_2,TypeCsvXlabTtl_3,TypeCsvXlabTtl_4};
    % TypeCsvXlabTtl_cell = {TypeCsvXlabTtl_3,TypeCsvXlabTtl_4};
    fig = plot_runtime_for4Variations(TypeCsvXlabTtl_cell,Pos);
  elseif Option == "runTimeSecMean"
    OutputDir = ResultBaseDir; 
    TypeCsvXlabTtl_1 = {"Repeat"...
                   ,[ResultBaseDir,'/runtime/repeat/FLOSS/','runTime.csv'] ...
                   ,'Repeat concat. count'...
                   ,'Repeat (FLOSS)'};
    TypeCsvXlabTtl_2 = {"Repeat"...
                   ,[ResultBaseDir,'/runtime/repeat/UCR/','runTime.csv'] ...
                   ,'Repeat concat. count'...
                   ,'Repeat (UCR) '};
    TypeCsvXlabTtl_3 = { "upsampling"...
                   ,[ResultBaseDir,'/runtime/upsampling/FLOSS/','runTime.csv'] ...
                   ,'Upsampling factor' ...
                   'Upsampling (FLOSS)',};
    TypeCsvXlabTtl_4 = { "upsampling"...
                    ,[ResultBaseDir,'/runtime/upsampling/UCR/','runTime.csv'] ...
                   ,'Upsampling factor'...
                   ,'Upsampling (UCR)'};
    TypeCsvXlabTtl_cell = {TypeCsvXlabTtl_1,TypeCsvXlabTtl_2,TypeCsvXlabTtl_3,TypeCsvXlabTtl_4};
    % TypeCsvXlabTtl_cell = {TypeCsvXlabTtl_3,TypeCsvXlabTtl_4};
    fig = plot_runtime_for4Variations(TypeCsvXlabTtl_cell,Pos);   
  elseif Option == "LNNS"
    % OutputDir = AbrationBaseDir;   
    Xlabel = 'local NN scope'; 
    Ylim = [0.3,1.0];
    T_floss = readSensitivitySummary(ResultBaseDir,'LNNS','FLOSS');
    T_ucr = readSensitivitySummary(ResultBaseDir,'LNNS','UCR');
    fig = plot_ablation_for4Variations(T_floss,T_ucr,Xlabel,Ylim,Pos);
   
  elseif Option == "PolyDim"
    % OutputDir = AbrationBaseDir;      
    Xlabel = 'Polynomial degree'; 
    Ylim = [0.5,1.0];
    T_floss = readSensitivitySummary(ResultBaseDir,'PolyDim','FLOSS');
    T_ucr = readSensitivitySummary(ResultBaseDir,'PolyDim','UCR');
    fig = plot_ablation_for4Variations(T_floss,T_ucr,Xlabel,Ylim,Pos);
   
  elseif Option == "PVnumber"
    % OutputDir = AbrationBaseDir;    
    Xlabel = 'PV number'; 
    Ylim = [0.5,1.0];
    T_floss = readSensitivitySummary(ResultBaseDir,'PVnumber','FLOSS');
    T_ucr = readSensitivitySummary(ResultBaseDir,'PVnumber','UCR');
    fig = plot_ablation_for4Variations(T_floss,T_ucr,Xlabel,Ylim,Pos);

  end
    
  % Save outputs
  % saveas(fig, [OutputDir,'/',AblationType,'.fig']);
  % saveas(fig, [OutputDir,'/',AblationType,'.svg']);
  % close(fig);
   
end

function fig_id = plot_runtime_for4Variations(TypeCsvXlabTtl_cell,Pos)
    fig_id = figure('Color', 'w','Units','pixels','Position',Pos);
    t = tiledlayout(fig_id, 1, 4);  

    for i = 1:length(TypeCsvXlabTtl_cell)
      TypeCsvXlabTtl_i = TypeCsvXlabTtl_cell{i};
      type_i = TypeCsvXlabTtl_i{1};
      csv_i = TypeCsvXlabTtl_i{2};
      Xlabel_i = TypeCsvXlabTtl_i{3};
      Title_i = TypeCsvXlabTtl_i{4};
     
      T_i = readtable(csv_i);
      T_i = T_i(~strcmpi(strtrim(string(T_i.name)),"average"),:);
      if type_i == "Repeat"
        RowNames_i = cellstr(string(1:width(T_i)-1));    
      elseif type_i == "upsampling"
        RowNames_i =  cellstr(string([1,5*(1:(width(T_i)-2))]));    
      end
      x = 1:numel(RowNames_i);
      colMean = mean(T_i{:, vartype('numeric')}, 1);

      nexttile;
      plot_lineGraph(x,colMean,Xlabel_i,RowNames_i,Title_i)
    end
end

function fig_id = plot_runtimeSum_for4Variations(TypeCsvXlabTtl_cell,Pos)
    fig_id = figure('Color', 'w','Units','pixels','Position',Pos);
    t = tiledlayout(fig_id, 1, 4);  

    for i = 1:length(TypeCsvXlabTtl_cell)
      TypeCsvXlabTtl_i = TypeCsvXlabTtl_cell{i};
      type_i = TypeCsvXlabTtl_i{1};
      csv_i = TypeCsvXlabTtl_i{2};
      Xlabel_i = TypeCsvXlabTtl_i{3};
      Title_i = TypeCsvXlabTtl_i{4};
     
      T_i = readtable(csv_i);
      T_i = T_i(~strcmpi(strtrim(string(T_i.name)),"average"),:);
      if type_i == "Repeat"
        RowNames_i = cellstr(string(1:width(T_i)-1));    
      elseif type_i == "upsampling"
        RowNames_i =  cellstr(string([1,5*(1:(width(T_i)-2))]));    
      end
      x = 1:numel(RowNames_i);
      colMean = sum(T_i{:, vartype('numeric')}, 1);

      nexttile;
      plot_lineGraph(x,colMean,Xlabel_i,RowNames_i,Title_i)
    end
end

function  fig_id = plot_ablation_for4Variations(T_floss,T_ucr,Xlabel,Ylim,Pos)
    fig_id = figure('Color', 'w','Units','pixels','Position',Pos);
    t = tiledlayout(fig_id, 1, 4);
    
    RowNames = T_floss.Properties.RowNames;
    assert(isequal(RowNames,T_ucr.Properties.RowNames),'Sensitivity labels differ between benchmarks.');
    x = 1:numel(RowNames);
    f1_floss = T_floss.f1_score;
    coverage_floss = T_floss.covering_score;

    f1_ucr = T_ucr.f1_score;
    coverage_ucr = T_ucr.covering_score;
    
    nexttile;
      y = f1_floss; Title = 'F1 (FLOSS)';
      plot_lineGraph(x,y,Xlabel,RowNames,Title,Ylim);

    nexttile;
      y = f1_ucr; Title = 'F1 (UCR)';
      plot_lineGraph(x,y,Xlabel,RowNames,Title,Ylim);

    nexttile;
      y = coverage_floss; Title = 'Coverage (FLOSS)';
      plot_lineGraph(x,y,Xlabel,RowNames,Title,Ylim);

    nexttile;
      y = coverage_ucr; Title = 'Coverage (UCR)';
      plot_lineGraph(x,y,Xlabel,RowNames,Title,Ylim);
    
end

function plot_lineGraph(x,y,Xlabel,RowNames,Title,Ylim)
      plot(x, y, '-o', 'LineWidth', 1.5);
      grid on;
      if exist('Ylim','var')
        ylim(Ylim);
      end
      set(gca, 'FontSize', 18);      % Tick labels
      xlabel(Xlabel, 'FontSize', 20);
      xticks(1:numel(RowNames))
      xticklabels(RowNames)
      title(Title);
end
function T = readSensitivitySummary(root,kind,benchmark)
    file = fullfile(root,'sensitivity',kind,benchmark,'summarized_score.csv');
    % Use explicit CSV import options: PV labels mix numeric-looking
    % entries (2, -2) with text entries ((-2 2), (2 -2 4 -4)).
    % Do not rely on automatic header/type inference or the name Row.
    opts = delimitedTextImportOptions('NumVariables',3);
    opts.DataLines = [2 Inf];
    opts.Delimiter = ',';
    opts.VariableNames = {'Label','f1_score','covering_score'};
    opts.VariableTypes = {'string','double','double'};
    opts.ExtraColumnsRule = 'error';
    opts.EmptyLineRule = 'skip';
    T = readtable(file,opts);
    labels = strtrim(T.Label);
    if strcmp(kind,'PolyDim')
        % Historical CSV label 18 denotes the measured pair [16,18].
        % The horizontal axis is the degree for PV = +/-2.
        labels(labels == "18") = "16";
    end
    assert(numel(unique(labels)) == height(T),'Duplicate sensitivity labels: %s',file);
    T.Label = [];
    T.Properties.RowNames = cellstr(labels);
end
