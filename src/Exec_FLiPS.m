function Exec_FLiPS(SegGenRule,DistMethod,NnRangeThr,PVnumList,DirPrefix,DataSetName,IdList,ExperimentFile)
  %{
 
 [BenchMark]
 Exec_FLiPS("winFree_da_nsr-30_pOn_cpm-vEstimate","PolyInEnbBlcCealLAC_SwDP",inf,[-2,2,-4,4],'NoPlot','UCR',1:75);
 Exec_FLiPS("winFree_da_nsr-30_pOn_cpm-vEstimate-minLlm-0p3","PolyInEnbBlcCealLAC",inf,[-2,2,-4,4],'NoPlot','FLOSS',1:32);
 Exec_FLiPS("winFree_da_nsr-30_pOn_cpm-kGiven","PolyInEnbBlcCealLAC_SwDP",inf,[-2,2,-4,4],'NoPlot','UCR',1:75);
 Exec_FLiPS("winFree_da_nsr-30_pOn_cpm-kGiven","PolyInEnbBlcCealLAC",inf,[-2,2,-4,4],'NoPlot','FLOSS',1:32);

  ----------------------------------
  %}
  Base_Dir = '..';
  FuncName = 'Exec_FLiPS';

  %% Directory
  Output_Dir = [Base_Dir,'/output'];
  DataSet_Dir = [Base_Dir,'/datasets_mat'];
  Data_Dir = [DataSet_Dir,'/',DataSetName];
  PVnumList_str = [];
  for i = 1:length(PVnumList)
    pv_i = PVnumList(i);
    if pv_i < 0
      PVnumList_str = [PVnumList_str,'p',num2str(abs(pv_i))];  
    else
      PVnumList_str = [PVnumList_str,num2str(abs(pv_i))];  
    end
  end
  % LocalDirName = [char(SegGenRule),'_',char(DistMethod),'_',PVnumList_str,'_',num2str(NnRangeThr)];
  % Apl_baseDir = [Work_Dir,'/',DataSetName,'/',LocalDirName]; FILE_createDir(Apl_baseDir);

  %% evaluation criteria
  
  %% parameters
  Arg = struct;
  % the range of nearest neighbor: When computing the distance profile, 
  % the search range for the nearest neighbor is set 
  % to be NnRange times the length of the target subsequence. 
  Arg.NnRangeThr = NnRangeThr;

  % ArgSegGenRule
  ArgSegGenRule = command2Arg_SegGenRule(SegGenRule);
  Arg = Arg_merge(Arg,ArgSegGenRule);
  % distance profile
  Param_distanceProfile = struct;
  Param_distanceProfile.subseqZnorm = "Raw"; Param_distanceProfile.subseqZnorm = "Znorm";
  Param_distanceProfile.exclustion_rate = 1; 
  
  Arg.Plot.cps = false; Arg.Plot.incNNpair = false; 
  if contains(DirPrefix,'NoPlot')
    Arg.Plot.segmentation = "NoPlot";   
  elseif contains(DirPrefix,'Cps')
    Arg.Plot.segmentation = "NoPlot";   
    Arg.Plot.cps = true;    
  end

  if isfield(ArgSegGenRule,"NNradius")
    Param_distanceProfile.NNradius = ArgSegGenRule.NNradius;
    if isfield(ArgSegGenRule,"NNradiusWallRange")
      Param_distanceProfile.NNradiusWallRange = ArgSegGenRule.NNradiusWallRange;
    end
  end
  Arg.distanceProfile = Param_distanceProfile;

  %% segment_selection
  Arg_segSelect = struct;
  Arg_segSelect.SegGenRule = SegGenRule; 
  Arg_segSelect.suppLen.DenoiseMagRatio = 0.25;
  Arg.segment_selection = Arg_segSelect;
  
  %% Testset restriction by znormBias
  Arg_znormBias = struct;
  Arg_znormBias.On = false;
  Arg.testSetRestriction.znormBias = Arg_znormBias;
  
  %% metric
  Arg_metric = struct;
  Arg_metric.method = DistMethod;
  Arg.metric = Arg_metric;  

  %% consecutive spike
  Arg.ConsecutiveSpike.PVnumList = PVnumList; 

  %% main loop
  % Basic benchmarks use the prepared TXT files and metadata row IDs.
  useTXT = FLiPS_isTXTBenchmark(DataSetName);
  if useTXT
    metadata = FLiPS_benchmarkMetadata(DataSetName);
    numSeries = numel(metadata);
  else
    RawDataList = dir([Data_Dir,'/*.mat']);
    numSeries = numel(RawDataList);
  end
  Time = numSeries;
  if ~exist('IdList','var')
    IdList = 1:numSeries;
  end
  if useTXT
    validateattributes(IdList, {'numeric'}, ...
      {'vector','nonempty','integer','>=',1,'<=',numSeries});
  end
  % should consistent with Info.TableOutput of Spikelet_MagInfo_segnemtation_ver_05 
  
  % for i = 1:2
  T_name = {}; T_true_cps = {}; T_found_cps = {}; T_ts_length=[]; T_window_size = []; T_margin = []; T_alpha = []; T_f1_score = []; T_covering_score = []; RunTime = [];
  SegTbl = [];
  for i = 1:length(IdList)    
    id_i = IdList(i);  
    if useTXT
      Dataset_i = FLiPS_loadBenchmark(DataSetName, metadata(id_i), id_i);
    else
      DatasetPath_i = [Data_Dir,'/',RawDataList(id_i).name];
      Dataset_i = load(DatasetPath_i);
    end
    D_i = Dataset_i.data;
    if ~isfield(Dataset_i,"margin")
      Dataset_i.margin = floor(length(D_i)*0.01);
      % fprintf('[%s] The margin was set to 1%% of the sequence length (%d).\n',FuncName,Dataset_i.margin); 
    end
    margin_i = Dataset_i.margin;
    window_length_i = Dataset_i.window_length;
    fprintf('%d: %s\n',id_i,Dataset_i.name);  

    %% Command
    Command = 'dist-Euc-Znorm_ScutMaTr-0p6_LScutMaTrFM-0p9';
    ArgPlus = command2Arg(Command); 
    Arg = Arg_merge(Arg,ArgPlus);

    % post processing of segment generation
    Arg.SuppCut_Mmedian = 3;
    Arg.Command = Command;
    % dataset
    Arg.dataset = Dataset_i;
    % Arg.Apl_baseDir = [Output_Dir,'/each/',num2str(id_i)];
    Arg.changePointList.gt = Dataset_i.changePointList;
    if isfield(Dataset_i,'changePointList_CLaSP_unsupervised')
      Arg.changePointList.ClaSP = Dataset_i.changePointList_CLaSP_unsupervised;
    else
      Arg.changePointList.ClaSP = [];
    end
    Arg.score.window_length = window_length_i;

    %% Spikelet decomposition
    startTime_i = tic; 
    ParamAprox = Arg2SpikeletParam(Arg);
    MagInfo_i = Spikelet_aproximation_ver_06(D_i, ParamAprox);

    %% segmentation
    Info_i = FLiPS_MagInfo_segnemtation(MagInfo_i,Arg);
    ScoreInfo_i = Info_i.ScoreInfo;  
    if i == 1
     TableOutput_names = ScoreInfo_i.TableOutput_names;   
     ScoreWL_names =  ["id",TableOutput_names];
     ScoreWL = NaN(length(IdList),length(ScoreWL_names));

     if isfield(ScoreInfo_i,"CpInfo")
         CPindicator_names = ScoreInfo_i.CpInfo.CPindicator_names;
         SegTbl_names =  ["id",TableOutput_names(1:2),CPindicator_names];
     end
    end
    ScoreWL(i,:) = [id_i,Info_i.ScoreInfo.TableOutput];

    time_i = toc(startTime_i);
    Time(id_i) = time_i;

    %% score f1
    data_length_i = length(Info_i.Param.dataset.data);
    T_name{end+1} = Info_i.Param.dataset.name;
    T_true_cps{end+1} = Info_i.cps.gt; 
    T_found_cps{end+1} =Info_i.cps.spikelet; 
    T_ts_length = [T_ts_length;data_length_i];
    T_window_size = [T_window_size; NaN]; 
    T_margin = [T_margin; margin_i]; 
    T_alpha = [T_alpha;0.5]; 
    % T_f1_score = [T_f1_score;NaN]; 
    % T_covering_score = [T_covering_score;NaN];
    T_f1_score = [T_f1_score;round(ScoreInfo_i.score.spikelet(ScoreInfo_i.score.names=="f1_tlen"),3)]; 
    T_covering_score = [T_covering_score;round(ScoreInfo_i.score.spikelet(ScoreInfo_i.score.names=="covering"),3)];
    RunTime = [RunTime;time_i];
    if isfield(ScoreInfo_i,"CpInfo")
       CPindicator = ScoreInfo_i.CpInfo.CPindicator;  

       if size(CPindicator,1) ~= 0
          CPindicator_pre = repmat([id_i,ScoreInfo_i.TableOutput(1:2)],size(CPindicator,1),1);
          SegTbl = [SegTbl; [CPindicator_pre,CPindicator]];
       else
         CPindicator_pre = [id_i,ScoreInfo_i.TableOutput(1:2)];  
         CPindicator_i = NaN(1,length(CPindicator_names));
         CPindicator_i(CPindicator_names=="found")= 0;
         SegTbl = [SegTbl; [CPindicator_pre,CPindicator_i]];
       end
    end

    %% save
    if Arg.Plot.segmentation ~= "NoPlot" || Arg.Plot.cps 
      dataId = id_i;  
      CP_rslt = ScoreInfo_i.cps.spikelet; 
      CP_gt = ScoreInfo_i.cps.gt;
      Param = Info_i.Param;
      name = Param.dataset.name;
      NCS_ad1 = Info_i.NonChangeScore.order1_adjust;
      NCS_un1 = Info_i.NonChangeScore.order1_raw;
      Penalty = Info_i.NonChangeScore.order1_penalty;
      D = Info_i.MagInfo.data_org;
      Mag = Info_i.MagInfo.magnitude;
      NcsMagNeg = ScoreInfo_i.magnitude;
      NcsMagNeg(NcsMagNeg > 0) = zeros(sum(NcsMagNeg > 0),1);
      
      fig_id = figure();
      Row = 3; Column = 2;
      subplot(Row,Column,1);
        plot((1:length(D)),D); xlim([1 length(D)]);
        hold on; CP_str = [];
        for cp = 1:length(CP_gt)
         cp_gt_cp = CP_gt(cp);
         CP_str = [CP_str,' ',num2str(cp_gt_cp)];
         xline(cp_gt_cp ,'k:','LineWidth',1.5);
        end
        title('raw data')
      subplot(Row,Column,3);
        plot((1:length(NCS_ad1)),NCS_ad1); xlim([1 length(NCS_ad1)]);
        hold on; CP_str = [];
        for cp = 1:length(CP_rslt)
         CP_rslt_cp = CP_rslt(cp);
         CP_str = [CP_str,' ',num2str(CP_rslt_cp)];
         xline(CP_rslt_cp,'r:','LineWidth',1.5);
        end
        title('Non-Change Evidence Curve (NCEC)')
     subplot(Row,Column,5);
        plot((1:length(NcsMagNeg)),NcsMagNeg); xlim([1 length(NcsMagNeg)]);
        title('Negative Magnitue of NCEC');
     subplot(Row,Column,2);
        plot((1:length(Mag)),Mag); xlim([1 length(Mag)]);
        title('Magnitude of raw data');
     subplot(Row,Column,4);
        plot((1:length(NCS_un1)),NCS_un1); xlim([1 length(NCS_un1)]);
        title('NCEC without Penalty');
     subplot(Row,Column,6);
        plot((1:length(Penalty)),Penalty); xlim([1 length(Penalty)]);
        title('Penalty');
     title_add = [];   
     if ~contains(DistMethod,"LAC")
       dist_str = 'dist=Non-LAC';
     else
       dist_str = 'dist=standard-LAC';  
     end
  
     Title = [Param.dataset.name,' '...
             ,dist_str...
             ,' coverage=',num2str(round(ScoreInfo_i.score.spikelet(ScoreInfo_i.score.names=="covering"),3))...
             , ' f1=', num2str(round(ScoreInfo_i.score.spikelet(ScoreInfo_i.score.names=="f1_tlen"),3))];
     Fig_figtitle(strrep(Title,'_','\_'));  
     
     end
  end

 %% score
 if useTXT
   true_cps_str = cellfun(@formatCPList,T_true_cps,'UniformOutput',false);
   found_cps_str = cellfun(@formatCPList,T_found_cps,'UniformOutput',false);
 else
 true_cps_str  = cellfun(@(v) "[" + join(string(v), ",") + "]", ...
                        T_true_cps,  'UniformOutput', false);
 found_cps_str = cellfun(@(v) "[" + join(string(v), ",") + "]", ...
                        T_found_cps, 'UniformOutput', false);
 
 end

 Tout = table( ...
      transpose(T_name), ...
      transpose(true_cps_str),...
      transpose(found_cps_str),...
      T_ts_length,...
      T_window_size,...
      T_margin,...
      T_alpha, ...
      T_f1_score, ...
      T_covering_score, ...
      RunTime,...
      'VariableNames', {'name','true_cps','found_cps','ts_length','Window_size','margin','alpha','f1_score','covering_score','RunTime'} ...
     );
   ResultFileName = 'FLiPS';
   if ~exist(Output_Dir,'dir'), mkdir(Output_Dir); end
   % Keep the original output path for existing scripts.
   outputFile = [Output_Dir,'/',ResultFileName,'.csv'];
   writetable(Tout, outputFile);
   if nargin>=8 && ~isempty(ExperimentFile)
     % Experiment-specific path; do not overwrite a standard benchmark result.
     [experimentDir,experimentName,experimentExt]=fileparts(char(ExperimentFile));
     if ~isequal(IdList(:).',1:numSeries)
       experimentName=[experimentName,'_id_',char(join(string(IdList(:).'),'_'))];
     end
     experimentDir=fullfile(Output_Dir,experimentDir);
     if ~isfolder(experimentDir), mkdir(experimentDir); end
     writetable(Tout,fullfile(experimentDir,[experimentName,experimentExt]));
   elseif useTXT
     % Also save non-overlapping results by benchmark and method.
     if contains(SegGenRule,'cpm-kGiven')
       ResultFileName = 'FLiPS-K';
     elseif strcmp(DataSetName,'MIT-BIH-Arr') && contains(SegGenRule,'pOff')
       ResultFileName = 'FLiPS-P';
     end
     % Preserve distinct default and shape-only results for real-data demos.
     if any(strcmp(DataSetName,{'mHealth','MIT-BIH-Arr','MIT-BIH-VE'})) && ...
         ~contains(DistMethod,'LAC')
       ResultFileName = [ResultFileName,'_ShapeOnly'];
     end
     % Preserve each Controllability distance configuration independently.
     if ~isempty(regexp(DataSetName, '^Controllability_(Amp|Supp|Dynamics)_(shapeGT|attrGT)$', 'once'))
       if strcmp(DistMethod,'PolyInEnbBlcCeal')
         ResultFileName = 'FLiPS_ShapeOnly';
       elseif any(strcmp(DistMethod,{'PolyInEnbBlcCealA','PolyInEnbBlcCealL','PolyInEnbBlcCealC'}))
         ResultFileName = 'FLiPS_AttributeAware';
       else
         error('Unexpected Controllability distance: %s',DistMethod);
       end
     end
     if ~isequal(IdList(:).',1:numSeries)
       ResultFileName = [ResultFileName,'_id_', ...
           char(join(string(IdList(:).'),'_'))];
     end
     DatasetOutputDir = fullfile(Output_Dir, DataSetName);
     if ~exist(DatasetOutputDir,'dir'), mkdir(DatasetOutputDir); end
     writetable(Tout, fullfile(DatasetOutputDir,[ResultFileName,'.csv']));
   end

   spikelet_covering = mean(Tout.covering_score,'omitnan');
   spikelet_f1 = mean(Tout.f1_score,'omitnan');
   fprintf('[Total: file_num=%d] (covering, f1) = (%.3g, %.3g)\n',length(IdList),spikelet_covering,spikelet_f1);

end

function Arg = command2Arg_SegGenRule(SegGenRule)
  Arg = struct;
  Split = regexp(SegGenRule,'_','split');
  for i = 1:length(Split)
    Arg_i = Split{i};
    if length(Arg_i) >= 5 && strcmp(Arg_i(1:4),'nsr-')  
       nsr_i = Arg_i(5:end);   
       nsrSplit_i = regexp(nsr_i,'-','split');
       if length(nsrSplit_i) >= 1
         Arg.NNradius = str2num(strrep(nsrSplit_i{1},'p','.'));  
       end 
       if length(nsrSplit_i) >= 2
          Arg.NNradiusWallRange = str2num(strrep(nsrSplit_i{2},'p','.'));  
       end
       Arg.NNrangeType = "variable";
    elseif length(Arg_i) >= 6 && strcmp(Arg_i(1:5),'fnsr-') 
       fnsr_i = Arg_i(6:end);   
       fnsrSplit_i = regexp(fnsr_i,'-','split');
       Arg.NNradius = str2num(strrep(fnsrSplit_i{1},'p','.'));     
       Arg.NNrangeType = "fixed";
    elseif length(Arg_i) == 3 && strcmp(Arg_i(1:3),'pOn')
      Arg.Penalty = true;  
    elseif length(Arg_i) == 4 && strcmp(Arg_i(1:4),'pOff')
      Arg.Penalty = false;  
    elseif length(Arg_i) == 3 && strcmp(Arg_i(1:3),'NNw') 
      Arg.NNweight = true;  
    elseif length(Arg_i) >= 5 && strcmp(Arg_i(1:4),'cpm-')
      Arg.ChangePointMethod = string(Arg_i(5:end));  
    elseif length(Arg_i) >= 5 && strcmp(Arg_i(1:4),'dim-')
       dim_i = Arg_i(5:end);   
       dimSplit_i = regexp(dim_i,'-','split');
       Arg.Poly.dim = [str2num(dimSplit_i{1}),str2num(dimSplit_i{2})];
    end
  end
end

function Arg = command2Arg(Command)
  Arg = struct;
  Split = regexp(Command,'_','split');
  for i = 1:length(Split)
    Arg_i = Split{i};
    if length(Arg_i) >= 10 && strcmp(Arg_i(1:9),'ScutMaTr-')  
      Arg.SuppCutMaTr = str2num(strrep(Arg_i(10:end),'p','.'));
      Arg.SuppCutMaTr_ord = i; 
    elseif length(Arg_i) >= 13 && strcmp(Arg_i(1:12),'SCutSuppLen-') 
      Arg.SuppCutSuppLen = str2num(Arg_i(13:end));
      Arg.SuppCutSuppLen_ord = i;
    elseif length(Arg_i) >= 13 && strcmp(Arg_i(1:12),'LScutMaTrFM-')  
      Arg.LegSuppCutMaTrFM = str2num(strrep(Arg_i(13:end),'p','.'));
      Arg.LegSuppCutMaTrFM_ord = i;
    elseif length(Arg_i) >= 7 && strcmp(Arg_i(1:6),'Spike-') 
      Arg.SpikeType= Arg_i(7:end);    
    elseif length(Arg_i) >= 8 && strcmp(Arg_i(1:7),'Select-') 
      Hyphen_i = Arg_i(8:end);   
      Split_i = regexp(Hyphen_i,'-','split');
      Arg.SelectMethod = Split_i{1};
      Arg.SelectParam = str2num(strrep(Split_i{2},'p','.'));
    elseif length(Arg_i) >= strcmp(Arg_i(1:5),'dist-')
       Hyphen_i = Arg_i(6:end);   
       Split_i = regexp(Hyphen_i,'-','split');
       Arg.dist = Split_i{1};
       Arg.subseq_norm = Split_i{2};     
    end
  end
end

function ParamAprx = Arg2SpikeletParam(Arg)
  % The order of the fields in if-statements is the same as the order of operations.
  Operation = struct;
  OS = {};  OSname = []; OsOrd = [];
  if isfield(Arg,"SuppCutMaTr")
    OsOrd = [OsOrd, Arg.SuppCutMaTr_ord];
    OS =  [OS,'restrictSupportByMagnitudeRatio'];  
    Operation.restrictSupportByMagnitudeRatio.magnitude_ratio = Arg.SuppCutMaTr;
    OSname = [OSname,"_RSMR"];
  end
  if isfield(Arg,"LegSuppCutMaTrFM")
    OsOrd = [OsOrd, Arg.LegSuppCutMaTrFM_ord];  
    OS = [OS,'restrictSupportByLegMagnitudeRatioFirstMinimum'];   
    OSname = [OSname,"_RSLMRFM"];  
    Operation.restrictSupportByLegMagnitudeRatioFirstMinimum.magnitude_ratio = Arg.LegSuppCutMaTrFM;
  end
  if isfield(Arg,"SuppCutSuppLen") 
    OsOrd = [OsOrd, Arg.SuppCutSuppLen_ord];  
    OS = [OS,'restrictSupportBySupportLength'];
    OSname = [OSname,"_RSSL"];  
    Operation.restrictSupportBySupportLength.length = Arg.SuppCutSuppLen;
  end
  [SortedVal,sortedOrd] = sort(OsOrd,"ascend");

  Operation.operation_sequence = OS(sortedOrd);
  OSname_sorted = OSname(sortedOrd);
  OSname_str = [];
  for i = 1:length(OSname_sorted)
    OSname_str = [OSname_str,char(OSname_sorted(i))];
  end
  Operation.operation_name = OSname_str;
  ParamAprx = struct;
  ParamAprx.operation = Operation;
end

function Arg = Arg_merge(Arg,ArgPlus)
  fieldNames = fieldnames(ArgPlus);
  for fn = 1:length(fieldNames)
     Arg.(fieldNames{fn}) = ArgPlus.(fieldNames{fn});
  end
end

function s = formatCPList(v)
  % Preserve the actual CP order and serialize empty sets explicitly.
  a = sprintf('%d,',v(:));
  if ~isempty(a), a(end) = []; end
  s = ['[',a,']'];
end
