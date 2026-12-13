function [WL_C,WL_F1,ScoreInfo,MagInfo_ad] = FLiPS_decideChangePoint(NCS_ad,NCS_raw,Info,Method,FindChangePoints_ver)
  FuncName = 'FLiPS_decideChangePoint';
  if ~exist('Method','var')
    Method = "k_given";
  end

  %% argument
  Param = Info.Param;
  dataName = Param.dataset.name;
  D = Param.dataset.data;
  SegDB = Info.SegInfo.SegDB;
  Names = Info.SegInfo.SegDB_names;
  if isfield(Param.dataset,"margin")
    Margin = Param.dataset.margin;
  else
    Margin = floor(length(D)*0.01);  
    fprintf('[%s] The margin was set to 1% of the sequence length(%d).\n',FuncName,Margin);
  end

  CP_gt = Param.dataset.changePointList;
  hasClaSP = isfield(Param.dataset,'changePointList_CLaSP_unsupervised');
  if hasClaSP
    CP_ClaSP = Param.dataset.changePointList_CLaSP_unsupervised;
  else
    CP_ClaSP = [];
  end
  wlen =  Param.dataset.window_length;
  if size(CP_gt,1) > size(CP_gt,2)
    CP_gt = CP_gt';
  end

  %% SpikeletCP_findChangePoint_ver2_UcrPoly
     [CP_spikelet,CPindicator,CPindicator_names,MagInfo_ad,MagInfo_raw,CpInfo] = FLiPS_decideChangePoint_core(NCS_ad,NCS_raw,Info,Method);

     %% MagInfo_ad
     Mag = MagInfo_ad.magnitude;
     Index = Mag > 0;
     MagNeg = Mag;
     MagNeg(Index) = zeros(sum(Index),1);
     [maxNegAbs,maxNegAbs_pos] = max(abs(MagNeg));
     valRange_NCS_un1 = max(NCS_raw) - min(NCS_raw);
     maxNegAbs_max = abs(MagInfo_ad.magnitude_max(maxNegAbs_pos));
     %% MagInfo_raw
     MagInfo_raw = Spikelet_initialDecompositionWithSupportMaximum(NCS_raw,Inf);
     Mag_raw = MagInfo_raw.magnitude;
     Index = Mag_raw > 0;
     MagNeg_un1 = Mag_raw;
     MagNeg_un1(Index) = zeros(sum(Index),1);
     [maxNegAbs_un1,maxNegAbs_un1_pos] = max(abs(MagNeg_un1));

     magNegRatio = maxNegAbs/valRange_NCS_un1;
     magNegRatio_un1 = maxNegAbs_un1/valRange_NCS_un1;
     magNegRatio_max = maxNegAbs_max/valRange_NCS_un1;

     nnradius = Info.Param.NNradius;
     winPos2 = Info.Param.SegStatistics.positive2.Supp_median;
     magNegRatio_adjust = magNegRatio; 
     maxNegAbs_center = maxNegAbs_pos;
     if maxNegAbs_center < nnradius*winPos2 || maxNegAbs_center + nnradius*winPos2 -1 > length(D) 
      magNegRatio_adjust = maxNegAbs_max/valRange_NCS_un1;
     end


  %% score: Spikelet
  ROUND = 3;
  ann = containers.Map({1}, { CP_gt' }); 
  pred = sort(CP_spikelet,'ascend');
  [F1_wlen, P2_wlen, R2_wlen] = f_measure_ts(ann, pred, 'Margin', wlen, 'Alpha', 0.5);
  [F1_tlen, P2_tlen, R2_tlen] = f_measure_ts(ann, pred, 'Margin', Margin, 'Alpha', 0.5);

  covering = covering_ts(ann,pred,length(D));
  if exist('ROUND','var')
    Score = [covering,round(F1_tlen,ROUND),round(F1_wlen,ROUND)];
  else
    Score = [covering,F1_tlen,F1_wlen];
  end
  if hasClaSP
  % score: ClaSP
  pred = sort(CP_ClaSP,'ascend'); 
  [F1_wlen_clasp, P2_wlen_clasp, R2_wlen_clasp] = f_measure_ts(ann, pred, 'Margin', wlen, 'Alpha', 0.5);
  [F1_tlen_clasp, P2_tlen_clasp, R2_tlen_clasp] = f_measure_ts(ann, pred, 'Margin', Margin, 'Alpha', 0.5);
  % [F1_tlen_clasp, P2_tlen_clasp, R2_tlen_clasp] = f_measure_ts(ann, pred, 'Margin', floor(length(D)*0.01), 'Alpha', 0.5);
  covering_clasp = covering_ts(ann,pred,length(D));

  if exist('ROUND','var')
    Score_ClaSP = [covering_clasp,round(F1_tlen_clasp,ROUND),round(F1_wlen_clasp,ROUND)];
  else
    Score_ClaSP = [covering_clasp,F1_tlen_clasp,F1_wlen_clasp];
  end

  if covering > covering_clasp
    WL_C = 1;  WL_C_str = 'win';
  elseif covering == covering_clasp
    WL_C = 0;  WL_C_str = 'draw';  
  else
    WL_C = -1;  WL_C_str = 'lose';
  end

  if F1_tlen > F1_tlen_clasp
    WL_F1 = 1;  WL_F1_str = 'win';
  elseif F1_tlen == F1_tlen_clasp
    WL_F1 = 0;  WL_F1_str = 'draw';     
  else
    WL_F1 = -1;  WL_F1_str = 'lose';
  end

  WL = [WL_C,WL_F1];
  WL_str = ['CF(',WL_C_str,' ',WL_F1_str,')'];
  
    numCP_ClaSP = length(CP_ClaSP);
  else
    % No precomputed ClaSP predictions in the TXT benchmark.
    % Missing diagnostics are not scores for an empty prediction set.
    Score_ClaSP = [NaN,NaN,NaN];
    WL_C = NaN; WL_F1 = NaN; WL_str = 'CF(N/A N/A)';
    numCP_ClaSP = NaN;
  end

  ScoreInfo = struct;
  ScoreInfo.dataName = dataName; 
  ScoreInfo.WinLose.coverage = WL_C;
  ScoreInfo.WinLose.f1 = WL_F1;
  ScoreInfo.WinLose.str = WL_str;
  ScoreInfo.ts_length = length(D);
  ScoreInfo.window_length =  wlen;
  ScoreInfo.wl_clasp = wlen;
  ScoreInfo.wl_spikelet =  Param.SegStatistics.positive2.Supp_median;
  ScoreInfo.Margin = Margin;
  ScoreInfo.score.names = ["covering","f1_tlen","f1_wlen"];
  ScoreInfo.score.spikelet = Score; 
  ScoreInfo.score.clasp = Score_ClaSP;
  ScoreInfo.cps.spikelet = CP_spikelet;
  ScoreInfo.cps.clasp = CP_ClaSP;
  ScoreInfo.cps.gt = CP_gt;
  ScoreInfo.magnitude = Mag;
  ScoreInfo.magNegRatio = magNegRatio;
  ScoreInfo.magNegRatio_max = magNegRatio_max;
  ScoreInfo.magNegRatio_un1 = magNegRatio_un1;
  % ScoreInfo.magNegRatio_suppR = magNegRatio_suppR;
  ScoreInfo.magNegRatio_adjust = magNegRatio_adjust;
  ScoreInfo.NCS = NCS_ad;
  if exist('CpInfo','var')
    ScoreInfo.CpInfo = CpInfo;
  end
  % TableOutput
  TableOutput_names = ["wl_covering","wl_f1"...
                      ,"spikelet_covering","clasp_covering"...
                      ,"spikelet_f1","clasp_f1"...
                      ,"ts_length","wl_clasp","wl_spikelet"...
                      ,"cpsNum_gt","cpsNum_clasp","cpsNum_spikelet"...
                      ,CpInfo.CPindicatorGlobal_names];

  spikelet_covering = ScoreInfo.score.spikelet(ScoreInfo.score.names=="covering");
  spikelet_f1 =  ScoreInfo.score.spikelet(ScoreInfo.score.names=="f1_tlen");
  clasp_covering = ScoreInfo.score.clasp(ScoreInfo.score.names=="covering");
  clasp_f1 = ScoreInfo.score.clasp(ScoreInfo.score.names=="f1_tlen");
  TableOutput = [ScoreInfo.WinLose.coverage,ScoreInfo.WinLose.f1...
                       ,spikelet_covering,clasp_covering...
                       ,spikelet_f1,clasp_f1...
                       ,ScoreInfo.ts_length...
                       ,ScoreInfo.window_length...
                       ,ScoreInfo.wl_spikelet...
                       ,length(ScoreInfo.cps.gt)...
                       ,numCP_ClaSP...
                       ,length(ScoreInfo.cps.spikelet)...
                       ,CpInfo.CPindicatorGlobal];

  ScoreInfo.TableOutput = TableOutput;
  ScoreInfo.TableOutput_names = TableOutput_names;

end

function MagInfo = Spikelet_initialDecompositionWithSupportMaximum(D, W)
  MagInfo_org = Spikelet_generateInitialSpikelet_ver_02(D,W);
  MagInfo = MagInfo_org;
  MagInfo_fliupd = Spikelet_generateInitialSpikelet_ver_02(flipud(D),W);
  MagInfo.right = length(D) - flipud(MagInfo_fliupd.left)+1;

  MagLeft  = D - D(MagInfo.left);
  MagRight = D - D(MagInfo.right);
  Mag_max = sign(MagInfo.magnitude).*max(abs(MagLeft), abs(MagRight));
  MagInfo.magnitude_max = Mag_max;
end
