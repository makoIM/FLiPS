function [CP,Info_NCEC] = SpikeletCP_NCEC_selectChangePoint(NCS_ad,NCS_raw,Info,Method)
  SegStatistics = Info.Param.SegStatistics;
  NNradius = Info.Param.NNradius;
  Penalty = NCS_raw - NCS_ad;  
  %% Segstatistics
  SegDB = Info.SegInfo.SegDB;
  SegDB_names =  Info.SegInfo.SegDB_names;
 
  PV2_suppPos_median = SegStatistics.positive2.Supp_median;
  PV2_suppNeg_median = SegStatistics.negative2.Supp_median;
  Thr_winLen_PV2 = round((PV2_suppPos_median + PV2_suppNeg_median)/2);
  
  SegCenter_positive2 = SegDB(SegDB(:,SegDB_names=="type")==2,SegDB_names=="center");
  SegCenter_negative2 = SegDB(SegDB(:,SegDB_names=="type")==-2,SegDB_names=="center");
  SegCenter_positive2 = sort(SegCenter_positive2,"ascend");
  SegCenter_negative2 = sort(SegCenter_negative2,"ascend");
  PV2_suppPos_median = mean(diff(SegCenter_positive2));
  PV2_suppNeg_median = mean(diff(SegCenter_negative2));
  Thr_winLen_interval = round((PV2_suppPos_median + PV2_suppNeg_median)/2);

  Thr_winLen_PvAll = round(mean(SegDB(:,SegDB_names=="length")));
  
  SegStatisticsMethod = "Pv2"; % SegStatisticsMethod = "interval"; SegStatisticsMethod = "PvAll";
  if SegStatisticsMethod == "Pv2"
     Thr_winLen = Thr_winLen_PV2;
  elseif SegStatisticsMethod == "interval"
     Thr_winLen = Thr_winLen_interval;
  elseif SegStatisticsMethod == "PvAll"
     Thr_winLen = Thr_winLen_PvAll;
  end
  ProximityRadius = Thr_winLen*NNradius;
  ProximityRadius_PV2 = Thr_winLen_PV2*NNradius;
  ProximityRadius_PvAll = Thr_winLen_PvAll*NNradius;
  ProximityRadius_interval = Thr_winLen_interval*NNradius;

  %% parameters
  ArgM = command2Arg_Method(Method);
  Thr_restrictSupportByMagnitude_magnitude = 0.5;
  % Thr_cutCpByIntervalPerWinLen = 0;

  if isfield(ArgM,"FIXED_ValleyMagSelectMinimum")
    Thr_ValleyMagSelectMinimum_fixed = ArgM.FIXED_ValleyMagSelectMinimum;
    FIXED_ValleyMagSelectMinimum = true; 
  else
    FIXED_ValleyMagSelectMinimum = false;
  end
  if isfield(ArgM,"Thr_ValleyMagSelectMinimum_LowerLimit")
    Thr_ValleyMagSelectMinimum_LowerLimit = ArgM.Thr_ValleyMagSelectMinimum_LowerLimit;   
  else
    Thr_ValleyMagSelectMinimum_LowerLimit = 0.2; % default value
  end
  
  FIXED_ValleyMagSelectBasis = true;  FIXED_ValleyMagSelectBasis = false;
  Thr_ValleyMagSelectBasis_fixed = 0.45;

  Strat_SegMagRange = "adjacentCPcand"; % Strat_SegMagRange = "support";
  Thr_segMagSumRatioMax_adjacent = 1.00; % Thr_segMagSumRatioMax_adjacent = 0.5;  Thr_segMagSumRatioMax_adjacent = 0;
  Thr_segMagSumRatioMax_support = 0.25; % Thr_segMagSumRatioMax_support = 0;
  Strat_SegMagRange_SuppWinRatio = 10;
  
  %% statistics
  Thr_TerminalCut_length = round(Thr_winLen*NNradius/2);
  %% AD_sym: spike decomposition
  ValAmp_NcsRaw = max(NCS_raw) - min(NCS_raw);

  Operation = struct;
  Operation.initial = 'symmetric';
  Operation.operation_sequence =  {'restrictSupportByMagnitude'};
  Operation.operation_name = '_ResSM';
  Operation.restrictSupportByMagnitude.magnitude = ValAmp_NcsRaw*Thr_restrictSupportByMagnitude_magnitude;

  ParamAprx = struct;
  ParamAprx.operation = Operation;
  MagInfo_ad_sym = Spikelet_aproximation_ver_06(NCS_ad, ParamAprx);

  Mag_ad_sym = MagInfo_ad_sym.magnitude;
  Left_ad_sym = MagInfo_ad_sym.left;
  Right_ad_sym = MagInfo_ad_sym.right;
  MagLeft_ad_sym = NCS_ad - NCS_ad(Left_ad_sym);
  MagRight_ad_sym = NCS_ad - NCS_ad(Right_ad_sym);
  MagMax_ad_sym = sign(Mag_ad_sym).*max(abs(MagLeft_ad_sym),abs(MagRight_ad_sym)); 

  MagNeg_ad_sym = Mag_ad_sym; 
  MagNeg_ad_sym(Mag_ad_sym >  0) = zeros(sum((Mag_ad_sym >  0)),1);

  Val_ad_sym = (NCS_ad-min(NCS_ad))/(max(NCS_ad)-min(NCS_ad));
  ValleyMag_ad = abs(MagNeg_ad_sym)/ValAmp_NcsRaw;
  ValleyMagMax_ad = abs(MagMax_ad_sym)/ValAmp_NcsRaw;

  MagNegOneside_ad_sym = MagMax_ad_sym; 
  MagNegOneside_ad_sym(MagMax_ad_sym >  0) = zeros(sum((MagMax_ad_sym >  0)),1);

  %% Raw_sys:    (may can replace Raw_os with Raw_sys ) 
  Operation = struct;
  Operation.initial = 'symmetric';
  Operation.operation_sequence =  {};
  Operation.operation_name = '_initialSymmetric';
  ParamAprx = struct;
  ParamAprx.operation = Operation;
  MagInfo_raw_sym = Spikelet_aproximation_ver_06(NCS_raw,ParamAprx);
  
  Mag_raw_sym = MagInfo_raw_sym.magnitude;
  Index = Mag_raw_sym > 0;
  MagNeg_raw_sym = Mag_raw_sym;
  MagNeg_raw_sym(Index) = zeros(sum(Index),1);
  ValleyMag_raw = abs(MagNeg_raw_sym)/ValAmp_NcsRaw; 

  [minVal_raw, minPos_raw] = min(MagNeg_raw_sym); 
  mag_raw2raw_sym = abs(minVal_raw)/(max(NCS_raw)-min(NCS_raw));
  RawVal_ratio = NCS_raw/(max(NCS_raw)-min(NCS_raw));

  %% penalty
  Operation = struct;
  Operation.initial = 'symmetric';
  Operation.operation_sequence =  {};
  Operation.operation_name = '_initialSymmetric';
  ParamAprx = struct;
  ParamAprx.operation = Operation;
  MagInfo_penalty_sym = Spikelet_aproximation_ver_06(Penalty,ParamAprx);
  Mag_penalty_sym = MagInfo_penalty_sym.magnitude;  
  Mag_penalty_sym_positive = zeros(length(Mag_penalty_sym),1);
  Mag_penalty_sym_positive(Mag_penalty_sym>0) = Mag_penalty_sym(Mag_penalty_sym>0)/(max(NCS_raw)-min(NCS_raw));

  %% Valley Ad
  ValleyMagPos_index = find(ValleyMag_ad > 0);
  ValleyMagPos_val = ValleyMag_ad(ValleyMagPos_index); % kokokara

  %% Zero fileter
  %{
  opts.minTheta = 0.1;  % 
  opts.k = 6;
  opts.trimFrac = 0.7;
  MagForZerofilter = SpikeletCP_ValleyMag_detectNoiseFloorThreshold(ValleyMagPos_val,opts);
  MagZero_pos = find(ValleyMag_ad > MagForZerofilter);
  MagZero_val = ValleyMag_ad(MagZero_pos);
  meanInterval_zero = mean(diff(MagZero_pos))/Thr_winLen;
  medianMag_zero = median(MagZero_val);
  %}
  %% Thr_ValleyMagSelectMinimum
  opts.minTheta = Thr_ValleyMagSelectMinimum_LowerLimit;  % 
  opts.k = 6;
  opts.trimFrac = 0.7;

  Est_ValleyMagSelectMinimum = SpikeletCP_ValleyMag_detectNoiseFloorThreshold(ValleyMagPos_val,opts);
  if FIXED_ValleyMagSelectMinimum
    Thr_ValleyMagSelectMinimum = Thr_ValleyMagSelectMinimum_fixed;
  else
    Thr_ValleyMagSelectMinimum = Est_ValleyMagSelectMinimum;
  end
  
  %% CPcand
  CPcand = find(ValleyMag_ad > Thr_ValleyMagSelectMinimum);
  ExistOverMinimum = length(CPcand) >= 1;
  if isempty(CPcand)
    CPcand = find(ValleyMag_ad > Est_ValleyMagSelectMinimum); 
    if isempty(CPcand)
       opts.minTheta = 0.2;  % 
       opts.k = 6;
       opts.trimFrac = 0.7;

       Est_ValleyMagSelectMinimum = SpikeletCP_ValleyMag_detectNoiseFloorThreshold(ValleyMagPos_val,opts);
       CPcand = find(ValleyMag_ad > Est_ValleyMagSelectMinimum);
    end
  end
  CPcand_val = ValleyMag_ad(CPcand);

  if FIXED_ValleyMagSelectBasis
    Thr_ValleyMagSelectBasis = Thr_ValleyMagSelectBasis_fixed;
  else
   try
       K = 2;
       [ValleyMagSelectBasis_est, idx, edges] = SpikeletCP_thresholdByKmeans(ValleyMag_ad(CPcand),K);
       if 0.3 <= ValleyMagSelectBasis_est && ValleyMagSelectBasis_est <= 0.45
         Thr_ValleyMagSelectBasis = ValleyMagSelectBasis_est;
       elseif ValleyMagSelectBasis_est > 0.45
         Thr_ValleyMagSelectBasis = 0.45;
       elseif ValleyMagSelectBasis_est < 0.3
         Thr_ValleyMagSelectBasis = 0.3;  
       end
     catch
       Thr_ValleyMagSelectBasis = 0.45;
       ValleyMagSelectBasis_est = NaN;
   end
  end

  DEBUG_vEstimate = true; DEBUG_vEstimate = false;
     if DEBUG_vEstimate
       Row = 2; Column = 1;
       fig_id = figure();
       subplot(Row,Column,1); histogram(ValleyMagPos_val); 
         xline(Thr_ValleyMagSelectMinimum,'r:');
         title(num2str(length(CPcand)));
         ValleyMagSelectBasis_val   = ValleyMag_ad(ValleyMag_ad > Thr_ValleyMagSelectBasis);
       subplot(Row,Column,2); histogram(ValleyMag_ad(CPcand)); 
       xline(Thr_ValleyMagSelectBasis,'r:');
       title(num2str(length(ValleyMagSelectBasis_val)));
     end

  %% zero filter
  Max_valleyMag_raw = max(abs(ValleyMag_raw));
  [Max_valleyMag_ad,center_principle] =  max(abs(ValleyMag_ad));
  TSlen_perPR = length(NCS_ad)/ProximityRadius_interval;
  ValleyFreq2 = (sum(abs(ValleyMag_ad) >= 0.2)*ProximityRadius_interval)/length(NCS_ad);
  ValleyFreq1 = (sum(abs(ValleyMag_ad) >= 0.1)*ProximityRadius_interval)/length(NCS_ad);
  Thr_PrincipalSupport = Max_valleyMag_ad/2;
  Supp_principal = find_supportLengthForMagNeg(NCS_ad,center_principle,Thr_PrincipalSupport);
  Supp_principal_ratio = Supp_principal/ProximityRadius_interval;
  CpCandBasis = find(ValleyMag_ad > Thr_ValleyMagSelectBasis);
  CpCandBasis_pt = [1;CpCandBasis;length(NCS_ad)];
  SegMagSum = [];
  for i = 1:length(CpCandBasis_pt)-1
    if i == 1
      interval_i = [1,CpCandBasis_pt(1)];    
    else
      interval_i = [CpCandBasis_pt(i-1), CpCandBasis_pt(i)];
    end 
    segMagSum_i = calc_segMagSumSqrtOfInterval(ValleyMag_ad,interval_i);
    SegMagSum = [SegMagSum; segMagSum_i];
  end
  if ~isempty(SegMagSum)
    SegMagSum_mean = mean(SegMagSum);
    BasisFreq = ProximityRadius_interval/mean(diff(CpCandBasis_pt));
  else
    SegMagSum_mean = 0;  
  end

  Info_zf = struct;
  Info_zf.Max_valleyMag_raw = Max_valleyMag_raw;
  Info_zf.Max_valleyMag_ad = Max_valleyMag_ad;
  Info_zf.TSlen_perPR = TSlen_perPR;
  Info_zf.ValleyFreq1 = ValleyFreq1;
  Info_zf.ValleyFreq2 = ValleyFreq2;
  Info_zf.Supp_principal_ratio = Supp_principal_ratio;
  Info_zf.SegMagSum_mean = SegMagSum_mean;
  Info_zf.BasisFreq = BasisFreq;
  if  (Max_valleyMag_raw < 0.35 ...
       && (SegMagSum_mean >= 0.6 || ValleyFreq2 >= 4  ...
           || (Max_valleyMag_ad <= 0.6 && ( SegMagSum_mean >= 0.35 || (ValleyFreq2 >= 2 && BasisFreq >= 1))))) ...
      || (Max_valleyMag_raw < 0.2 && (ValleyFreq2 > 4 ||  Supp_principal_ratio >= 2))
      %  || (Max_valleyMag_ad <= 0.6 && ( (round(ValleyFreq2) >= 1 && SegMagSum_mean >= 0.35) || (ValleyFreq2 >= 2 && BasisFreq >= 1))))) ...
                 
    % Max_valleyMag_raw <= 0.35 && Max_valleyMag_ad <= 0.7 ...% && ~isnan(ValleyMagSelectBasis_est) && ValleyMagSelectBasis_est < 0.5
    Info_zf.zero = 1;
      % if TSlen_perPR < 1; fprintf(' short TS '); end;
      % fprintf('(mag,freq1,freq2)=(%.2g,%.2g,%.2g)\n',Max_valleyMag_raw,ValleyFreq1,ValleyFreq2);
  else
    Info_zf.zero = 0;  
  end

  if ExistOverMinimum && Info_zf.zero == 1 % && false
    CPcand = [];
    CPcand_val = ValleyMag_ad(CPcand);
  end

  %% select CP
  CP = []; CP_interval = [1,length(NCS_ad)];
  [Cpcand_val_sorted, sort_index] = sort(CPcand_val,'descend');
  CPcand_sorted = CPcand(sort_index);
  for i = 1:length(CPcand_sorted)
   cp_cand_i = CPcand_sorted(i); 
   rawVal_i = NCS_raw(cp_cand_i)/(max(NCS_raw)-min(NCS_raw));
   DEBUG_cp = false;  % DEBUG_cp = true; 
   if DEBUG_cp && cp_cand_i == 8286
    fprintf('debug\n');
   end
   magNeg_i = Cpcand_val_sorted(i);
   if magNeg_i >= Thr_ValleyMagSelectBasis
     CP = [CP;cp_cand_i];  
     CP_interval= revise_CP_interval(CP_interval,cp_cand_i);
   else
     if  Strat_SegMagRange == "adjacentCPcand" 
       [len_min,interval_left,interval_right] = calculate_newInterval(CP_interval,cp_cand_i);
       Thr_segMagSumRatioMax = Thr_segMagSumRatioMax_adjacent; 
     elseif Strat_SegMagRange == "support"
       interval_left = [max(Left_ad_sym(cp_cand_i),cp_cand_i-Thr_winLen*Strat_SegMagRange_SuppWinRatio)+1,cp_cand_i]; 
       interval_right = [cp_cand_i,min(Right_ad_sym(cp_cand_i),cp_cand_i+Thr_winLen*Strat_SegMagRange_SuppWinRatio-1)];
       Thr_segMagSumRatioMax = Thr_segMagSumRatioMax_support;
     end
     segMagSum_left_i = calc_segMagSumSqrtOfInterval(ValleyMag_ad,interval_left);
     segMagSum_right_i = calc_segMagSumSqrtOfInterval(ValleyMag_ad,interval_right);
       
     segMagSumRatio_left_i = segMagSum_left_i/magNeg_i;
     segMagSumRatio_right_i = segMagSum_right_i/magNeg_i;
     segMagSumRatioMax_i = max(segMagSumRatio_left_i,segMagSumRatio_right_i);
     
     if segMagSumRatioMax_i <= Thr_segMagSumRatioMax && rawVal_i < 0.65...
       CP = [CP;cp_cand_i]; 
       CP_interval= revise_CP_interval(CP_interval,cp_cand_i);
     end
   end
  end

  %% Baseline SegMag cut
  BaselineCut = true; % BaselineCut = false;
 if BaselineCut 
  CP_tSorted = sort(CP,'ascend');
  CP_delete = [];
  for i = 1:length(CP_tSorted)
    cand_i = CP_tSorted(i);
    DEBUG_BaselineCut = false; % DEBUG_BaselineCut = true; 
    if DEBUG_BaselineCut && cand_i == 3203
      fprintf('[Debug] BaselineSegMag\n');
    end
    magNeg_i =  ValleyMag_ad(cand_i);
    magNegMax_i = ValleyMagMax_ad(cand_i);
    if i == 1
      left_i = 1;
      magNegLeft_i = inf; 
    else
      left_i = CP_tSorted(i-1);
      magNegLeft_i = ValleyMag_ad(left_i); 
    end
    if i == length(CP_tSorted)
      right_i = length(NCS_raw);
      magNegRight_i = inf; 
    else
      right_i = CP_tSorted(i+1);
      magNegRight_i = ValleyMag_ad(right_i); 
    end
    interval_left_i = [left_i,cand_i]; 
    interval_right_i =  [cand_i,right_i];  
    [segMagSumRatioMax_i,segMagSumRatio_left_i,segMagSumRatio_right_i] = calc_segMagSumSqrtOfInterval_ratio(ValleyMag_ad,interval_left_i,interval_right_i,magNeg_i);
    if segMagSumRatioMax_i > Thr_segMagSumRatioMax_adjacent &&  Val_ad_sym(cand_i) > 0.25 && magNegMax_i < min(magNegLeft_i,magNegRight_i) % && magNeg_i >= Thr_ValleyMagSelectMinimum + 0.1 
       CP_delete = [CP_delete;cand_i];
    end
  end
  CP = setdiff(CP,CP_delete);
 end
  %% Twin Valley
  TwinValley_On = false;
 if TwinValley_On 
  CP_tSorted = sort(CP,'ascend');
  CP_delete = [];
  for i = 1:length(CP_tSorted)-1
    if i == 1
      candPre_i = 1;
    else
      candPre_i = CP_tSorted(i-1);
    end
    cand_i = CP_tSorted(i);
    candPost1_i = CP_tSorted(i+1);
    length_left_i = cand_i - candPre_i + 1;
    if i == length(CP_tSorted)-1
      candPost2_i = length(NCS_raw);  
    else
      candPost2_i = CP_tSorted(i+2);
    end
    length_right_i = candPost2_i - candPost1_i + 1;
    length_cur_i = candPost1_i - cand_i + 1 ;
    
    if length_cur_i <= min(length_left_i,length_right_i)*0.4
      if NCS_ad(cand_i) < NCS_ad(candPost1_i)
         CP_delete_i = candPost1_i;     
      else
         CP_delete_i = cand_i; 
      end
      CP_delete = [CP_delete; CP_delete_i];  
      i = i + 2;

      Debug_TwinValley = true;
      if Debug_TwinValley
        fprintf('\nDelete %d by NearTwinValley\n',CP_delete_i);
      end
    end
  end
  CP = setdiff(CP,CP_delete);
 end

 %% Middle cut
 MiddleCut = true; % MiddleCut = false; 
 if MiddleCut
   CP_sorted = sort([1;CP;length(NCS_ad)],"ascend");
   for i = 3:length(CP_sorted)-2
    center_i = CP_sorted(i);
    Debug_MC = true; Debug_MC = false;
    if Debug_MC && center_i == 7258 
      fprintf('MiddleCut \n');
    end
    center_i_left = CP_sorted(i-1);
    center_i_right = CP_sorted(i+1);
    leftSide_i = center_i - center_i_left + 1;
    rightSide_i = center_i_right - center_i + 1;
    left_interval_i = center_i_left - CP_sorted(i-2) + 1;
    right_interval_i = CP_sorted(i+2) - center_i_right + 1;
    valleyMag_ad_i = ValleyMag_ad(center_i);
    valleyMag_ad_i_left = ValleyMag_ad(center_i_left);
    valleyMag_ad_i_right = ValleyMag_ad(center_i_right);

    [intervalMin_i,intervalMinSide_i] = min([leftSide_i, rightSide_i]);
    if intervalMinSide_i == 1
      adjacet_interval_i = left_interval_i;
    elseif intervalMinSide_i == 2
      adjacet_interval_i = right_interval_i;
    end
    if valleyMag_ad_i/min(valleyMag_ad_i_left,valleyMag_ad_i_right) <= 0.55 ...
       && intervalMin_i <= adjacet_interval_i*0.5
       
       CP = setdiff(CP,center_i);  
    end
   end
 end

 %% Post processing 2: Basin 
   Basin = true; % Basin = false;
   BasinBoth_on = true;  BasinBoth_on = false; 
   if Basin && ~contains(Method,"kGiven") 
     Thr_vallayMag_flat = 0.25; % Thr_vallayMag_flat = 0.2;
     QUOTA = 4; 
     CP_sorted = sort([1;CP;length(NCS_ad)],"ascend");
     for i = 2:length(CP_sorted)-1
       % decide both CP candidates 
       center_i = CP_sorted(i);
       valleyMag_ad_i = ValleyMag_ad(center_i);
       adVal_i = Val_ad_sym(center_i);
       magNeg_ad_i = MagNeg_ad_sym(center_i);
       magNegOneside_ad_i = MagNegOneside_ad_sym(center_i);
       MagThr =  abs(magNegOneside_ad_i)*Thr_vallayMag_flat; 
       [basin_from,basin_to] = Spikelet_searchFlatRegionFromCenter(NCS_ad,center_i,MagThr);
       % [basin_from,basin_to] = Spikelet_searchFlatRegionFromCenter(Val_ad_sym,center_i,Thr_vallayMag_flat);

       Basin_len = basin_to - basin_from + 1;
       TerminalInBasinQuater_left = basin_from+round(Basin_len/QUOTA)-1; 
       TerminalInBasinQuater_right = basin_to-round(Basin_len/QUOTA)+1; 
       TerminalInBasin_left =  (basin_from:TerminalInBasinQuater_left)';
       TerminalInBasin_right = (TerminalInBasinQuater_right:basin_to)';
     
       BasinLenByWin = Basin_len/Thr_winLen; 
       [TerminalAdValDiff_left,basinLeftMin_relative] = min(abs(Val_ad_sym(TerminalInBasin_left) - Val_ad_sym(center_i)));
       basinLeftMin_index = basin_from + basinLeftMin_relative - 1;
       adValQuater_left = Val_ad_sym(basinLeftMin_index);
       [TerminalAdValDiff_right,basinRightMin_relative] =  min(abs(Val_ad_sym(TerminalInBasin_right) - Val_ad_sym(center_i)));
       basinRightMin_index = TerminalInBasinQuater_right + basinRightMin_relative - 1;
       adValQuater_right = Val_ad_sym(basinRightMin_index);
       quaterAdvalDiff = abs(adValQuater_right-adValQuater_left);
       basinHalf_len = sum(Val_ad_sym(basin_from:basin_to) - min(Val_ad_sym(basin_from:basin_to)) <= Thr_vallayMag_flat/4);
       basinHalf_lenByWin = basinHalf_len/Thr_winLen;
       BasinRange_1st = (basin_from:basin_from+round(Basin_len/4)-1);
       BasinRange_2nd = (basin_from+round(Basin_len/4):basin_from+round((3*Basin_len)/4)-1);
       BasinRange_3rd = (basin_from+round((3*Basin_len)/4)-1:basin_to);
       adValMean_terminal = mean([Val_ad_sym(BasinRange_1st);Val_ad_sym(BasinRange_3rd)]);
       adValMean_center = mean(Val_ad_sym(BasinRange_2nd));
       adValMeanVshape = adValMean_center - adVal_i;

       Thr_BasinLenByWin_Both = 15;
       if BasinLenByWin > Thr_BasinLenByWin_Both && adVal_i <= 0.3 && TerminalAdValDiff_left <= 0.1 && TerminalAdValDiff_right <= 0.1 && quaterAdvalDiff <= 0.05 
         D = Info.MagInfo.data_org;
         SegDB = Info.SegInfo.SegDB;
         SegDB_names = Info.SegInfo.SegDB_names;    
           
         BasinBoth = false;  
         if BasinLenByWin > 20
           if (center_i - basin_from) <= Basin_len*1/QUOTA
             leftBoundaryCand_i = center_i;
           else
             % leftBaoundaryCand_i_relative = find(abs(ValleyMag_ad(basin_from:center_i-1)) > 0.1,1,"first"); 
             [min_val,leftBaoundaryCand_i_relative] = min(NCS_ad(basin_from:TerminalInBasinQuater_left));
             leftBoundaryCand_i = basin_from + leftBaoundaryCand_i_relative -1;
           end  
           if (basin_to - center_i) <= Basin_len*1/QUOTA
             rightBoundaryCand_i = center_i;
           else
             % rightBaoundaryCand_i_relative = find(abs(ValleyMag_ad(center_i+1:basin_to)) > 0.1,1,"last");  
             [min_val,rightBaoundaryCand_i_relative] = min(NCS_ad(TerminalInBasinQuater_right:basin_to));
             rightBoundaryCand_i = TerminalInBasinQuater_right + rightBaoundaryCand_i_relative -1;
           end
        
           if exist('leftBoundaryCand_i','var') &&  exist('rightBoundaryCand_i','var')  
             segmentCandLen_i = min(rightBoundaryCand_i - leftBoundaryCand_i + 1,ProximityRadius); 
             leftOutside_i = max(1,leftBoundaryCand_i - segmentCandLen_i + 1);
             rightOutside_i = min(rightBoundaryCand_i + segmentCandLen_i + 1, length(NCS_ad));
            
             [ValleyMag_ratio_left,center_left,Score_left,Score_raw_left,Penalty_left] = ... 
                   calculate_score(D,SegDB,SegDB_names,[leftOutside_i,rightBoundaryCand_i]);
             [ValleyMag_ratio_right,center_right,Score_right,Score_raw_right,Penalty_right] = ... 
                   calculate_score(D,SegDB,SegDB_names,[leftBoundaryCand_i,rightOutside_i]);

             DEBUG_Basin_poly = true; DEBUG_Basin_poly = false;
             if DEBUG_Basin_poly
               InfoPlot = struct; InfoPlot.Info = Info; InfoPlot.NCS_raw = NCS_raw;  InfoPlot.NCS_ad = NCS_ad; 
               figure(); plot_scoreTrend(Score_left,Score_raw_left,[leftOutside_i,rightBoundaryCand_i],InfoPlot); Fig_figtitle('left');
               figure(); plot_scoreTrend(Score_right,Score_raw_right,[leftBoundaryCand_i,rightOutside_i],InfoPlot); Fig_figtitle('right');
             end

              if ValleyMag_ratio_left > 0.75 && ValleyMag_ratio_right > 0.75 ...
                 && ((Val_ad_sym(center_left)-Val_ad_sym(center_i)) < 0.05 || (Val_ad_sym(center_right)-Val_ad_sym(center_i) < 0.05)) ...
                 && (center_right-center_left+1) > Thr_winLen*Thr_BasinLenByWin_Both ...
                 && max(Val_ad_sym([leftBoundaryCand_i,rightBoundaryCand_i])) - Val_ad_sym(center_i) <= 0.075

                 BasinBoth = true; 
                 CP = setdiff(CP,center_i);
                 CP = [CP;leftBoundaryCand_i;rightBoundaryCand_i];
              end
           end
         end
         if BasinBoth == false && BasinBoth_on
            BasinOneside = false;  
            leftOutside_i = max(1,basin_from - Basin_len + 1);
            rightOutside_i = min(basin_to + Basin_len + 1, length(NCS_ad));
            [ValleyMag_ratio,center_basin,Score,Score_raw,Penalty] = ... 
                   calculate_score(D,SegDB,SegDB_names,[leftOutside_i,rightOutside_i]);

            DEBUG_Basin_poly = true; DEBUG_Basin_poly = false;
            if DEBUG_Basin_poly
               InfoPlot = struct; InfoPlot.Info = Info; InfoPlot.NCS_raw = NCS_raw;  InfoPlot.NCS_ad = NCS_ad; 
               figure(); plot_scoreTrend(Score,Score_raw,[leftOutside_i,rightOutside_i],InfoPlot); Fig_figtitle('oneside basin');
            end

            adValDiff_center = Val_ad_sym(center_basin) - Val_ad_sym(center_i);
            if ValleyMag_ratio > 0.6 && adValDiff_center < 0.1
                BasinOneside = true; 
                CP = setdiff(CP,center_i);
                CP = [CP;center_basin];
            end 

            %% expanded basin
            if BasinOneside == false
              left_cand = CP_sorted(i-1);
              right_cand = CP_sorted(i+1); 
              basin_from_new_relative = find( (ValleyMag_raw(left_cand+1:basin_from) > Thr_ValleyMagSelectBasis-0.1) ...
                  & ((Val_ad_sym(left_cand+1:basin_from) - Val_ad_sym(center_i)) <= 0.2), 1,'last'); 
              if ~isempty(basin_from_new_relative)
                basin_from_new = left_cand+1+basin_from_new_relative-1;
              else 
                basin_from_new = basin_from;
              end

              basin_to_new_relative = find( (ValleyMag_raw(basin_to:right_cand-1) > Thr_ValleyMagSelectBasis-0.1) ...
                  & ((Val_ad_sym(basin_to:right_cand-1) - Val_ad_sym(center_i)) <= 0.2), 1,'first'); 
              if ~isempty(basin_to_new_relative)
                basin_to_new = basin_to+basin_to_new_relative-1;
              else 
                basin_to_new = basin_to;
              end  

              if ~isempty(basin_from_new_relative) || ~isempty(basin_to_new_relative)
                leftOutside_i = max(1,basin_from_new - Basin_len + 1);
                rightOutside_i = min(basin_to_new + Basin_len + 1, length(NCS_ad));
                [ValleyMag_ratio,center_basin,Score,Score_raw,Penalty] = ... 
                   calculate_score(D,SegDB,SegDB_names,[leftOutside_i,rightOutside_i]);

                DEBUG_Basin_poly = true; DEBUG_Basin_poly = false;
                if DEBUG_Basin_poly
                 InfoPlot = struct; InfoPlot.Info = Info; InfoPlot.NCS_raw = NCS_raw;  InfoPlot.NCS_ad = NCS_ad; 
                 figure(); plot_scoreTrend(Score,Score_raw,[leftOutside_i,rightOutside_i],InfoPlot); Fig_figtitle('oneside basin');
                end

                adValDiff_center = Val_ad_sym(center_basin) - Val_ad_sym(center_i);
                scoreDiffRatio_center = abs(Score(center_basin) - Score(center_i))/(max(Score)-min(Score));
                if ValleyMag_ratio > 0.3 && scoreDiffRatio_center > Thr_ValleyMagSelectBasis-0.1
                  CP = setdiff(CP,center_i);
                  CP = [CP;center_basin];
                end 
              end
            end 
         end
       end
     end
   end

 %% terminal cut
 TerminalCut_On = true; % TerminalCut_On = false; 
 TerminalCut_Adjacent = true; % TerminalCut_Adjacent = false;
 if TerminalCut_On && length(CP) >= 2 
  CP_delete = [];
  %% left
  CP_sorted = sort(CP,"ascend");
  cp_cand_i = CP_sorted(1);
  magNeg_i =  ValleyMag_ad(cp_cand_i);
  rawVal_i = NCS_raw(cp_cand_i)/(max(NCS_raw)-min(NCS_raw));
  left_interval_i = cp_cand_i;
  Neib_i = (max(1,cp_cand_i-Thr_winLen+1):min(length(NCS_raw),cp_cand_i+Thr_winLen-1));
  neibPenaltyMax_i = max(Mag_penalty_sym_positive(Neib_i));
  if left_interval_i < Thr_TerminalCut_length && left_interval_i <= length(NCS_raw)*1/4 
      magNegRight_i =  abs(MagRight_ad_sym(cp_cand_i))/(max(NCS_raw)-min(NCS_raw));  
      if  (magNeg_i <  Thr_ValleyMagSelectMinimum + 0.1 && magNegRight_i < Thr_ValleyMagSelectBasis) ...
         && (magNeg_i - neibPenaltyMax_i < Thr_ValleyMagSelectMinimum)  % No penalty large convex
        CP_delete = [CP_delete;cp_cand_i]; 
      end
  end 
  
  cp_adjacent = CP_sorted(2);
  magNeg_adjacent = ValleyMag_ad(cp_adjacent);
  right_interval_i = cp_adjacent - cp_cand_i + 1;
  if TerminalCut_Adjacent * magNeg_i <= Thr_ValleyMagSelectMinimum*1.3 && min(left_interval_i,right_interval_i) <= ProximityRadius_PvAll && magNeg_i < magNeg_adjacent*0.6 && rawVal_i > 0.4
      CP_delete = [CP_delete;cp_cand_i]; 
  end
  
  %% right
  cp_cand_i = CP_sorted(end);
  magNeg_i =  ValleyMag_ad(cp_cand_i);
  rawVal_i = NCS_raw(cp_cand_i)/(max(NCS_raw)-min(NCS_raw));
  right_interval_i = length(NCS_raw)- cp_cand_i + 1;
  Neib_i = (max(1,cp_cand_i-Thr_winLen+1):min(length(NCS_raw),cp_cand_i+Thr_winLen-1));
  neibPenaltyMax_i = max(Mag_penalty_sym_positive(Neib_i));
  if right_interval_i < Thr_TerminalCut_length && right_interval_i <= length(NCS_raw)*1/4
    magNegLeft_i = abs(MagLeft_ad_sym(cp_cand_i))/(max(NCS_raw)-min(NCS_raw));    
    if (magNeg_i <  Thr_ValleyMagSelectMinimum + 0.1 && magNegLeft_i < Thr_ValleyMagSelectBasis) ...
        &&  (magNeg_i - neibPenaltyMax_i < Thr_ValleyMagSelectMinimum)
        CP_delete = [CP_delete;cp_cand_i];
    end
  end
  
  cp_adjacent = CP_sorted(end-1);
  magNeg_adjacent = ValleyMag_ad(cp_adjacent);
  left_interval_i = cp_cand_i - cp_adjacent + 1;
  if TerminalCut_Adjacent * magNeg_i <= Thr_ValleyMagSelectMinimum*1.3 && min(left_interval_i,right_interval_i) <= ProximityRadius_PvAll && magNeg_i < magNeg_adjacent*0.6 && rawVal_i > 0.4
        CP_delete = [CP_delete;cp_cand_i]; 
  end
  
  CP = setdiff(CP,CP_delete);
 end   
  %%
  Info_NCEC = struct;
  Info_NCEC.Thr_ValleyMagSelectBasis = Thr_ValleyMagSelectBasis;
  Info_NCEC.Thr_ValleyMagSelectMinimum = Thr_ValleyMagSelectMinimum;
  Info_NCEC.CPcand = CPcand;
  Info_NCEC.CP = CP;
  Info_NCEC.Info_zf = Info_zf;
end

function [segMagSumRatioMax_i,segMagSumRatio_left_i,segMagSumRatio_right_i,left_max_i,right_max_i] = calc_segMagSumSqrtOfInterval_ratio(ValleyMag_ad,interval_left,interval_right,magNeg_i)
     segMagSum_left_i = calc_segMagSumSqrtOfInterval(ValleyMag_ad,interval_left);
     segMagSum_right_i = calc_segMagSumSqrtOfInterval(ValleyMag_ad,interval_right);
       
     left_max_i = max(ValleyMag_ad(interval_left(1):interval_left(2)));
     right_max_i = max(ValleyMag_ad(interval_right(1):interval_right(2)));

     segMagSumRatio_left_i = segMagSum_left_i/magNeg_i;
     segMagSumRatio_right_i = segMagSum_right_i/magNeg_i;
     segMagSumRatioMax_i = max(segMagSumRatio_left_i,segMagSumRatio_right_i);
end

function CP_interval= revise_CP_interval(CP_interval,cp_cand_i)
  interval_id = find_interval(CP_interval,cp_cand_i);
  interva_new = [CP_interval(interval_id,1),cp_cand_i; cp_cand_i,CP_interval(interval_id,2)];
  CP_interval = [CP_interval(1:interval_id-1,:);interva_new;CP_interval(interval_id+1:end,:)];
end

function interval_id = find_interval(CP_interval,cp_cand_i)
  for i = 1:size(CP_interval,1)
    if CP_interval(i,1) < cp_cand_i && cp_cand_i < CP_interval(i,2)
      interval_id = i;
      return;
    end
  end
end

function [len_min,interval_pre,interval_post] = calculate_newInterval(CP_interval,cp_cand_i)
  interval_id = find_interval(CP_interval,cp_cand_i);
  len_pre = cp_cand_i - CP_interval(interval_id,1) + 1;
  len_post =  CP_interval(interval_id,2) - cp_cand_i + 1;
  len_min = min(len_pre,len_post);

  interval_pre = [CP_interval(interval_id,1),cp_cand_i];
  interval_post = [cp_cand_i,CP_interval(interval_id,2)];
end

% different from original version. Mag is assumed absolute value of Negative magnitude
function segMagSumSqrt = calc_segMagSumSqrtOfInterval(Mag,Interval)
  left_terminal = Interval(1);
  right_terminal = Interval(2);

  RangeAll = (1:length(Mag))';
  Range = RangeAll(left_terminal < RangeAll & RangeAll < right_terminal);    
  segMagSumSqrt = sqrt(sum(abs(Mag(Range).^2))); 
end

function Arg = command2Arg_Method(Method)
  Arg = struct;
  % Split = regexp(Method,'_','split');
  if contains(Method, "vEstimate-")
    Split  = extractAfter(Method, "vEstimate-");
  else
    Split  = Method;
  end
  % Split = regexp(Method,'_','split');
  % Split = regexp(Method,'-','split');
  for i = 1:length(Split)
    Arg_i = Split{i};
    if length(Arg_i) >= 8 && strcmp(Arg_i(1:7),'minFix-')  
       str_i = Arg_i(8:end);   
       Arg.FIXED_ValleyMagSelectMinimum = str2num(strrep(str_i,'p','.'));      
    elseif length(Arg_i) >= 8 && strcmp(Arg_i(1:7),'minLlm-')  
       str_i = Arg_i(8:end);   
       Arg.Thr_ValleyMagSelectMinimum_LowerLimit = str2num(strrep(str_i,'p','.'));
    elseif length(Arg_i) >= 8 && strcmp(Arg_i(1:7),'minUlm-')  
       str_i = Arg_i(8:end);   
       Arg.Thr_ValleyMagSelectMinimum_UpperLimit = str2num(strrep(str_i,'p','.'));
    elseif length(Arg_i) >= 8 && strcmp(Arg_i(1:7),'bssFix-')  
       str_i = Arg_i(8:end);   
       Arg.FIXED_ValleyMagSelectBasis = str2num(strrep(str_i,'p','.'));  
    elseif length(Arg_i) >= 8 && strcmp(Arg_i(1:7),'bssLlm-')
       str_i = Arg_i(8:end);   
       Arg.Thr_alleyMagSelectBasis_LowerLimit = str2num(strrep(str_i,'p','.'));       
    elseif  length(Arg_i) >= 8 && strcmp(Arg_i(1:7),'bssUlm-')
       Arg.Thr_alleyMagSelectBasis_UpperLimit = str2num(strrep(str_i,'p','.'));      
    end
  end
end

function [ValleyMag_ratio,valley_center,Score,Score_raw,Penalty] = calculate_score(D,SegDB,SegDB_names,Range)
  range_from = Range(1); 
  range_to = Range(2);
  Center_i_index = find(SegDB(:,SegDB_names=="type") == 2 & range_from <= SegDB(:,SegDB_names=="center") & SegDB(:,SegDB_names=="center") < range_to);
  Center_i = SegDB(Center_i_index,SegDB_names=="center");
  S = [SegDB(Center_i_index,SegDB_names=="from"),SegDB(Center_i_index,SegDB_names=="to")];
  N = 2+8;
  [NNdist,NN] = Spikelet_DistanceProfile_poly_rowwise(D,S,N);
  Score_raw= zeros(length(D),1); Penalty = zeros(length(D),1);
  for j = 1:length(Center_i_index)        
    from_ij = S(j,1); to_ij = S(j,2);
    fromNN_ij = S(NN(j),1); toNN_ij = S(NN(j),2);
    NonCP_range_from_ij = min(from_ij,fromNN_ij);
    NonCP_range_to_ij = max(to_ij,toNN_ij); 
    NonCP_range_ij = (NonCP_range_from_ij:NonCP_range_to_ij );
    Score_raw(NonCP_range_ij) = Score_raw(NonCP_range_ij) + ones(length(NonCP_range_ij),1);
    Penalty = Penalty + penalty_score_order1_NNradius(NonCP_range_from_ij, NonCP_range_to_ij, range_from, range_to,length(D));
  end
  Score = Score_raw - Penalty;

  [score_candMin,minIndex_relative] = min(Score(range_from:range_to));
  minIndex = range_from + minIndex_relative - 1;
  max_left = max(Score(range_from:minIndex));
  max_right = max(Score(minIndex:range_to));
  ValleyMag = min(max_left,max_right) - score_candMin;
  ValleyMag_ratio = ValleyMag/(max(Score_raw)-min(Score_raw));
  valley_center = range_from+minIndex_relative-1;

end

function Penalty = penalty_score_order1_NNradius(from_subseq, to_subseq, from_NNradius, to_NNradius,Dlen)
  Penalty = zeros(Dlen,1);
  center = floor((from_subseq+to_subseq)/2);
  radisuLen = to_NNradius - from_NNradius + 1;

  Penalty(from_NNradius:center) = (1:(center-from_NNradius+1))';
  Penalty((center+1):to_NNradius) = (fliplr(1:(to_NNradius-(center+1)+1)))';
  
  x = [from_subseq, to_subseq]; % Given x-values (known data points)
  Penalty(from_subseq:to_subseq) = ((from_subseq-from_NNradius)+(to_NNradius-to_subseq))/2;
  Penalty = Penalty/radisuLen;
end

function len = find_supportLengthForMagNeg(NCS_ad,center,Thr)
  Range = (1:center);
  from_rel = find(NCS_ad(Range) - NCS_ad(center) >= abs(NCS_ad(center))*Thr,1,"last");
  if isempty(from_rel)
    from = 1;  
  else
    from = from_rel;
  end
  Range = (center:length(NCS_ad));
  to_rel = find(NCS_ad(Range) - NCS_ad(center) >= abs(NCS_ad(center))*Thr,1,"first");
  if isempty(to_rel)
    to = length(NCS_ad);
  else
    to = center + to_rel -1; 
  end
  len = to -from+1;

end