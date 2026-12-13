function Info = FLiPS_MagInfo_segnemtation(MagInfo,Param)
    FuncName = 'FLiPS_MagInfo_segnemtation';
   
    %% 1. Spikelet basis extraction 
    if contains(Param.segment_selection.SegGenRule,"winFree")
      Mag = MagInfo.magnitude; 
      MagInfo_initial = MagInfo.output.generateInitialSpikelet;

      SpikeId_all = find(Mag~=0);
      Mag_all = Mag(SpikeId_all);
   
      InitialCenter_positive = mean(abs(Mag_all)) + 2*std(abs(Mag_all));
      InitialCenters = [(-1)*InitialCenter_positive,0,InitialCenter_positive]';
      [idx_mag_all, C_mag_all] = kmeans(Mag_all, 3, 'Start', InitialCenters);
      std_mag_all = zeros(size(C_mag_all,1),size(C_mag_all,2));
      for cm = 1:size(C_mag_all,1)
        Mag_all_cm = Mag_all(idx_mag_all==cm);  
        std_mag_all(cm,:) = std(Mag_all_cm - mean(Mag_all_cm));
      end
      [min_val,min_pos] = min(abs(C_mag_all));
      SpikeId_filtered = SpikeId_all(idx_mag_all ~= min_pos); 
    end
    %% post processing of segment generation    % SegDB_names = ["id","type","from","to","length","center","fluctuation"];
    SegInfo = SpikeletCP_SegInfo_generateFromSpike(MagInfo,SpikeId_filtered); 

    % To prevent failures in SpikeletCP_STOMP_DistanceProfile caused by excessively long supports relative to the total time-series length, we apply support-length truncation.
    if max(SegInfo.SegDB(:,SegInfo.SegDB_names=="length"))/length(MagInfo.data_org) >=  0.25 % && contains(Param.metric.method,"Euc") 
       TruncateRatioToTSlength = 0.05;% TruncateRatioToTSlength = 0.1;   
       SegInfo = SpikeletCP_truncateSupportByTimeSeriesLength(SegInfo,TruncateRatioToTSlength);   
    end
    SegInfo = SpikeletCP_SegInfo_expandSegmentsOfSuppLenThree(SegInfo,Param);  
    %% Spike statistics
    SegStatistics = calculate_SegPv2Statistics(SegInfo);
    Param.SegStatistics = SegStatistics;

    %% cut Long-Support spikes
    if contains(Param.segment_selection.SegGenRule,"_da")  % density adjuestmet
      if contains(Param.metric.method,"Ceal")
        % SegInfo = Spikelet_SegInfo_adjustSpikeDensity_bySpikeSampling(SegInfo); 
        [SegInfo_new,SegInfo_add] = Spikelet_SegInfo_adjustSpikeDensity_MultiLevel(SegInfo,MagInfo,Param);
        SegInfo = SegInfo_new;
      else
        SegInfo = Spikelet_SegInfo_adjustSpikeDensity(SegInfo);
      end
    end

    %% PV expansion
    PVnumList = Param.ConsecutiveSpike.PVnumList;
    PVnumMax = selectPVnumMax(PVnumList);
    ParamCS = Param.ConsecutiveSpike;
    for i = 1:length(PVnumMax)
      PVnum_i = PVnumMax(i);  
      SegInfo = SpikeletCP_SegInfo_constructPvSubseq(SegInfo,PVnum_i,ParamCS);
    end

    %% restrict segment
    SegDB = SegInfo.SegDB;
    SegDB_names = SegInfo.SegDB_names;
    Index = ismember(SegDB(:, SegDB_names=="type"), PVnumList);
    SegInfo.SegDB = SegDB(Index,:);
    
    %% remove duplicates
    [~, idx] = unique(SegInfo.SegDB(:,[find(SegDB_names=="from"),find(SegDB_names=="to")]), 'rows', 'stable');
    SegInfo.SegDB = SegInfo.SegDB(idx, :);

    %% 2. Change point score function 
    % Param_distanceProfile = Param.distanceProfile;
    D = MagInfo.data_org;  

    % initialization
    NnDB_names = ["from","to","center","length","type"...
                 ,"from_NN","to_NN","magnitude","dist_lenNorm","fallIn"];
    NnDB = NaN(size(SegDB,1),length(NnDB_names));
    NCS_un1 = zeros(length(D),1);   % NCS: Non-change-score, un: unadjusted
    NCS_ad1 = zeros(length(D),1);    % a1: adjusted first order = FLUSS
    Penalty_1 = zeros(length(D),1); 
    if contains(Param.metric.method,"Poly")  %% Paper
      % [NnDB,NCS_un1,NCS_ad1,Penalty_1,FeatureMap,FeatureMap_names] = calculateNCS_poly(SegDB,SegDB_names,NnDB,NnDB_names,NCS_un1,NCS_ad1,Penalty_1,Param,D,SpikePenaltyAproximation,PLOT_DP_Poly,PLOT_DP_Poly_2);
      % [NnDB,NCS_un1,NCS_ad1,Penalty_1,FeatureMap,FeatureMap_names,SuppLenAbs2,InfoDensity,FigInfo] = SpikeletCP_calculateNCS_poly_NNrange_v2(SegDB,SegDB_names,NnDB,NnDB_names,Param,D,MagInfo);
      [NnDB,NCS_un1,NCS_ad1,Penalty_1,FeatureMap,FeatureMap_names,SuppLenAbs2,InfoDensity,FigInfo] = FLiPS_calculateNCS_poly_NNrange(SegDB,SegDB_names,NnDB,NnDB_names,Param,D,MagInfo);   
    end

    %% NCS_ad1 spike distribution adjustment
    NCS_un1_each = NCS_un1; 
    NCS_ad1_each = NCS_ad1;
    Penalty_1_each = Penalty_1;
    NCS_ad1_div = NCS_un1./Penalty_1;

 
    %%
    Info = struct;
    Info.MagInfo = MagInfo;
    Info.Param = Param;
    Info.SegInfo = SegInfo;

    Info.NnDB = NnDB;
    Info.NnDB_names = NnDB_names;
    Info.NonChangeScore.order1_raw = NCS_un1;
    Info.NonChangeScore.order1_raw_each = NCS_un1_each;
    Info.NonChangeScore.order1_adjust = NCS_ad1;
    Info.NonChangeScore.order1_adjust_each = NCS_ad1_each;    
    Info.NonChangeScore.order1_penalty = Penalty_1;
    Info.NonChangeScore.Penalty_1_each = Penalty_1_each;
    Info.NonChangeScore.Penalty_adjust_div = NCS_ad1_div;
    Info.FigInfo = FigInfo;
    if contains(Param.segment_selection.SegGenRule,"winFree")
      Info.spikeId.all = SpikeId_all;
      Info.mag_all.kmeans.idx = idx_mag_all;
      Info.mag_all.kmeans.mu = C_mag_all; 
      Info.mag_all.kmeans.sigma = std_mag_all;
      Info.mag_all.data = Mag_all;
    end
    if exist('InfoDensity','var')
      Info.SpikeDensity = InfoDensity;
    end
       
    %% 3. Change point selection
    if isfield(Param,"ChangePointMethod")
      ChangePointMethod = Param.ChangePointMethod;
    else
      ChangePointMethod = "kGiven"; 
    end

    ChangePointFuncVersion = "UcrPoly"; 
    
    if isfield(Param,"Penalty") && Param.Penalty == false %% FLiPS-P
        [WL_C,WL_F1,ScoreInfo,MagInfo] = FLiPS_decideChangePoint(NCS_un1,NCS_un1,Info,ChangePointMethod,ChangePointFuncVersion);   
    else
        [WL_C,WL_F1,ScoreInfo,MagInfo] = FLiPS_decideChangePoint(NCS_ad1,NCS_un1,Info,ChangePointMethod,ChangePointFuncVersion);
    end

    Info.ScoreInfo = ScoreInfo;
    %% Info.regimeScore
    Dist = NnDB(:,NnDB_names=="dist_lenNorm");
    FallIn = NnDB(:,NnDB_names=="fallIn");
    Length = NnDB(:,NnDB_names=="length");
    Index_true = FallIn == true;
    Dist_true = Dist(Index_true);
    Length_true = Length(Index_true);
        
    Index_false = FallIn == false;
    Dist_false = Dist(Index_false);
    Length_false = Length(Index_false);

    distM_true = mean(Dist_true);
    lengthM_true = mean(Length_true);
    distM_false = mean(Dist_false);
    lengthM_false = mean(Length_false);
    Info.cps = ScoreInfo.cps;
    
end

function PVnumMax = selectPVnumMax(PVnumList) 
   PVnumMax = [];

   PVnumNegative  = PVnumList(PVnumList < 0);
   PVnumPositive  = PVnumList(PVnumList > 0);

   if ~isempty(PVnumNegative)
     PVnumMax = [min(PVnumNegative)];
   end
   if ~isempty(PVnumPositive)
     PVnumMax = [PVnumMax,max(PVnumPositive)];
   end
end

function SegStatistics = calculate_SegPv2Statistics(SegInfo)
      SegDB = SegInfo.SegDB;
      SegDB_names = SegInfo.SegDB_names;
      PositiveSeg = SegDB(SegDB(:,SegDB_names == "type") == 2,:);
      NegativeSeg = SegDB(SegDB(:,SegDB_names == "type") == -2,:);
      SegStatistics = struct;
      SegStatistics.positive2.MaT = min(PositiveSeg(:,SegDB_names=="magnitude"));
      SegStatistics.negative2.MaT = max(NegativeSeg(:,SegDB_names=="magnitude"));
      SegStatistics.positive2.MaT_median = median(PositiveSeg(:,SegDB_names=="magnitude"));
      SegStatistics.negative2.MaT_median = median(NegativeSeg(:,SegDB_names=="magnitude"));
      SegStatistics.positive2.MaT_std = std(PositiveSeg(:,SegDB_names=="magnitude"));
      SegStatistics.negative2.MaT_std = std(NegativeSeg(:,SegDB_names=="magnitude"));

      SegStatistics.positive2.Supp_median = median(PositiveSeg(:,SegDB_names=="length"));
      SegStatistics.negative2.Supp_median = median(NegativeSeg(:,SegDB_names=="length"));
      SegStatistics.positive2.Supp_std = std(PositiveSeg(:,SegDB_names=="length"));
      SegStatistics.negative2.Supp_std = std(NegativeSeg(:,SegDB_names=="length"));
end

function Info = statistics_SegDB(SegDB,Names)
  Info = struct;
  Info.suppLen = SegDB(:, Names=="length");
  Info.suppMean = mean(Info.suppLen);
  Info.suppStd = std(Info.suppLen);
  Info.suppMedian = median(Info.suppLen);
  Info.magnitude = SegDB(:, Names=="magnitude");
  Info.magMean = mean(Info.magnitude);
  Info.magStd = std(Info.magnitude);
  Info.magMedian = median(Info.magnitude);
end

function SegInfo = Spikelet_SegInfo_adjustSpikeDensity(SegInfo)
      % maginfo
      MagInfo = SegInfo.MagInfo;
      Mag_initial = MagInfo.output.generateInitialSpikelet.magnitude;
      Mag = MagInfo.magnitude;
      D = MagInfo.data_org;

      % SegDB
      SegDB = SegInfo.SegDB;
      SegDB_names = SegInfo.SegDB_names;
      SegDBindex_pos = (SegDB(:,SegDB_names=="type") == 2);
      SegDBindex_neg = (SegDB(:,SegDB_names=="type") == -2);

      %% positive
      SuppLen_pos = SegDB(SegDBindex_pos,SegDB_names=="length"); 
      Center_pos = SegDB(SegDBindex_pos,SegDB_names=="center");
      Mag_pos = SegDB(SegDBindex_pos,SegDB_names=="magnitude"); 
      minMag_pos = min(Mag_pos);
      SR_pos = round(median(SuppLen_pos));  % SP: SuppLenRef_positive
      CenterIndex_pos = zeros(length(D),1); 
      CenterIndex_pos(Center_pos) = ones(length(Center_pos),1);
      SRH_pos = ceil(SR_pos/2);  % SRH Support length half
      SamplingDensity_pos = zeros(length(D),1); 
      for i = SRH_pos:length(D)-SRH_pos
        SamplingDensity_pos(i) = sum(CenterIndex_pos((i-SRH_pos+1):(i-SRH_pos+SR_pos))); % i-SPH+SP = (i-SPH+1) + SP -1  
      end
      n = length(D); W = SR_pos;
      ZeroDensity = [];

      for i = 1:(n - W + 1)
        if all(SamplingDensity_pos(i:i+W-1) == 0)
          ZeroDensity = [ZeroDensity,i];  % Store the starting index of a window where all values are zero
        end
      end

      last_id = SegInfo.last_id; SegDB = SegInfo.SegDB;
      % SegDB_names = ["id","type","from","to","length","center","magnitude","fluctuation","component_1","component_2"];
      boundary = SR_pos;
      for i = 1:length(ZeroDensity)
        zero_i = ZeroDensity(i);
        if zero_i > boundary && zero_i + SR_pos - 1 <= length(D)
          range_i = (zero_i:zero_i+SR_pos-1);
          [~,peakLocRel_i] = max(Mag(range_i));
          peakLoc_i = zero_i + peakLocRel_i -1;
          % find left terminal
          rangeLeft_i = (max((peakLoc_i-SR_pos+1),1):(peakLoc_i-1));
          [~,leftLoc_i] = min(D(rangeLeft_i));
          from_i = rangeLeft_i(1)+leftLoc_i-1;
          % find right terminal
          rangeRight_i = ((peakLoc_i+1):min((peakLoc_i+SR_pos-1),length(D)));
          [~,rightLoc_i] = min(D(rangeRight_i));
          to_i = peakLoc_i+rightLoc_i; % start at maxLoc_i+1
          boundary = to_i;
          length_i = to_i - from_i + 1;
          if length_i >= 4
            last_id = last_id + 1;  
            center_i = peakLoc_i;
            magnitude_i = min(abs(D(center_i)-D(from_i)),abs(D(center_i)-D(to_i)));
            fluctuation_i = max(D(from_i:to_i)) - min(D(from_i:to_i));
            component_1 = NaN;
            component_2 = NaN;
            if magnitude_i > 0 && Mag_initial(center_i) > 0
              type_i = 2;
            else
              type_i = 0;
            end
            % figure(); plot((from_i:to_i),D(from_i:to_i))
            %{
            if last_id == 2004
              fprintf('debug\n')  
            end
            %}
            SegDB = [SegDB;...
                   last_id,type_i...
                  ,from_i,to_i,length_i,center_i...
                  ,magnitude_i,fluctuation_i...
                  ,component_1,component_2];
          end
        end
      end

      %% negative
      SuppLen_neg = SegDB(SegDBindex_neg,SegDB_names=="length"); 
      Center_neg = SegDB(SegDBindex_neg,SegDB_names=="center");
      Mag_neg = SegDB(SegDBindex_neg,SegDB_names=="magnitude"); 
      maxMag_neg = max(Mag_neg);
      SR_neg = round(median(SuppLen_neg));  % SR_neg: SuppLenRef_negatiev
      CenterIndex_neg = zeros(length(D),1); 
      CenterIndex_neg(Center_neg) = ones(length(Center_neg),1);
      SRH_neg = ceil(SR_neg/2);  % SRH Support length half
      SamplingDensity_neg = zeros(length(D),1); 
      for i = SRH_neg:length(D)-SRH_neg
        SamplingDensity_neg(i) = sum(CenterIndex_neg((i-SRH_neg+1):(i-SRH_neg+SR_neg))); % i-SPH+SP = (i-SPH+1) + SP -1  
      end
      n = length(D); W = SR_neg;
      ZeroDensity = [];

      for i = 1:(n - W + 1)
        if all(SamplingDensity_neg(i:i+W-1) == 0)
          ZeroDensity = [ZeroDensity,i];  % Store the starting index of a window where all values are zero
        end
      end
      %{
        figure(); X = zeros(length(D),1); 
        X(ZeroDensity) = ones(length(ZeroDensity),1); 
        plot(X); ylim([0, 2]);
      %}
      % SegDB_names = ["id","type","from","to","length","center","magnitude","fluctuation","component_1","component_2"];
      boundary = SR_neg;
      for i = 1:length(ZeroDensity)
        zero_i = ZeroDensity(i);
        if zero_i > boundary && zero_i + SR_neg - 1 <= length(D)
          range_i = (zero_i:zero_i+SR_neg-1);
          [~,peakLocRel_i] = min(Mag(range_i));
          peakLoc_i = zero_i + peakLocRel_i -1;
          % find left terminal
          rangeLeft_i = (max((peakLoc_i-SR_neg+1),1):(peakLoc_i-1));
          [~,leftLoc_i] = max(D(rangeLeft_i));
          from_i = rangeLeft_i(1)+leftLoc_i-1;
          % find right terminal
          rangeRight_i = ((peakLoc_i+1):min(peakLoc_i+SR_neg-1,length(D)));
          [~,rightLoc_i] = max(D(rangeRight_i));
          to_i = peakLoc_i+rightLoc_i; % start at maxLoc_i+1
          boundary = to_i;
          length_i = to_i - from_i + 1;

          if length_i >= 4
             last_id = last_id + 1;     
             center_i = peakLoc_i;
             magnitude_i = max((D(center_i)-D(from_i)),(D(center_i)-D(to_i)));
             fluctuation_i = max(D(from_i:to_i)) - min(D(from_i:to_i));
             component_1 = NaN;
             component_2 = NaN;
            if magnitude_i < 0 && Mag_initial(center_i) < 0
              type_i = -2;
            else
              type_i = 0;
            end
            % figure(); plot((from_i:to_i),D(from_i:to_i))
            SegDB = [SegDB;...
                   last_id,type_i...
                  ,from_i,to_i,length_i,center_i...
                  ,magnitude_i,fluctuation_i...
                  ,component_1,component_2];
          end
        end
      end

    %% SegInfo  
    SegInfo.SegDB = SegDB;
    SegInfo.last_id = last_id;
    SegInfo.suppLenRef.positive = SR_pos;
    SegInfo.magnitudeAbsMin.positive = minMag_pos;
    SegInfo.suppLenRef.negative = SR_neg;
    SegInfo.magnitudeAbsMin.negative = maxMag_neg;
end



