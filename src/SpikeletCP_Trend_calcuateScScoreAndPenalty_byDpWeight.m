function [NCS_un1_i,Penalty_1_i] = SpikeletCP_Trend_calcuateScScoreAndPenalty_byDpWeight(DP_i,from_i,to_i,type_i,center_i,fromNN_i,toNN_i,centerNN_i,from_radius,to_radius,radiusLenOnside,SegDB,SegDB_names,MagInfo,Param)
  FuncName = 'SpikeletCP_Trend_calcuateScScoreAndPenalty_byDpWeight';
  FastMinFilterOn = true;

  if contains(Param.metric.method,"NN")
    ScoreMethod = "NN"; % (Euc: (10 -11))  
  elseif contains(Param.metric.method,"DP")
    ScoreMethod = "DP";
  end

  if ScoreMethod == "NN"
    MinFilter_WinRatio = round((Param.NNradius)/10);   % should get from Param
    % MinFilter_WinRatio = round((Param.NNradius)/15); 
  elseif ScoreMethod == "DP"
    MinFilter_WinRatio = round((Param.NNradius)/8);
  end
  % NonBreakWindow_ratio = MinFilter_WinRatio * 2.5; % not used in "NN"
  % NonBreakWindow_ratio = MinFilter_WinRatio * 3; 

  if contains(Param.metric.method,"Poly")
    if contains(Param.metric.method,"NN")  
      Best_Poly_NN = true; %  Demo_Spikelet6_ver_06("winFree_da_nsr-30_pOn_cpm-kGiven","PolyInEnbBlcCealLAC_SwNN",inf,[-2,2,-4,4],'test_NoPlot','UCR',[1:47,49:75]); 
    elseif contains(Param.metric.method,"DP")  
      Best_Poly_DP = true; % (-2 -14) %  Demo_Spikelet6_ver_06("winFree_da_nsr-30_pOn_cpm-kGiven","PolyInEnbBlcCealLAC_SwDP",inf,[-2,2,-4,4],'test_Cps','UCR',[1:47,49:75]); 
    end
    elseif contains(Param.metric.method,"Euc")
      if contains(Param.metric.method,"NN")  
        Best_Euc_NN = true;
      elseif contains(Param.metric.method,"DP")
        Best_Euc_DP = true; %  Demo_Spikelet6_ver_06("winFree_da_nsr-30_pOn_cpm-kGiven","EucCid_DpSw",inf,[-2,2,-4,4],'test_NoPlot','UCR',[1:47,49:75]);
      end
  end

  if exist('Best_Poly_NN','var') && Best_Poly_NN
    ScoreMethod = "NN";  
    %NSIntervalMethod =  "DPweight_Density"; PenaltyMethod = "density"; % (-4,-25)
    % NSIntervalMethod =  "DPweight"; PenaltyMethod = "density"; % (-4 -25)
    NSIntervalMethod =  "DPweight"; PenaltyMethod = "mean"; % (-8,-19)
  end

  if exist('Best_Poly_DP','var') &&  Best_Poly_DP
    ScoreMethod = "DP";  
    NSIntervalMethod = "DPweight";
    PenaltyMethod = "density";
    NonBreakWindow_ratio = MinFilter_WinRatio * 3; 
    Thr_maxAllowableNNinterval = 30;
    Thr_maxAllowableNN = 5;
  end

  if exist('Best_Euc_DP','var') &&  Best_Euc_DP
    ScoreMethod = "DP";  
    NSIntervalMethod = "simple";
    PenaltyMethod = "simple";
    NonBreakWindow_ratio = MinFilter_WinRatio * 3; 
    Thr_maxAllowableNNinterval = 30;
    Thr_maxAllowableNN = 5;
  end

  if exist('Best_Euc_NN','var') &&  Best_Euc_NN
    ScoreMethod = "NN";  
    NSIntervalMethod = "Density"; PenaltyMethod = "density_mean_sqrt";  % (8, -10)
    NSIntervalMethod = "Density"; PenaltyMethod = "density_mean";  % (10, -11)
  end

  TEMPORAL = true; TEMPORAL = false;
  if TEMPORAL
    % PenaltyMethod = "simple_Term";  
    % NonBreakWindow_ratio = MinFilter_WinRatio * 3;   
    % Thr_maxAllowableNNinterval = 30;  
    % Thr_maxAllowableNN = 5;
    % NSIntervalMethod = "DPweight";
  end

  %{
  %% NSInterval
  NSIntervalMethod =  "simple"; % NN [weight]=(-4,-24)
  NSIntervalMethod =  "DPweight"; % NN [weight]==(-4,-24)
  NSIntervalMethod =  "Density"; % NN [weight]==(-4,-24)
  NSIntervalMethod =  "DPweight_Density"; % NN [weight]=(-4,-24))

  %% Penalty
  PenaltyMethod = "simple"; % EUC[ NonDecay (4 -15)] Poly NN(-8 -20)
  PenaltyMethod = "density"; % EUC[NonDecay (8 -10)]  Poly NN(-4 -24)  current (-8 -21)
  PenaltyMethod = "mean";   % EUC[NonDecay (6 -13)]  Poly NN(-10 -25)
  PenaltyMethod = "density_mean"; % EUC[NonDecay (8 -11) Poly(-6 20)]
  PenaltyMethod = "density_mean_sqrt"; % EUC[NonDecay (8 -11) Poly(-6 20)]
  PenaltyMethod = "density_mean_sqrt_gap";

  %}


  % if from_i == 5046 && to_i == 5120;fprintf('debug [%s]\n',FuncName);end
  %% weight
  D = MagInfo.data_org;
    %% weight
    % index_i = SegDB(:,SegDB_names=="from") == from_i & SegDB(:,SegDB_names=="to") == to_i;
    % center_i = SegDB(index_i,SegDB_names=="center");
    % type_i = SegDB(index_i,SegDB_names=="type");

  Neighb_radius = 4; Neighb_radius = MinFilter_WinRatio;
  if abs(type_i) == 2
    % decide neighborhood   
    if type_i > 0
      supp_median_i = round(Param.SegStatistics.positive2.Supp_median);
    elseif type_i < 0
      supp_median_i = round(Param.SegStatistics.negative2.Supp_median);
    else
      supp_median_i = round((Param.SegStatistics.positive2.Supp_median +  Param.SegStatistics.negative2.Supp_median)/2);
    end
    neib_i = [max(1,        from_i - round((Neighb_radius/2)*supp_median_i) + 1) ...
             ,min(length(D),to_i   + round((Neighb_radius/2)*supp_median_i) + 1)];
   
    % if from_i == 928; fprintf('debug type_i\n'); end
    indexType_i = SegDB(:,SegDB_names=="type") == type_i;
    Center = SegDB(indexType_i,SegDB_names=="center");
    index_neibCenter_i = neib_i(1) <= Center & Center <= neib_i(2);
    if sum(index_neibCenter_i) == 0
      weight_i = Neighb_radius;   
    else
      weight_i = (1 + Neighb_radius)/sum(index_neibCenter_i);
    end
    %{
    if sum(index_neibCenter_i) >= 1 + Neighb_radius
      weight_i = 1;    
    else
      weight_i = (1 + Neighb_radius)/sum(index_neibCenter_i);
    end
    %}
  else
    weight_i = 1;  
  end

  %% 2. score
  % min filter
  HalfWindow = round(MinFilter_WinRatio*(to_i - from_i + 1)/2);
  FullWindow = MinFilter_WinRatio*(to_i - from_i + 1);
  DpWindow   = MinFilter_WinRatio*(to_i - from_i + 1);
  if contains(Param.metric.method,"DP")
    NonBreakWindow = round(NonBreakWindow_ratio*(to_i - from_i + 1));
  end
  %% DP_iNan
  len_i = to_i-from_i+1;
  % DP_iNan = zeros(length(D),1);
  DP_iNan = inf(length(D),1);   % kokokara
  DP_iNan(1:length(DP_i)) = DP_i; 
  DP_iNan(from_i:to_i) = NaN(len_i,1);
  DP_iNan(DP_iNan == inf) = max(DP_iNan(DP_iNan ~= inf))*ones(sum(DP_iNan == inf),1);
   
  %% score
  if ScoreMethod == "NN"
    % DP_local
    from_sc = min(from_i,fromNN_i);
    to_sc = max(to_i,toNN_i);
    DP_local = DP_iNan(from_sc:to_sc);
  
    % statistics
    dmax_local = max(DP_local(~isnan(DP_local)));
    dmin_local = min(DP_local(~isnan(DP_local)));
    dstd_local = std(DP_local(~isnan(DP_local)));
    %{
    dmin = min(DP_i(~isnan(DP_i)));
    dstd = std(DP_i(~isnan(DP_i)));
    %}

    if FastMinFilterOn
      CP_local_filtered = centeredMinFilter_movmin(DP_local, HalfWindow);  
    else
      CP_local_filtered = centeredMinFilter(DP_local, HalfWindow);
    end
    % terminal adjustment
    if isnan(CP_local_filtered(1))  
      left_from = 1+len_i-1;
      left_to   = min(left_from + FullWindow - 1,length(CP_local_filtered));
    else
      left_from  = 1;
      left_to   = min(left_from + HalfWindow - 1,length(CP_local_filtered));
    end
    if isnan(CP_local_filtered(end))
      right_to   = length(CP_local_filtered)-len_i+1; 
      right_from = max(1,right_to - FullWindow + 1);
    else
      right_to = length(CP_local_filtered);
      right_from = max(1,right_to - HalfWindow + 1);
    end
    CP_local_filtered(left_from:left_to) = min(CP_local_filtered(left_from:left_to))*ones(left_to-left_from+1,1); 
    CP_local_filtered(right_from:right_to) = min(CP_local_filtered(right_from:right_to))*ones(right_to-right_from+1,1); 

    % if center_i == 335; fprintf('debug\n');  end; center_i

    % NSIntervalMethod =  "simple";
    % NSIntervalMethod =  "DPweight";
    % NSIntervalMethod =  "Density";
    % NSIntervalMethod =  "DPweight_Density"; 

    if NSIntervalMethod == "DPweight"
      DP_local_weight = distance_weight(CP_local_filtered,dmax_local,dmin_local,dstd_local);
    elseif NSIntervalMethod=="DPweight_Density"
      DP_local_weight = weight_i*distance_weight(CP_local_filtered,dmax_local,dmin_local,dstd_local);
    elseif NSIntervalMethod=="Density"
      DP_local_weight = weight_i*ones(to_sc-from_sc+1,1);
    elseif NSIntervalMethod=="simple"  
      DP_local_weight = ones(to_sc-from_sc+1,1);  
    end
    NCS_un1_i = zeros(length(D),1);
    NCS_un1_i(from_sc:to_sc) = DP_local_weight;

    %% penalty_1_i
    % if from_i == 5033; fprintf('debug\n'); end
    % DPdecayOn = true;   % 4 -18  (champion 8 -12)
    DPdecayOn = false;  % 2 -13 (champion 8 -12)
    if DPdecayOn
      DP_radius = DP_iNan(from_radius:to_radius);
      dmax_radius = max(DP_radius(~isnan(DP_radius)));
      dmin_radius = min(DP_radius(~isnan(DP_radius)));
      dstd_radius = std(DP_radius(~isnan(DP_radius)));  
      Penalty_1_i_base = penalty_score_order1_NNradius_WithDPdecay(from_i, to_i, from_radius,to_radius,D,DP_iNan,dmax_radius,dmin_radius,dstd_radius,HalfWindow);  
    else
      Penalty_1_i_base = penalty_score_order1_NNradius(from_i, to_i, from_radius,to_radius,length(D));
    end
 
    if PenaltyMethod == "density_mean_sqrt"
      Penalty_1_i = sqrt(weight_i * mean(DP_local_weight))*Penalty_1_i_base;
    elseif PenaltyMethod == "density_mean"
      Penalty_1_i = weight_i * mean(DP_local_weight)*Penalty_1_i_base;
    elseif PenaltyMethod == "density"
      Penalty_1_i = weight_i*Penalty_1_i_base;
    elseif PenaltyMethod == "mean"
      Penalty_1_i = mean(DP_local_weight)*Penalty_1_i_base;
    elseif PenaltyMethod == "simple"
      Penalty_1_i = Penalty_1_i_base;
    end
    % Penalty_1_i = penalty_score_order1_NNradius(from_i, to_i, from_radius,to_radius,length(D));
    
    elseif ScoreMethod == "DP" && contains(Param.metric.method,"Poly")
      % threshold for the maximum allowable nearest-neighbor distance  

      %{
      Thr_maxAllowableNNinterval = 25;
      Thr_maxAllowableNN = 5;
      %}

      %% from_sc to_sc
      from_sc = min(from_i,fromNN_i);
      to_sc = max(to_i,toNN_i);

      %% statistics
      DP_iNan_radius_NonSrc = [];
      if from_i ~= from_radius
        DP_iNan_radius_NonSrc = [DP_iNan_radius_NonSrc;DP_iNan(from_radius:from_i-1)];
      end
      if to_i ~= length(DP_iNan)
        DP_iNan_radius_NonSrc = [DP_iNan_radius_NonSrc;DP_iNan(to_i+1:to_radius)];
      end

      MaxInterval = prctile(DP_iNan_radius_NonSrc, Thr_maxAllowableNNinterval);
      MaxNN =  prctile(DP_iNan_radius_NonSrc, Thr_maxAllowableNN);
      meanDP = mean(DP_iNan_radius_NonSrc);
      stdDP = std(DP_iNan_radius_NonSrc);

      if FastMinFilterOn
        DP_iNan_filtered = centeredMinFilter_movmin(DP_iNan, HalfWindow);  
      else
        DP_iNan_filtered = centeredMinFilter(DP_iNan, HalfWindow);
      end
      % DP_iNan_filtered = centeredMinFilter(DP_iNan, FullWindow);
      
      %% non-splittable interval: an interval that cannot be cut here
      if abs(type_i) == 2 || abs(type_i) == 4
         minDP = min(DP_iNan);  
         DEBUG = true; DEBUG = false;
         if DEBUG && ismember(from_i,[1980,2058]) % 1980, selected from nnDB.csv
           fprintf('debug: DP [%s]',FuncName);
         end
         [from_sc, gapRatio_from] = findNonSplittableTerminal_left(DP_iNan_filtered,DP_iNan,from_i,fromNN_i,from_radius,MaxInterval,MaxNN,meanDP,stdDP,NonBreakWindow);
         [to_sc,gapRatio_to] = findNonSplittableTerminal_right(DP_iNan_filtered,DP_iNan,to_i,toNN_i,to_radius,MaxInterval,MaxNN,meanDP,stdDP,NonBreakWindow);
      end
     
    %% calculate NCS and Penalty 
    SC_filtered = DP_iNan_filtered;
    SC_filtered(from_i:to_i) = ones(to_i-from_i+1,1);
 
    SC_filtered_weight = distance_weight(SC_filtered);

    %% calculate NCS
    NCS_un1_i = zeros(length(D),1);
    if NSIntervalMethod == "DPweight"
      NCS_un1_i(from_sc:to_sc) = SC_filtered_weight(to_sc-from_sc+1,1); 
    elseif NSIntervalMethod == "DPweight_density"
      NCS_un1_i(from_sc:to_sc) = weight_i*SC_filtered_weight(to_sc-from_sc+1,1);    
    elseif NSIntervalMethod == "density"    
      NCS_un1_i(from_sc:to_sc) = weight_i* ones(to_sc-from_sc+1,1); 
    elseif NSIntervalMethod == "simple"     
      NCS_un1_i(from_sc:to_sc) = ones(to_sc-from_sc+1,1); 
    end
    %% Penalty
    if contains(PenaltyMethod,"gap")
      Penalty_1_i_base = penalty_score_gap_NNradius(from_sc,to_sc,from_radius,to_radius,gapRatio_from,gapRatio_to,length(D)); 
    else
      Penalty_1_i_base = penalty_score_order1_NNradius(from_i, to_i, from_radius,to_radius,length(D));
      Penalty_1_i_base(from_sc:to_sc) = zeros(to_sc-from_sc+1,1);  % necessarily for "PolyInEnbBlcCealLAC_SwDP"
    end

    if PenaltyMethod == "density_mean_sqrt"
      Penalty_1_i = sqrt(weight_i * mean(SC_filtered(from_sc:to_sc)))*Penalty_1_i_base;
    elseif PenaltyMethod == "density_mean"
      Penalty_1_i = weight_i * mean(SC_filtered(from_sc:to_sc))*Penalty_1_i_base;
    elseif PenaltyMethod == "density"
      Penalty_1_i = weight_i*Penalty_1_i_base;
    elseif PenaltyMethod == "mean"  
      Penalty_1_i = mean(SC_filtered(from_sc:to_sc))*Penalty_1_i_base;
    elseif PenaltyMethod == "density_mean_sqrt_gap"
      Penalty_1_i = sqrt(weight_i * mean(SC_filtered(from_sc:to_sc)))*Penalty_1_i_base;  
    elseif PenaltyMethod == "simple"
      Penalty_1_i = Penalty_1_i_base;
    end
  elseif ScoreMethod == "DP" && contains(Param.metric.method,"Euc")
   %% from_sc to_sc
      from_sc = min(from_i,fromNN_i);
      to_sc = max(to_i,toNN_i);

      %% statistics
      DP_iNan_radius_NonSrc = [];
      if from_i ~= from_radius
        DP_iNan_radius_NonSrc = [DP_iNan_radius_NonSrc;DP_iNan(from_radius:from_i-1)];
      end
      if to_i ~= length(DP_iNan)
        DP_iNan_radius_NonSrc = [DP_iNan_radius_NonSrc;DP_iNan(to_i+1:to_radius)];
      end

      MaxInterval = prctile(DP_iNan_radius_NonSrc, Thr_maxAllowableNNinterval);
      MaxNN =  prctile(DP_iNan_radius_NonSrc, Thr_maxAllowableNN);
      meanDP = mean(DP_iNan_radius_NonSrc);
      stdDP = std(DP_iNan_radius_NonSrc);

      if FastMinFilterOn
        DP_iNan_filtered = centeredMinFilter_movmin(DP_iNan, DpWindow); % for Euc
      else
        DP_iNan_filtered = centeredMinFilter(DP_iNan, DpWindow); % for Euc
      end
      %% non-splittable interval: an interval that cannot be cut here
      if abs(type_i) == 2 || abs(type_i) == 4
         minDP = min(DP_iNan);  
         DEBUG = true; DEBUG = false;
         if DEBUG && ismember(from_i,[1980,2058]) % 1980, selected from nnDB.csv
           fprintf('debug: DP [%s]',FuncName);
         end
         [from_sc, gapRatio_from] = findNonSplittableTerminalEuc_left(DP_iNan_filtered,DP_iNan,from_i,fromNN_i,from_radius,MaxInterval,MaxNN,meanDP,stdDP,NonBreakWindow);
         [to_sc,gapRatio_to] = findNonSplittableTerminalEuc_right(DP_iNan_filtered,DP_iNan,to_i,toNN_i,to_radius,MaxInterval,MaxNN,meanDP,stdDP,NonBreakWindow,to_i-from_i+1);
      end
     
    %% calculate NCS and Penalty 
    SC_filtered = DP_iNan_filtered;
    SC_filtered(from_i:to_i) = ones(to_i-from_i+1,1);
 
    SC_filtered_weight = distance_weight(SC_filtered);

    %% calculate NCS
    NCS_un1_i = zeros(length(D),1);
    if NSIntervalMethod == "DPweight"
      NCS_un1_i(from_sc:to_sc) = SC_filtered_weight(to_sc-from_sc+1,1); 
    elseif NSIntervalMethod == "DPweight_density"
      NCS_un1_i(from_sc:to_sc) = weight_i*SC_filtered_weight(to_sc-from_sc+1,1);    
    elseif NSIntervalMethod == "density"    
      NCS_un1_i(from_sc:to_sc) = weight_i* ones(to_sc-from_sc+1,1); 
    elseif NSIntervalMethod == "simple"     
      NCS_un1_i(from_sc:to_sc) = ones(to_sc-from_sc+1,1); 
    end
    %% Penalty
    if contains(PenaltyMethod,"gap")
      Penalty_1_i_base = penalty_score_gap_NNradius(from_sc,to_sc,from_radius,to_radius,gapRatio_from,gapRatio_to,length(D)); 
    elseif contains(PenaltyMethod,"Term")
      Penalty_1_i_base = penalty_score_order1_NNradius_term(from_i, to_i, from_radius,to_radius,radiusLenOnside,length(D));
      Penalty_1_i_base(from_sc:to_sc) = zeros(to_sc-from_sc+1,1);  
    else
      Penalty_1_i_base = penalty_score_order1_NNradius(from_i, to_i, from_radius,to_radius,length(D));
      Penalty_1_i_base(from_sc:to_sc) = zeros(to_sc-from_sc+1,1);
    end

    if contains(PenaltyMethod,"density_mean_sqrt") 
      Penalty_1_i = sqrt(weight_i * mean(SC_filtered(from_sc:to_sc)))*Penalty_1_i_base;
    elseif contains(PenaltyMethod,"density_mean")
      Penalty_1_i = weight_i * mean(SC_filtered(from_sc:to_sc))*Penalty_1_i_base;
    elseif contains(PenaltyMethod,"density")
      Penalty_1_i = weight_i*Penalty_1_i_base;
    elseif contains(PenaltyMethod,"mean")
      Penalty_1_i = mean(SC_filtered(from_sc:to_sc))*Penalty_1_i_base;
    elseif contains(PenaltyMethod,"density_mean_sqrt_gap")
      Penalty_1_i = sqrt(weight_i * mean(SC_filtered(from_sc:to_sc)))*Penalty_1_i_base;  
    elseif contains(PenaltyMethod,"simple")
      Penalty_1_i = Penalty_1_i_base;
    end
  end
  
  %% Debug plot
  %{
  if sum(isnan(Penalty_1_i)) ~= 0 || sum(isnan(NCS_un1_i)) ~= 0 || sum(Penalty_1_i==inf) ~= 0  || sum(NCS_un1_i==inf) ~= 0 
    fprintf('debug NaNPenalty\n');
  end
  %}
  DEBUG = true; DEBUG = false;   % Paper fig UCR/6 Score, 
  if DEBUG && ismember(from_i,[29]) % selected from nnDB.csv
    if ScoreMethod == "DP"
      plot_NCS_un1_i_DP(DP_iNan,DP_iNan_filtered,NCS_un1_i,Penalty_1_i,from_i,to_i,fromNN_i,toNN_i,D,center_i,MaxInterval,MaxNN); 
    else
      plot_NCS_un1_i_NN(DP_iNan,NCS_un1_i,Penalty_1_i,from_i,to_i,fromNN_i,toNN_i,D,center_i); 
    end
    fprintf('Debug: plot_NCS_un1_i\n');
  end
end

function [to_sc,gapRatio] = findNonSplittableTerminal_right(DP_iNan_filtered,DP_iNan,to_i,toNN_i,to_radius,MaxInterval,MaxNN,meanDP,stdDP,NonBreakWindow)
  gapRatio = 1;

  %% search inside change point
  if toNN_i > to_i   
    to_sc = toNN_i;  
    count = 0;
    for foMI = to_i+1:toNN_i  % fomi: first over MaxInterval
       dp_foMI = DP_iNan_filtered(foMI);   
       if ~isnan(dp_foMI) && dp_foMI > MaxInterval
         count = count + 1;     
       end
       if count > NonBreakWindow
         break;  
       end
    end
    
    posRelative = find(DP_iNan(to_i:foMI-1) <= MaxNN ,1,"last");
    if ~isempty(posRelative)
        to_sc = to_i + posRelative - 1;
    end
  else
    to_sc = to_i;  
  end

  %% search outside change point
  for foMI = to_sc:to_radius  % fomi: first over MaxInterval
    dp_foMI = DP_iNan_filtered(foMI);  
    if ~isnan(dp_foMI) && dp_foMI > MaxInterval
      break;     
    end
  end
  posRelative = find(DP_iNan(to_sc+1:foMI-1) <= MaxNN ,1,"last");
  if ~isempty(posRelative)
     to_sc = to_sc+1 + posRelative - 1;
  end
 
  if to_sc ~= length(DP_iNan_filtered) && ~isnan(DP_iNan_filtered(to_sc))
    dpf_to_next = DP_iNan(to_sc+1);  
    dpf_to = DP_iNan(to_sc); 
    gapRatio = abs(dpf_to_next - dpf_to)/meanDP;
  end
end

function [from_sc,gapRatio] = findNonSplittableTerminal_left(DP_iNan_filtered,DP_iNan,from_i,fromNN_i,from_radius,MaxInterval,MaxNN,meanDP,stdDP,NonBreakWindow)
  gapRatio = 1;

  %% search inside change point
  if fromNN_i < from_i
    count = 0;  
    for foMI = from_i:-1:fromNN_i  % fomi: first over MaxInterval
       dp_foMI = DP_iNan_filtered(foMI);
       if ~isnan(dp_foMI) && dp_foMI > MaxInterval
         count = count + 1;     
       end
       if count > NonBreakWindow
         break;  
       end
    end
    posRelative = find(DP_iNan(foMI+1:from_i) <= MaxNN ,1,"first");
    if isempty(posRelative)
      from_sc = from_i;
    else
      from_sc = (foMI+1) + posRelative - 1;
    end
  else
    from_sc = from_i;  
  end

  %% search outside change point
  for foMI = from_sc:-1:from_radius  % fomi: first over MaxInterval
    dp_foMI = DP_iNan_filtered(foMI);  
    if ~isnan(dp_foMI) && dp_foMI  > MaxInterval
      break;     
    end
  end
  posRelative = find(DP_iNan(foMI+1:from_sc) <= MaxNN ,1,"first");
  if ~isempty(posRelative)
    from_sc = (foMI+1) + posRelative - 1;
  end
 
  if from_sc ~= 1 && ~isnan(DP_iNan_filtered(from_sc))
    dpf_from_before = DP_iNan(from_sc-1);  
    dpf_from = DP_iNan(from_sc); 
    gapRatio = abs(dpf_from_before - dpf_from )/meanDP;
  end
end

function [to_sc,gapRatio] = findNonSplittableTerminalEuc_right(DP_iNan_filtered,DP_iNan,to_i,toNN_i,to_radius,MaxInterval,MaxNN,meanDP,stdDP,NonBreakWindow,subseqLen)
  gapRatio = 1;
  OutSide_On = false;
  %% search inside change point
  if toNN_i > to_i   
    to_sc = toNN_i;  
    count = 0;
    for foMI = to_i+1:toNN_i  % fomi: first over MaxInterval
       dp_foMI = DP_iNan_filtered(foMI);   
       if ~isnan(dp_foMI) && dp_foMI > MaxInterval
         count = count + 1;     
       end
       if count > NonBreakWindow
         break;  
       end
    end
    
    posRelative = find(DP_iNan(to_i:foMI-1) <= MaxNN ,1,"last");
    if ~isempty(posRelative)
        to_sc = to_i + posRelative - 1 + (subseqLen -1);
    end
  else
    to_sc = to_i;  
  end

  %% search outside change point
if  OutSide_On 
  for foMI = to_sc:to_radius  % fomi: first over MaxInterval
    dp_foMI = DP_iNan_filtered(foMI);  
    if ~isnan(dp_foMI) && dp_foMI > MaxInterval
      break;     
    end
  end
  posRelative = find(DP_iNan(to_sc+1:foMI-1) <= MaxNN ,1,"last");
  if ~isempty(posRelative)
     to_sc = to_sc+1 + posRelative - 1;
  end
end
  DEBUG = true;
  if DEBUG && to_sc == 1431
    fprintf('to_sc,length(DP_iNan_filtered)=%d, %d \n',to_sc,length(DP_iNan_filtered));
  end
  if to_sc ~= length(DP_iNan_filtered) && ~isnan(DP_iNan_filtered(to_sc))
    dpf_to_next = DP_iNan(to_sc+1);  
    dpf_to = DP_iNan(to_sc); 
    gapRatio = abs(dpf_to_next - dpf_to)/meanDP;
  end
end

function [from_sc,gapRatio] = findNonSplittableTerminalEuc_left(DP_iNan_filtered,DP_iNan,from_i,fromNN_i,from_radius,MaxInterval,MaxNN,meanDP,stdDP,NonBreakWindow)
  gapRatio = 1;
  OutSide_On = false;
  %% search inside change point
  if fromNN_i < from_i
    count = 0;  
    for foMI = from_i:-1:fromNN_i  % fomi: first over MaxInterval
       dp_foMI = DP_iNan_filtered(foMI);
       if ~isnan(dp_foMI) && dp_foMI > MaxInterval
         count = count + 1;     
       end
       if count > NonBreakWindow
         break;  
       end
    end
    posRelative = find(DP_iNan(foMI+1:from_i) <= MaxNN ,1,"first");
    if isempty(posRelative)
      from_sc = from_i;
    else
      from_sc = (foMI+1) + posRelative - 1;
    end
  else
    from_sc = from_i;  
  end

  %% search outside change point
 if  OutSide_On 
  for foMI = from_sc:-1:from_radius  % fomi: first over MaxInterval
    dp_foMI = DP_iNan_filtered(foMI);  
    if ~isnan(dp_foMI) && dp_foMI  > MaxInterval
      break;     
    end
  end
  posRelative = find(DP_iNan(foMI+1:from_sc) <= MaxNN ,1,"first");
  if ~isempty(posRelative)
    from_sc = (foMI+1) + posRelative - 1;
  end
 end
  if from_sc ~= 1 && ~isnan(DP_iNan_filtered(from_sc))
    dpf_from_before = DP_iNan(from_sc-1);  
    dpf_from = DP_iNan(from_sc); 
    gapRatio = abs(dpf_from_before - dpf_from )/meanDP;
  end
end

function [y,range] = normalizeAvg0Max1(x,center,subseqLen)
    DeadRange_ratio = 2;
    DeadRange = round(subseqLen*DeadRange_ratio);
    % Normalize the data so that:
    %  - Values below or equal to the mean become 0
    %  - The maximum value becomes 1

    mu  = mean(x, 'omitnan');      % Compute the mean (ignoring NaN)
    mx  = max(x, [], 'omitnan');   % Compute the maximum (ignoring NaN)

    % (1) Set all values below or equal to the mean to 0
    y = x;
    y(y <= mu) = 0;

    % (2) Scale the remaining values so that the maximum becomes 1
    if mx > mu
        y = y / mx;   % Normalize by the maximum
    else
        y = zeros(size(x),1);  % If all values are below the mean
    end

    %% Dp NN range
    left = find(y(1:max(1,center-DeadRange))==0,1,'last');
    if isempty(left)
      left = 1;
    end

    right_relative = find(y(center+DeadRange:end)==0,1,'first');
    if isempty(right_relative)
      right = length(y); 
    else
      right = (center + DeadRange) + right_relative -1;  
    end
    range = [left,right];
end


% When largest is 1, smallesst is 0
function DP_weight_inverse = distance_weight_inverse(DP,dmax,dmin,dstd)
  DP_weight = distance_weight(DP,dmax,dmin,dstd);
  DP_weight_inverse = 1 - DP_weight;
end

% When smallest is 1, largest is 0
function DP_weight = distance_weight(DP,dmax,dmin,dstd,Method)
  if ~exist('dmax','var')
     dmax = max(DP);
     dmin = min(DP);
     dstd = std(DP);
  end

  if ~exist('Method','var')
    Method = "linear"; % Method = "non_linear"; 
                     % Method = "Gaussian"; % Method = "inverse";
  end
  if Method == "linear"  
    DP_weight = 1 - (DP - dmin) / (dmax - dmin);
  elseif Method == "inverse" %% Inverse-distance type (for rapid decay)
    % Avoid division by zero by adding eps
    w = 1 ./ (1 + DP);
    % Normalize so max(w)=1, min(w)=0
    if sum(~isnan(w)) == 0 || max(w(~isnan(w))) == min(w(~isnan(w)))  
       DP_weight = ones(length(w),1);
       DP_weight(isnan(DP)) = NaN(sum(isnan(DP)),1);
    else
      DP_weight = (w - min(w(~isnan(w)))) ./ (max(w(~isnan(w))) - min(w(~isnan(w))));
    end
  elseif Method == "Gaussian"
     w = exp( - (DP.^2) / (2*dstd^2) );
     if sum(~isnan(w)) == 0 || max(w(~isnan(w))) == min(w(~isnan(w)))  
       DP_weight = ones(length(w),1);
       DP_weight(isnan(DP)) = NaN(sum(isnan(DP)),1);
     else
       DP_weight = (w - min(w(~isnan(w)))) ./ (max(w(~isnan(w))) - min(w(~isnan(w))));
     end
  elseif Method ==  "non_linear"
    p = 2; p = 0.5;  % If you want to impose a larger penalty on distance, set p to a larger positive value.
    % Step 1: normalize d to [0,1]
    x = (DP - dmin) ./ (dmax - dmin);
    DP_weight = 1 - x.^p;  
  end

  if sum(isnan(DP_weight)) == length(DP_weight)
    DP_weight(isnan(DP_weight)) = ones(sum(isnan(DP_weight)),1);  
  else
    DP_weight(isnan(DP_weight)) = max(DP_weight(~isnan(DP_weight)))*ones(sum(isnan(DP_weight)),1);
  end
end

function y = centeredMinFilter_movmin(x, halfWindow)
    x = x(:);
    w = 2*halfWindow + 1;
    y = movmin(x, w, 'omitnan'); % centered by default
    y(isnan(x)) = NaN;
end

function y = centeredMinFilter(x, halfWindow)
% centeredMinFilter:
%   For each point in the time series x, compute the minimum value
%   within a centered window of size (2*halfWindow + 1).
%   NaN values are ignored.
%
% Input:
%   x           : input time series (vector)
%   halfWindow  : number of points left/right from center
%
% Output:
%   y           : time series of local minimum values

n = length(x);
y = nan(n,1);

for i = 1:n
    % define window index
    idx1 = max(1, i - halfWindow);
    idx2 = min(n, i + halfWindow);

    % take min in window, omit NaN
    y(i) = min(x(idx1:idx2), [], 'omitnan');
end
    y(isnan(x)) = NaN*ones(sum(isnan(x)),1);
end

function Penalty = penalty_score_order1_NNradius_WithDPdecay(from_i, to_i, from_NNradius, to_NNradius,D,DP,dmax,dmin,dstd,HalfWindow)
  Dlen = length(D);
   
  Penalty = zeros(Dlen,1);
  center = floor((from_i+to_i)/2);
  radisuLen = to_NNradius - from_NNradius + 1;
  
  leftRange = (from_NNradius:center)';
  DP_filtered_left = centeredMinFilter(DP(leftRange), HalfWindow); 
  DP_weightInverse_left = distance_weight_inverse(DP_filtered_left,dmax,dmin,dstd);
  % DP_weightInverse_left = distance_weight(DP_filtered_left,dmax,dmin,dstd);
  Penalty(leftRange) = ((1:length(leftRange))').*DP_weightInverse_left;

  rightRange = ((center+1):to_NNradius)';
  DP_filtered_right = centeredMinFilter(DP(rightRange), HalfWindow); 
  % if isempty(DP_filtered_right);fprintf('debug\n');end
  DP_weightInverse_right = distance_weight_inverse(DP_filtered_right,dmax,dmin,dstd);  
  % DP_weightInverse_right = distance_weight(DP_filtered_right,dmax,dmin,dstd); 
  Penalty(rightRange) = ((fliplr(1:length(rightRange)))').*DP_weightInverse_right;

  x = [from_i, to_i]; % Given x-values (known data points)
  Penalty(from_i:to_i) = ((from_i-from_NNradius)+(to_NNradius-to_i))/2;
  Penalty = Penalty/radisuLen;

  DEBUG = false;
  if DEBUG && ismember(from_i,[1980,2058])
    fprintf('debug\n');

    Weight = zeros(Dlen,1);  
    Weight(leftRange)  = distance_weight(DP_filtered_left,dmax,dmin,dstd);
    Weight(rightRange) = distance_weight(DP_filtered_right,dmax,dmin,dstd);

    DP_filtered = zeros(Dlen,1); 
    DP_filtered(leftRange) = DP_filtered_left;
    DP_filtered(rightRange) = DP_filtered_right; 
    
    WeightDecay = zeros(Dlen,1);
    WeightDecay(leftRange) = DP_weightInverse_left;
    WeightDecay(rightRange) = DP_weightInverse_right;

    D_range = (1:length(D))';
    figure(); Row = 6;
    subplot(Row,1,1);
      plot(D_range,D); xlim([1 length(D)]);
      hold on;  
      Range_i = (from_NNradius:to_NNradius)'; plot(Range_i,D(Range_i),'r','LineWidth',1);
      Range_i = (from_i:to_i)'; plot(Range_i,D(Range_i),'k','LineWidth',2);
      title('raw');
    subplot(Row,1,2);
      DP_pad = zeros(length(D),1);
      DP_pad(1:length(DP)) = DP;
      plot(D_range,DP_pad); xlim([1 length(D)]);
      hold on;  
      Range_i = (from_NNradius:to_NNradius)'; plot(Range_i,DP_pad(Range_i),'r','LineWidth',1);
      Range_i = (from_i:to_i)'; plot(Range_i,DP_pad(Range_i),'k','LineWidth',2);
      title('disatance profile'); 
    subplot(Row,1,3);  
      plot(D_range,DP_filtered); xlim([1 length(D)]);  
      hold on;  
      Range_i = (from_NNradius:to_NNradius)'; plot(Range_i,DP_filtered(Range_i),'r','LineWidth',1);
      Range_i = (from_i:to_i)'; plot(Range_i,DP_filtered(Range_i),'k','LineWidth',2);
      title('DP filtered'); 
    subplot(Row,1,4);
      plot(D_range,Weight); xlim([1 length(D)]); %  ylim([-0.1,1.1]);
      hold on;  
      Range_i = (from_NNradius:to_NNradius)'; plot(Range_i,Weight(Range_i),'r','LineWidth',1);
      Range_i = (from_i:to_i)'; plot(Range_i,Weight(Range_i),'k','LineWidth',2);
      title('weight');  
    subplot(Row,1,5);
      plot(D_range,WeightDecay); xlim([1 length(D)]); %  ylim([-0.1,1.1]);
      hold on;  
      Range_i = (from_NNradius:to_NNradius)'; plot(Range_i,WeightDecay(Range_i),'r','LineWidth',1);
      Range_i = (from_i:to_i)'; plot(Range_i,WeightDecay(Range_i),'k','LineWidth',2);
      title('weight decay');   
    subplot(Row,1,6);
      plot(D_range,Penalty);  xlim([1 length(D)]); 
      title('penalty') 
  end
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

function Penalty = penalty_score_order1_NNradius_term(from_subseq, to_subseq, from_NNradius, to_NNradius,radiusLenOneside,Dlen)
  Penalty = zeros(Dlen,1);
  center = floor((from_subseq+to_subseq)/2);
  radisuLen = to_NNradius - from_NNradius + 1;

  % left penalty
  LeftPenalty = (1:radiusLenOneside+center)';  
  LeftPenalty_resize = resizeArray(LeftPenalty, center-from_NNradius+1);
  Penalty(from_NNradius:center) = LeftPenalty_resize;
  %{
  leftStart = length(LeftPenalty) - (center-from_NNradius+1) + 1;
  Penalty(from_NNradius:center) = LeftPenalty(leftStart:end);
  %}

  % right penalty
  RightPenalty = fliplr(1:radiusLenOneside+center)';
  RightPenalty_resize = resizeArray(RightPenalty, to_NNradius-(center+1)+1);
  Penalty((center+1):to_NNradius) = RightPenalty_resize;
  %{
  RightPenalty = fliplr(1:radiusLenOneside+center)';
  Penalty((center+1):to_NNradius) = RightPenalty(1:(to_NNradius-(center+1)+1));
  %} 
  x = [from_subseq, to_subseq]; % Given x-values (known data points)
  Penalty(from_subseq:to_subseq) = ((from_subseq-from_NNradius)+(to_NNradius-to_subseq))/2;
  Penalty = Penalty/radisuLen;
end

function B = resizeArray(A, L)
    % A : original array (length N)
    % L : desired length
    % B : resized array (start/end preserved)

    N = length(A);
    x  = linspace(1, N, N);      % original index positions
    xi = linspace(1, N, L);      % new index positions
    B  = interp1(x, A, xi, 'linear');  % linear interpolation
end

function Penalty = penalty_score_gap_NNradius(from_sc, to_sc, from_radius,to_radius,gapRatio_from,gapRatio_to,Dlen)
  Penalty = zeros(Dlen,1);

  if from_sc > 1
    Penalty_len_left = (from_sc-1) - from_radius + 1;
    Penalty(from_radius:from_sc-1) = gapRatio_from*linspace(0, 1, Penalty_len_left)';
  else
    Penalty_len_left = 0;
  end
  if to_sc < Dlen
    Penalty_len_right = to_radius - (to_sc+1) + 1;
    Penalty(to_sc+1:to_radius) = gapRatio_to*linspace(1, 0, Penalty_len_right)'; 
  else
    Penalty_len_right = 0;
  end

  Penalty_len = Penalty_len_left + Penalty_len_right;
  if Penalty_len ~= 0
   Penalty = Penalty/Penalty_len;
  end
end

function plot_NCS_un1_i_NN(DP_i,NCS_un1_i,Penalty_i,from_i,to_i,fromNN_i,toNN_i,D,center) 
    figure(); Row = 3;
    subplot(Row,1,1);
      plot((1:length(D)),D); xlim([1 length(D)]);
      hold on;  
      Range_i = (from_i:to_i); plot(Range_i,D(Range_i),'k','LineWidth',2);
      Range_i = (fromNN_i:toNN_i); plot(Range_i,D(Range_i),'r','LineWidth',2);
      title('raw');
    subplot(Row,1,2);
      plot((1:length(D)),DP_i); xlim([1 length(D)]);
      hold on;  
      xline(center,'--');
      Range_i = (from_i:to_i); plot(Range_i,DP_i(Range_i),'k','LineWidth',2);
      Range_i = (fromNN_i:toNN_i); plot(Range_i,DP_i(Range_i),'r','LineWidth',2);
      title(['distance profile center=',num2str(center),' len=',num2str(to_i-from_i)]);
    subplot(Row,1,3);
      NCS_ad = NCS_un1_i - Penalty_i; 
      plot((1:length(D)),NCS_ad); xlim([1 length(D)]);    
      hold on;
      xline(center,'--');
      Range_i = (from_i:to_i); plot(Range_i,NCS_ad(Range_i),'k','LineWidth',2);
      Range_i = (fromNN_i:toNN_i); plot(Range_i,NCS_ad(Range_i),'r','LineWidth',2);
      title('socre');
end

function  plot_NCS_un1_i_DP(DP_iNan,DP_iNan_filtered,NCS_un1_i,Penalty_i,from_i,to_i,fromNN_i,toNN_i,D,center,MaxInterval,MaxNN) 
 figure(); Row = 4;
    subplot(Row,1,1);
      plot((1:length(D)),D); xlim([1 length(D)]);
      hold on;  
      Range_i = (from_i:to_i); plot(Range_i,D(Range_i),'k','LineWidth',2);
      Range_i = (fromNN_i:toNN_i); plot(Range_i,D(Range_i),'r','LineWidth',2);
      title('raw');
    subplot(Row,1,2);
      plot((1:length(D)),DP_iNan); xlim([1 length(D)]);
      hold on;  
      xline(center,'--');
      yline(MaxInterval,'k:');
      yline(MaxNN,'r:');
      Range_i = (from_i:to_i); plot(Range_i,DP_iNan(Range_i),'k','LineWidth',2);
      Range_i = (fromNN_i:toNN_i); plot(Range_i,DP_iNan(Range_i),'r','LineWidth',2);
      title(['distance profile center=',num2str(center),' len=',num2str(to_i-from_i),'[interval NN]=[',num2str(MaxInterval),' ',num2str(MaxNN),']']);
    subplot(Row,1,3);
      plot((1:length(D)),DP_iNan_filtered); xlim([1 length(D)]);
      hold on;  
      xline(center,'--');
      yline(MaxInterval,'k:');
      yline(MaxNN,'r:');
      Range_i = (from_i:to_i); plot(Range_i,DP_iNan_filtered(Range_i),'k','LineWidth',2);
      Range_i = (fromNN_i:toNN_i); plot(Range_i,DP_iNan_filtered(Range_i),'r','LineWidth',2);
      title(['filtered distance profile center=',num2str(center),' len=',num2str(to_i-from_i)]);   
    subplot(Row,1,4);
      NCS_ad = NCS_un1_i - Penalty_i; 
      plot((1:length(D)),NCS_ad); xlim([1 length(D)]);    
      hold on;
      xline(center,'--');
      Range_i = (from_i:to_i); plot(Range_i,NCS_ad(Range_i),'k','LineWidth',2);
      Range_i = (fromNN_i:toNN_i); plot(Range_i,NCS_ad(Range_i),'r','LineWidth',2);
      title('socre');
end


 %% Adjustment for the source subsequence [from_i:to_i]
  %{
  srcWin = to_i - from_i + 1;
  if toNN_i < fromNN_i
    from_srcNeib = max(1,from_i-srcWin);
  else
    from_srcNeib = from_i;
  end
  if to_i <= fromNN_i
    to_srcNeib = min(length(DP_iNaN),to_i+srcWin);
  else
    to_srcNeib = toNN_i;  
  end
  NCS_un1_i(from_srcNeib:to_srcNeib) = max(DP_local_weight(DP_local_weight~=1))*ones(to_srcNeib-from_srcNeib+1,1);
  %}

 %% DP 2025-1124
    %{
      NCS_un1_i_org = zeros(length(D),1);  
      NCS_un1_i_org(RadiusRange_i) = Avg0Max1;  
      plot_NCS_un1_i_DP(DP_iNan,NCS_un1_i,NCS_un1_i_org,Penalty_1_i,from_i,to_i,fromNN_i,toNN_i,D,center_i);  
    %}
    %{
      RadiusRange_i = (from_radius:to_radius)';
      center_relative_i = center_i - from_radius + 1;
      DP_radius = DP_iNan(RadiusRange_i);
      dmax_radius = max(DP_radius(~isnan(DP_radius)));
      dmin_radius = min(DP_radius(~isnan(DP_radius)));
      dstd_radius = std(DP_radius(~isnan(DP_radius)));  

      % Radius_weight = zeros(length(D),1);
      Radius_filtered = centeredMinFilter(DP_iNan(RadiusRange_i), HalfWindow); 
      Radius_weight = zeros(length(D),1);
      Radius_weight(RadiusRange_i) = distance_weight(Radius_filtered,dmax_radius,dmin_radius,dstd_radius,"linear");    
      Radius_weight(from_i:to_i) = ones(to_i-from_i+1,1);
      % if length(RadiusRange_i) ~= length(Radius_weight);fprintf('debug\n');end
      
      NCS_un1_i = zeros(length(D),1);
      [Avg0Max1,rangeInRadius] = normalizeAvg0Max1(Radius_weight(RadiusRange_i),center_relative_i,len_i);
      % if from_i == 758;fprintf('debug rangeInRadius\n');end
      NCS_un1_i(RadiusRange_i(rangeInRadius(1):rangeInRadius(2))) = Avg0Max1(rangeInRadius(1):rangeInRadius(2));
      AvgNNrange = Avg0Max1(rangeInRadius(1):rangeInRadius(2));
      rangeNN_from = from_radius + rangeInRadius(1) - 1;
      rangeNN_to = from_radius + rangeInRadius(2) - 1;

      PenaltyMethod = "simple"; % PenaltyMethod = "density"; PenaltyMethod = "density_mean"; PenaltyMethod = "mean";
      if PenaltyMethod == "simple"
        Penalty_1_i = penalty_score_order1_NNradius(rangeNN_from, rangeNN_to, from_radius,to_radius,length(D));
      % Penalty_1_i_base = weight_i * mean(AvgNNrange)*penalty_score_order1_NNradius(from_i, to_i, from_radius,to_radius,length(D));
      elseif PenaltyMethod == "density"
        Penalty_1_i = weight_i*penalty_score_order1_NNradius(rangeNN_from, rangeNN_to, from_radius,to_radius,length(D));  
      elseif PenaltyMethod == "mean"
        Penalty_1_i = mean(AvgNNrange)*penalty_score_order1_NNradius(rangeNN_from, rangeNN_to, from_radius,to_radius,length(D));
      elseif PenaltyMethod == "density_mean"
        Penalty_1_i = sqrt(weight_i * mean(AvgNNrange))*penalty_score_order1_NNradius(rangeNN_from, rangeNN_to, from_radius,to_radius,length(D));
      end
    %}

 %{
function plot_NCS_un1_i_DP(DP_i,NCS_un1_i,NCS_un1_i_org,Penalty_i,from_i,to_i,fromNN_i,toNN_i,D,center) 
    figure(); Row = 4;
    subplot(Row,1,1);
      plot((1:length(D)),D); xlim([1 length(D)]);
      hold on;  
      Range_i = (from_i:to_i); plot(Range_i,D(Range_i),'k','LineWidth',2);
      Range_i = (fromNN_i:toNN_i); plot(Range_i,D(Range_i),'r','LineWidth',2);
      title('raw');
    subplot(Row,1,2);
      plot((1:length(D)),DP_i); xlim([1 length(D)]);
      hold on;  
      xline(center,'--');
      Range_i = (from_i:to_i); plot(Range_i,DP_i(Range_i),'k','LineWidth',2);
      Range_i = (fromNN_i:toNN_i); plot(Range_i,DP_i(Range_i),'r','LineWidth',2);
      title(['distance profile center=',num2str(center),' len=',num2str(to_i-from_i)]);
    subplot(Row,1,3);
      NCS_ad = NCS_un1_i - Penalty_i; 
      plot((1:length(D)),NCS_ad); xlim([1 length(D)]);    
      hold on;
      xline(center,'--');
      Range_i = (from_i:to_i); plot(Range_i,NCS_ad(Range_i),'k','LineWidth',2);
      Range_i = (fromNN_i:toNN_i); plot(Range_i,NCS_ad(Range_i),'r','LineWidth',2);
      title('socre');
    subplot(Row,1,4);
      NCS_ad = NCS_un1_i_org - Penalty_i;  
      plot((1:length(D)),NCS_ad); xlim([1 length(D)]);    
      hold on;
      xline(center,'--');
      Range_i = (from_i:to_i); plot(Range_i,NCS_ad(Range_i),'k','LineWidth',2);
      Range_i = (fromNN_i:toNN_i); plot(Range_i,NCS_ad(Range_i),'r','LineWidth',2);
      title('socre-original');
end
%}