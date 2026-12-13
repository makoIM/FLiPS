function [NnDB,NCS_un1,NCS_ad1,Penalty_1,FeatureMap,FeatureMap_names,SuppLen_median_pvAbs2,InfoDensity,FigInfo] = FLiPS_calculateNCS_poly_NNrange(SegDB,SegDB_names,NnDB,NnDB_names,Param,D,MagInfo)
      BatchWise = true; BatchWise = false;
      % MagCut_On = true; MagCut_On = false;
      FuncName = 'FLiPS_calculateNCS_poly_NNrange';
      InfoDensity = [];
      FigInfo = [];
      DistanceProfile_subseq2PolyCoeff_resampling = false; % not as fast as expected
      %% plot
      if isfield(Param.Plot,"poly")
        PLOT_DP_Poly = Param.Plot.poly.DP_Poly;
        PLOT_DP_Poly_2 = Param.Plot.poly.DP_Poly2;
      else
        PLOT_DP_Poly = false;
        PLOT_DP_Poly_2 = false;
      end

      PRINT_CountPvList = false;

      %% initialization
      NCS_un1 = zeros(length(D),1);    % NCS: Non-change-score, un: unadjusted
      NCS_ad1 = zeros(length(D),1);    % a1: adjusted first order = FLUSS
      Penalty_1 = zeros(length(D),1); 

      %% parameters
      if isfield(Param,"NNradius")
        NNradius = Param.NNradius;
      else
        NNradius = inf;
      end
      Supp_median_Pv2Neg = Param.SegStatistics.negative2.Supp_median;
      Supp_median_Pv2Pos = Param.SegStatistics.positive2.Supp_median;

      PVnumList = Param.ConsecutiveSpike.PVnumList;
      PvList = unique((PVnumList));
      FeatureMap = cell(length(PvList),1);
      if contains(Param.metric.method,"Weighted")
        DegreeThr_on = true;  % DegreeThr_on = false
        DegreeThr = 10;
      else
        DegreeThr_on = false;
      end
      SuppLen_median_List = [];
      for p = 1:length(PvList)
        %% 1. Polynominal Embedding  
        Count_DP_Poly_2 = 0;   Count_DP_Poly_2_Fig = 0;
        key = PvList(p);
        %{
        PrintP = true; PrintP = false;
        if PrintP
          fprintf('[%s] PVnum %d\n',FuncName,key);
        end
        %}
        if contains(Param.metric.method,"PolyInEnb") 
          % N = abs(key) + 8; % N = 2*(abs(key) + 1); 
          if isfield(Param,"Poly") && isfield(Param.Poly,"dim")
            if abs(key) == 2
              N = Param.Poly.dim(1);
            elseif abs(key) == 4
              N = Param.Poly.dim(2); 
            else
              N = abs(key) + 8;
            end  
          else
            if abs(key) == 2
              N = 10;
            elseif abs(key) == 4
              N = 12;  
            else
              N = abs(key) + 8;
            end
          end

          Index_d = SegDB(:,SegDB_names=="type") == key & SegDB(:,SegDB_names=="length") >= N+1;
          SegDB_p = SegDB(Index_d,:);
          S = SegDB_p(:,[find(SegDB_names=="from"),find(SegDB_names=="to")]); 
          if DistanceProfile_subseq2PolyCoeff_resampling
            L0 = max(64, 4*(N+1));  
            G = Spikelet_DistanceProfile_subseq2PolyCoeff_resampledPolyfit(D, S, N,L0);  
          else
            G = Spikelet_DistanceProfile_subseq2PolyCoeff(D, S, N);
          end
          % G = Spikelet_DistanceProfile_subseq2PolyCoeff(D, S, N);
          
          [FeatureCeal,FeatureCeal_names] = Spikelet_SegDB_extractCeal(D,SegDB_p,SegDB_names);
        elseif contains(Param.metric.method,"PolyCeal")
          [Feature_Poly,FeatureCeal,FeatureCeal_names,SegDB_p] = Spikelet_SegDB_fitPolynominal_Ceal(SegDB,SegDB_names,D,key);    
          FeaturesNorm_p = Feature_Poly;
        elseif DegreeThr_on
          [FeaturesNorm_p,Features_p,SegDB_p] = Spikelet_SegDB_fitPolynominal(SegDB,SegDB_names,D, abs(key), DegreeThr);    
        else
          [FeaturesNorm_p,Features_p,SegDB_p] = Spikelet_SegDB_fitPolynominal(SegDB,SegDB_names,D, abs(key));    
        end
        if (exist('FeaturesNorm_p','var') && size(FeaturesNorm_p,1) ~= 0) ...
           || (exist('G','var') && size(G,1) ~= 0)
          if PRINT_CountPvList
            fprintf(['PV=',num2str(PvList(p)),' num = ',num2str(size(SegDB_p,1)),'\n']);   
          end
          if contains(Param.metric.method,"Cid")
            CidNorm_p = Spikelet_SegDB_CidLengthNorm(D,SegDB_p,SegDB_names);
          end
        
       
        %% distance Calculation
        if BatchWise
           opts.dropConst = true;   % offset-invariant
           opts.unitNorm  = true;   % amplitude-invariant  
          [DP_e, nnIndex_e, nnDistance_e] = Spikelet_DistanceProfile_FromPolyCoeff(G, opts);
        end
        SegDB_p_from = SegDB_p(:,SegDB_names=="from"); 
        SegDB_p_to  = SegDB_p(:,SegDB_names=="to");
        SegDB_p_range = [SegDB_p_from,SegDB_p_to]; 
        SegDB_p_mag = SegDB_p(:,SegDB_names=="magnitude");
        SegDB_p_supp = SegDB_p(:,SegDB_names=="length");
        NnDB_p = NaN(size(SegDB_p,1),length(NnDB_names)); 
        for cpi = 1:size(SegDB_p,1)
          if PRINT_CountPvList && cpi ~= 1 && rem(cpi,500) == 1
            fprintf('nn-search pv=%d(%d/%d) (%d/%d) \n',PvList(p),p,length(PvList),cpi,size(SegDB_p,1)); 
          end

          %% (1) extract seg features
          id_pi = SegDB_p(cpi,SegDB_names == "id");  
          from_pi = SegDB_p(cpi,SegDB_names=="from"); 
          % if from_pi == 587; fprintf('[debug:stop] from_pi=%d\n',from_pi); end

          to_pi  = SegDB_p(cpi,SegDB_names=="to");
          mag_pi = SegDB_p(cpi,SegDB_names=="magnitude");
          supp_pi = SegDB_p(cpi,SegDB_names=="length");
          center_pi = SegDB_p(cpi,SegDB_names == "center");
          type_pi = SegDB_p(cpi,SegDB_names == "type");
          length_pi = to_pi - from_pi + 1;

          % SegDB_key = SegDB(SegDB(:,SegDB_names=="type") == key,:);
          % SuppLen_median = median(SegDB_key(:,SegDB_names=="length"));
          SuppLen_median_pi = length_pi;

          if Param.NNrangeType == "fixed"
              SuppLen_median_pi = round((Param.SegStatistics.positive2.Supp_median + Param.SegStatistics.negative2.Supp_median)/2);                
          elseif Param.NNrangeType == "variable"
              SuppLen_median_pi = length_pi;
          end
          SuppLen_median_List = [SuppLen_median_List,SuppLen_median_pi];
          %% (2) restrict the search range by NNradius 
          % restrict the NN range to the standard median
          NNrangeSuppMed_on = true; NNrangeSuppMed_on = false;
          SegDB_p_range_NN_pi = [max(1,from_pi-SuppLen_median_pi*NNradius), min(length(D),to_pi+SuppLen_median_pi*NNradius)]; % definition of neighborhood
          % SegDB_p_range_NN_p =  [max(1,from_pi-abs(type_pi)*Supp_median_Pv2Pos*NNradius), min(length(D),to_pi+abs(type_pi)*Supp_median_Pv2Pos*NNradius)]; % definition of neighborhood
          if NNrangeSuppMed_on
             NNrangeSuppMed_ratio = 10; 
             if sign(type_pi) > 0
               LimitRange_pi = NNrangeSuppMed_ratio*abs(type_pi)*Supp_median_Pv2Pos;  
             else
               LimitRange_pi = NNrangeSuppMed_ratio*abs(type_pi)*Supp_median_Pv2Neg;  
             end    
             SegDB_p_range_NN_p =  [max([1,from_pi-SuppLen_median_pi*NNradius,from_pi-LimitRange_pi*NNradius])...
                                   , min([length(D),to_pi+SuppLen_median_pi*NNradius,to_pi+LimitRange_pi*NNradius])]; 
             SegDB_p_range_NN_pi =  SegDB_p_range_NN_p; 
          end
          
          % test restriction (overlapping)
          Overlapping_index = overlapping_rangeList(SegDB_p_range,[from_pi,to_pi]); 
          NNrange_index = overlapping_rangeList(SegDB_p_range,SegDB_p_range_NN_pi); 
          SurvivedIndex = ~Overlapping_index & NNrange_index;
          SegDB_pe = SegDB_p(SurvivedIndex,:);

          %% (3) calculate DP (distance profile)
          if contains(Param.metric.method,"InEnb")  
           G_pe = G(SurvivedIndex,:);
           g_pe = G(cpi,:);
           opts.dropConst = true;   % offset-invariant
           opts.unitNorm  = true;   % amplitude-invariant
           if BatchWise
             DP_pe = DP_e(SurvivedIndex,cpi);
             % nnIndex_pe = nnIndex_e(cpi);
           else
             [DP_pe, nnIndex_pe] = Spikelet_DistanceProfile_FromPolyCoeff_ForRow(G_pe, g_pe, opts);
           end
          end

          if ~isempty(DP_pe) 
            DP_pe_old = DP_pe;  
            if contains(Param.metric.method,"Cid")
              CidNorm_pe = CidNorm_p(SurvivedIndex);
              cidNorm_pe_i = CidNorm_p(cpi);

              CidNormRatio_pe = max(CidNorm_pe,cidNorm_pe_i)./min(CidNorm_pe,cidNorm_pe_i);
              DP_pe = CidNormRatio_pe.*DP_pe;
            elseif contains(Param.metric.method,"Ceal")
              % ["cid","amplitude","length"]
              Cid_pe = FeatureCeal(SurvivedIndex,FeatureCeal_names=="cid");
              Cid_pe_i = FeatureCeal(cpi,FeatureCeal_names=="cid");
              Amp_pe = FeatureCeal(SurvivedIndex,FeatureCeal_names=="amplitude");
              Amp_pe_i = FeatureCeal(cpi,FeatureCeal_names=="amplitude");
              Len_pe = FeatureCeal(SurvivedIndex,FeatureCeal_names=="length");
              Len_pe_i = FeatureCeal(cpi,FeatureCeal_names=="length");

              CidRatio_pe = max(Cid_pe,Cid_pe_i)./min(Cid_pe,Cid_pe_i);
              Amp_pe = max(Amp_pe,Amp_pe_i)./min(Amp_pe,Amp_pe_i);
              Len_pe = max(Len_pe,Len_pe_i)./min(Len_pe,Len_pe_i);
              LenE2_pe_index = Len_pe>=2;
              LenE2_pe = Len_pe;
              LenE2_pe(LenE2_pe_index) = inf*ones(sum(LenE2_pe_index),1);

              if contains(Param.metric.method,"CealLAC")
                DP_pe = Len_pe.*Amp_pe.*(CidRatio_pe.*DP_pe);
              elseif  contains(Param.metric.method,"CealLACgm") % geometoric mean
                DP_pe = nthroot((Len_pe.*Amp_pe.*CidRatio_pe),3).*DP_pe;
              elseif contains(Param.metric.method,"CealL2AC")
                DP_pe = Len_pe.*Len_pe.*Amp_pe.*(CidRatio_pe.*DP_pe);  
              elseif contains(Param.metric.method,"CealL3AC")
                DP_pe = Len_pe.*Len_pe.*Len_pe.*Amp_pe.*(CidRatio_pe.*DP_pe); 
              elseif contains(Param.metric.method,"CealLE2AC")
                DP_pe = LenE2_pe.*Amp_pe.*(CidRatio_pe.*DP_pe);    
              elseif contains(Param.metric.method,"CealL1p5AC")
                DP_pe = sqrt(Len_pe).*Len_pe.*Amp_pe.*(CidRatio_pe.*DP_pe);  
              elseif contains(Param.metric.method,"CealAC")
                DP_pe = Amp_pe.*(CidRatio_pe.*DP_pe);
              elseif contains(Param.metric.method,"CealA")
                DP_pe = Amp_pe.*DP_pe;  
              elseif contains(Param.metric.method,"CealLC")
                DP_pe = Len_pe.*(CidRatio_pe.*DP_pe);  
              elseif contains(Param.metric.method,"CealL")
                DP_pe = Len_pe.*DP_pe;  
              elseif contains(Param.metric.method,"CealC")
                DP_pe = CidRatio_pe.*DP_pe;  
              end
            end
            
            %% (4) find the nearest neighbor spike           
            [min_val,min_loc] = min(DP_pe);
            fromNN_pi = SegDB_pe(min_loc,SegDB_names == "from");
            toNN_pi = SegDB_pe(min_loc,SegDB_names == "to");
            centerNN_pi = SegDB_pe(min_loc,SegDB_names == "center");
            NN1score_pi = min_val;

            % Falls Within Correct Segment
            CP_gt = Param.dataset.changePointList;
            fallIn_pi = fallsWithinCorrectSegment(min(from_pi,fromNN_pi),max(to_pi,toNN_pi),CP_gt,D);
      
            % NnDB
            NnDB_pi = [from_pi,to_pi,center_pi,length_pi,type_pi,fromNN_pi,toNN_pi,mag_pi,NN1score_pi,fallIn_pi];
            SegDB_index = SegDB(:,SegDB_names=="id") == id_pi;
            % if id_pi == 2851;fprintf('debug\n'); end
            NnDB(SegDB_index,:) = NnDB_pi;
            NnDB_p(cpi,:) = NnDB_pi;
            
            %% (5) calculate Non-change-score         
            % PenaltyMethod = "all"; PenaltyMethod= "no"; PenaltyMethod= "NnRange_suppLenWeight"; PenaltyMethod= "NnRange_spikeDensity"; 
            PenaltyMethod= "NnRange"; PenaltyMethod= "NnRange_spikeDensity"; % PenaltyMethod = "NnRange_spikeDensity_RangeRistricted";
            if ~exist('SegDB_p_range_NN_p','var')
              SegDB_p_range_NN_p = [];
            end
            if contains(Param.metric.method,"_Sw")  % Fig Framework UCR/6 
              radiusLenOnSide_pi = NNradius*length_pi;  
              [NCS_un1_pi,Penalty_1_pi] = SpikeletCP_S2S_calcuateScScoreAndPenalty_byDpWieght(DP_pe,from_pi,to_pi,type_pi,center_pi,fromNN_pi,toNN_pi,centerNN_pi,SegDB_p_range_NN_pi(1),SegDB_p_range_NN_pi(2),radiusLenOnSide_pi,SegDB_pe,SegDB_names,MagInfo,Param);
              
            else
              [NCS_un1_pi,Penalty_1_pi] = calcuateNcsAndPenalty(PenaltyMethod,DP_pe,from_pi,to_pi,fromNN_pi,toNN_pi,SegDB_p_range_NN_pi,SegDB_p_range_NN_p,SegDB_p,SegDB_pe,SegDB_names,D,Param);
            end
            %% sum of NCS
            NCS_ad1_pi = NCS_un1_pi - Penalty_1_pi;
            NCS_un1 = NCS_un1 + NCS_un1_pi;
            NCS_ad1 = NCS_ad1 + NCS_ad1_pi;
            Penalty_1 = Penalty_1 + Penalty_1_pi;
  
          else
            NnDB_pi = [from_pi,to_pi,center_pi,length_pi,type_pi,NaN,NaN,mag_pi,NaN,NaN];
            SegDB_index = SegDB(:,SegDB_names=="id") == id_pi;
            NnDB(SegDB_index,:) = NnDB_pi;
            NnDB_p(cpi,:) = NnDB_pi;       
          end
        end
   
        %% 
        if contains(Param.metric.method,"InEnb") 
          FeatureMap_names = ["key","G""SegDB","NnDB"];
          FeatureMap{p} = {key,G,SegDB_p, NnDB_p};  
        elseif contains(Param.metric.method,"Ceal")
          FeatureMap_names = ["key","FeaturesPoly","FeatureCeal","FeatureCeal_names","SegDB","NnDB"];
          FeatureMap{p} = {key,Feature_Poly,FeatureCeal,FeatureCeal_names,SegDB_p, NnDB_p};  
        else
          FeatureMap_names = ["key","FeaturesNorm","Features","SegDB","NnDB"];
          FeatureMap{p} = {key,FeaturesNorm_p, Features_p,SegDB_p, NnDB_p};
        end
        %  X = FeatureMap{p}; X_feature = X{FeatureMap_names=="Feature"};
        % Feature_p = val{1}{1};  SegDB_p   = val{1}{2};  
       end 
      end

      SuppLen_median_pvAbs2_List = SuppLen_median_List(abs(PvList)==2);
      SuppLen_median_pvAbs2 = mean(SuppLen_median_pvAbs2_List);

     %% penalty for insufficient spike sampling
     if contains(Param.metric.method,"Blc")
        [NCS_un1, Penalty_1,InfoDensity] = adjust_for_insufficientSpikeSampling(NCS_un1, Penalty_1,DP_pe,SegDB,SegDB_names,MagInfo,Param);
     end
    
     %% (6) score-penalty range adjustment 
     Score_Penalty_Adjust = false; Score_Penalty_Adjust = true;
     if Score_Penalty_Adjust && max(Penalty_1) >= max(NCS_un1)
        Penalty_1 = (max(NCS_un1)/max(Penalty_1))*Penalty_1;
     end

     NCS_ad1 = NCS_un1 - Penalty_1;
    
end

%% PenaltyMethod = "NnRange_spikeDensity_RangeRistricted";
function [NCS,Penalty] = calcuateNcsAndPenalty_simple(from,to,fromNN_pi,toNN_pi,NNrange_pi,D_Pe,D,Param)
  NCS = zeros(length(D),1);
  ncs_from = min(from,fromNN_pi);
  ncs_to = max(to,toNN_pi); 

  NCS(ncs_from:ncs_to) = ones(ncs_to-ncs_from+1,1)';
  Penalty = penalty_score_simple(from,to,NNrange_pi,D); 
end
function [NCS_un1_pi,Penalty_1_pi] = calcuateNcsAndPenalty(PenaltyMethod,DP_pe,from_pi,to_pi,fromNN_pi,toNN_pi,SegDB_p_range_NN_pi,SegDB_p_range_NN_p,SegDB_p,SegDB_pe,SegDB_names,D,Param)
  % calculate NCS

  ncs_from_pi = min(from_pi,fromNN_pi);
  ncs_to_pi = max(to_pi,toNN_pi);             
  NCS_un1_pi = zeros(length(D),1); 
  if PenaltyMethod == "NnRange_suppLenWeight"
     NCS_un1_pi(ncs_from_pi:ncs_to_pi) = (supp_pi/SuppLen_median_pi)*ones(ncs_to_pi-ncs_from_pi+1,1);  
  else
     NCS_un1_pi(ncs_from_pi:ncs_to_pi) = ones(ncs_to_pi-ncs_from_pi+1,1);
  end
  Penalty_1_pi = penalty_score_for_SegDB(PenaltyMethod,from_pi,to_pi,fromNN_pi,toNN_pi,SegDB_p_range_NN_pi,SegDB_p_range_NN_p,SegDB_p,SegDB_pe,SegDB_names,D,Param);
end

function Penalty_1_pi = penalty_score_for_SegDB(PenaltyMethod,from_pi,to_pi,fromNN_pi,toNN_pi,SegDB_p_range_NN_pi,SegDB_p_range_NN_p,SegDB_p,SegDB_pe,SegDB_names,D,Param)
            if PenaltyMethod == "simple"
              Penalty_1_pi = penalty_score_simple(from_pi,to_pi,SegDB_p_range_NN_pi,D);   
            elseif PenaltyMethod == "NnRange"
              Penalty_1_pi = penalty_score_for_SegDB_approximation_NnRange(from_pi,to_pi,SegDB_p_range_NN_pi,D,SegDB_pe,SegDB_names);
            elseif PenaltyMethod == "NnRange_spikeDensity"
              Penalty_1_pi = penalty_score_for_SegDB_approximation_NnRange(from_pi,to_pi,SegDB_p_range_NN_pi,D,SegDB_pe,SegDB_names);
              % BaseTimeScale = Param.
              BaseTimeScale = ceil((Param.SegStatistics.positive2.Supp_median + Param.SegStatistics.negative2.Supp_median)/2);
              ScaleMultiplier = 5; ScaleMultiplier = 0;      
              weight_i = Spikelet_SegDB_spikeDensityWeight(from_pi,to_pi,SegDB_p,SegDB_names,length(D),BaseTimeScale,ScaleMultiplier);
              Penalty_1_pi = weight_i*Penalty_1_pi;       
            elseif PenaltyMethod == "NnRange_spikeDensity_RangeRistricted"
              Penalty_1_pi = penalty_score_simple_rangeRsitricted(from_pi,to_pi,fromNN_pi,toNN_pi,SegDB_p_range_NN_p,D);   
              BaseTimeScale = ceil((Param.SegStatistics.positive2.Supp_median + Param.SegStatistics.negative2.Supp_median)/2);
              ScaleMultiplier = 5; ScaleMultiplier = 0;      
              weight_i = Spikelet_SegDB_spikeDensityWeight(from_pi,to_pi,SegDB_p,SegDB_names,length(D),BaseTimeScale,ScaleMultiplier);
              Penalty_1_pi = weight_i*Penalty_1_pi; 
            elseif PenaltyMethod == "NnRange_suppLenWeight"
              Penalty_1_pi = penalty_score_for_SegDB_approximation_NnRange(from_pi,to_pi,SegDB_p_range_NN_pi,D,SegDB_pe,SegDB_names);
              Penalty_1_pi = (supp_pi/SuppLen_median)*Penalty_1_pi;
            elseif PenaltyMethod == "no"
              Penalty_1_pi = zeros(length(D),1);
            end
end

function NoNExclusion_index = overlapping_rangeList(SegDB_range,range)
  NoNExclusion_index = false(size(SegDB_range,1),1);
  for i = 1:size(SegDB_range,1)
    from_i = SegDB_range(i,1);
    to_i = SegDB_range(i,2);

    [OVERLAP_i, overlap_length_i,overlap_range_i] = overlapping_range([from_i,to_i],range);
    NoNExclusion_index(i) = OVERLAP_i;
  end
end

function [OVERLAP, overlap_length,overlap_range] = overlapping_range(range_1,range_2)
  from_1 = range_1(1);
  to_1 = range_1(2);
  from_2 = range_2(1);
  to_2 = range_2(2);

  overlap_range = [];
  if (from_2 <= from_1 && from_1 <= to_2)     % range_2 proceeds
    OVERLAP = true;  
    overlap_range = [from_1, min(to_1,to_2)];
  elseif (from_1 <= from_2 && from_2 <= to_1) % range_1 proceeds
    OVERLAP = true;  
    overlap_range = [from_2,min(to_1,to_2)];
  elseif (from_2 <= from_1 && to_1 <= to_2)      % range_2 includes range_1
    OVERLAP = true;  
    overlap_range = [from_1,to_1];
  elseif (from_1 <= from_2 && to_2 <= to_1)      % range_1 includes range_2
    OVERLAP = true;  
    overlap_range = [from_2,to_2];
  else
    OVERLAP = false;
  end

  if isempty(overlap_range)
    overlap_length = 0;
  else
    overlap_length = overlap_range(2) - overlap_range(1) + 1;
  end
end

function Bool = fallsWithinCorrectSegment(from,to,CP_gt,D)
  Bool = false;
  if size(CP_gt,1) > size(CP_gt,2)
    CP_gt = CP_gt';  
  end
  CP_gt = [1,CP_gt,length(D)];
  for i = 1:length(CP_gt)-1
    from_gt_i = CP_gt(i);
    to_gt_i = CP_gt(i+1);
    if from_gt_i <= from && to <= to_gt_i
      Bool = true;
      return;
    end
  end
end

function Penalty = penalty_score_simple(from_subseq,to_subseq,NnRange,D)
  SumOrLen = "sum"; SumOrLen = "len";

  from_NNradius = round(NnRange(1)); to_NNradius = round(NnRange(2));
  Penalty = zeros(length(D),1);
  center = floor((from_subseq+to_subseq)/2);
  radisuLen = to_NNradius - from_NNradius + 1;

  Penalty(from_NNradius:center) = (1:(center-from_NNradius+1))';
  Penalty((center+1):to_NNradius) = (fliplr(1:(to_NNradius-(center+1)+1)))';
  
  x = [from_subseq, to_subseq]; % Given x-values (known data points)
  Penalty(from_subseq:to_subseq) = ((from_subseq-from_NNradius)+(to_NNradius-to_subseq))/2;
  if SumOrLen == "sum"
    Penalty = Penalty/sum(Penalty);  
  elseif SumOrLen == "len"
    Penalty = Penalty/radisuLen;  
  end
end

function Penalty = penalty_score_simple_rangeRsitricted(from_src,to_src,from_NN,to_NN,NnRange,D)
  SumOrLen = "sum"; SumOrLen = "len";
  Penalty = zeros(length(D),1);

  from_score = min(from_src,from_NN);
  to_score = max(to_src,to_NN);
  len_score = to_score - from_score + 1;
  
  from_NNradius = round(NnRange(1)); to_NNradius = round(NnRange(2));
  len_NNradius = to_NNradius - from_NNradius + 1;
  
  if len_score > len_NNradius
    return;
  end

  center = floor((from_src+to_src)/2);
  radisuLen = to_NNradius - from_NNradius + 1;
  Penalty(from_NNradius:center) = (1:(center-from_NNradius+1))';
  Penalty((center+1):to_NNradius) = (fliplr(1:(to_NNradius-(center+1)+1)))';
  
  x = [from_src, to_src]; % Given x-values (known data points)
  Penalty(from_src:to_src) = ((from_src-from_NNradius)+(to_NNradius-to_src))/2;
  if SumOrLen == "sum"
    Penalty = Penalty/sum(Penalty);  
  elseif SumOrLen == "len"
    Penalty = Penalty/radisuLen;  
  end
end

function Penalty = penalty_score_for_SegDB_approximation_NnRange(from_subseq,to_subseq,NnRange_org,D,SegDB_pe,SegDB_names)
  SumOrLen = "sum"; SumOrLen = "sum2"; SumOrLen = "len"; % SumOrLen = "len2";

  from_NNradius = round(NnRange_org(1)); to_NNradius = round(NnRange_org(2));
  Penalty = zeros(length(D),1);
  center = floor((from_subseq+to_subseq)/2);
  radisuLen = to_NNradius - from_NNradius + 1;

  Penalty(from_NNradius:center) = (1:(center-from_NNradius+1))';
  Penalty((center+1):to_NNradius) = (fliplr(1:(to_NNradius-(center+1)+1)))';
  
  % x = [from_subseq, to_subseq]; % Given x-values (known data points)
  Penalty(from_subseq:to_subseq) = ((from_subseq-from_NNradius)+(to_NNradius-to_subseq))/2;
  if SumOrLen == "sum"   % the sum of the probability is 1
    Penalty = (Penalty/sum(Penalty));
  elseif SumOrLen == "sum2" 
    Penalty = 2*(Penalty/sum(Penalty));  
  elseif SumOrLen == "len"
    Penalty = Penalty/radisuLen;  
  elseif SumOrLen == "len2"
    Penalty = Penalty/(2*radisuLen);     
  end
  % 
  %{
    figure(); plot((1:length(Penalty)),Penalty);xlim([1,length(Penalty)]);
  %}
end

function [NCS_un1, Penalty_1,InfoDensity] = adjust_for_insufficientSpikeSampling(NCS_un1, Penalty_1,DP_pe,SegDB,SegDB_names,MagInfo,Param)
        D = MagInfo.data_org;
        % blc_1. Generation of supplementary spike information　(from,to)
        Thr_deinsity = 4;    % PV num2 +-, PV num4 +- 4/2 
        Thr_BlanckScalingFactor = Param.NNradius;  
        Thr_BlanckScalingFactor = 10;  Thr_BlanckScalingFactor = round(Param.NNradius/3);  
        Supp_median_neg = Param.SegStatistics.negative2.Supp_median;
        Supp_median_pos = Param.SegStatistics.positive2.Supp_median;
        Supp_median = round((Supp_median_neg+Supp_median_pos)/2);
        Thr_NeibLength = (Supp_median * Param.NNradius/2);
        [ContBlankReigons,Density,Density_timeAvg,FlatRegions,Supp,Supp_timeAvg,InfoDensity] ...
              = SpikeletCP_selcectFlatRegionsForInsufficientSpikeSampling(SegDB,SegDB_names,Param.SegStatistics,MagInfo,Thr_BlanckScalingFactor);
        
        SpikeAd_names = ["center","from","to","nn_center"];
        SpikeAd = [];
        for cr = 1:size(ContBlankReigons,1)
            from_cr = ContBlankReigons(cr,1); 
            to_cr = ContBlankReigons(cr,2);  
            len_cr = to_cr - from_cr + 1;
            num_cr = round(len_cr/Supp_median);
            for crp = 1:num_cr
                from_crp = from_cr+Supp_median*(crp-1)+1;    
                to_crp   = from_cr+Supp_median*crp;
              if crp == 1
                from_crp = from_cr; 
              elseif crp == num_cr  
                to_crp = to_cr; 
              end
              center_crp = floor((from_crp+to_crp-1)/2);
              SpikeAd = [SpikeAd; center_crp,from_crp,to_crp,NaN];
            end
        end
      if ~isempty(SpikeAd)
        % blc_2. For each spike, randomly select a spike within the NNrange, compute NCS_un1 and Penalty_1, and add them.
        From_ad = SpikeAd(:,SpikeAd_names == "from");
        To_ad   = SpikeAd(:,SpikeAd_names == "to");
        NCS_adjust = zeros(length(D),1); Penalty_adjust = zeros(length(D),1);
        for crp = 1:size(SpikeAd,1)
          from_crp = SpikeAd(crp,SpikeAd_names=="from");
          to_crp = SpikeAd(crp,SpikeAd_names=="to");
          RangeMode = "MedianRange"; RangeMode = "BlankLength";
          if RangeMode == "MedianRange"
            fromRange_crp = max(1,from_crp -  Param.NNradius*Supp_median + 1);
            toRange_crp = min(length(D),to_crp +  Param.NNradius*Supp_median - 1); 
          elseif RangeMode == "BlankLength"
            fromRange_crp = max(1,from_crp -  Param.NNradius*len_cr + 1);
            toRange_crp = min(length(D),to_crp +  Param.NNradius*len_cr - 1);
          end
          NNrange_crp = [fromRange_crp,toRange_crp];
          rangeIn_crps = find(fromRange_crp <= From_ad & To_ad <= toRange_crp);
          % if rangeIn_crps == 31; fprintf('debug\n');end
          rangeIn_crps = setdiff(rangeIn_crps,crp);
          % rng('shuffle','twister');
          nnIndex_crp = rangeIn_crps(randperm(length(rangeIn_crps), 1));
          from_NN_crp = SpikeAd(nnIndex_crp,SpikeAd_names=="from");
          to_NN_crp = SpikeAd(nnIndex_crp,SpikeAd_names=="to");
          center_NN_crp = SpikeAd(nnIndex_crp,SpikeAd_names=="center");
          SpikeAd(crp,SpikeAd_names=="nn_center") = center_NN_crp;
          [NCS_adjust_cr,Penalty_adjust_cr] = calcuateNcsAndPenalty_simple(from_crp,to_crp,from_NN_crp,to_NN_crp,NNrange_crp,DP_pe,D,Param);
          NCS_adjust = NCS_adjust + NCS_adjust_cr;  
          Penalty_adjust = Penalty_adjust + Penalty_adjust_cr;
        end

        % blc_3. adjust Penalty and NCS_ad1
        NCS_un1 = NCS_un1 + NCS_adjust;
        Penalty_1= Penalty_1 + Penalty_adjust;
      end

      Info = struct;

end

