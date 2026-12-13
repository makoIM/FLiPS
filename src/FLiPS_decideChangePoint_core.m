function [CP_spikelet,CPindicator,CPindicator_names,MagInfo_ad_sym,MagInfo_raw_sym,CpInfo] = FLiPS_decideChangePoint_core(NCS_ad,NCS_raw,Info,Method)
  FuncName = 'FLiPS_decideChangePoint_core';

  CP_spikelet = [];
  CpInfo = struct;
  
  %% internal default parameters
  Thr_ValleyMagSelectBasis = 0.5; 
  Thr_segMagSumRatio = 1.25; 
  Thr_advalBasis = 0.2;

  %% data feature
  ValAmp_NcsRaw = max(NCS_raw) - min(NCS_raw);
  PV2_suppPos_median = Info.Param.SegStatistics.positive2.Supp_median;
  PV2_suppNeg_median = Info.Param.SegStatistics.negative2.Supp_median;
  % Thr_winLen = round((PV_pos*PV2_suppPos_median + PV_neg*PV2_suppNeg_median)/2);
  Thr_winLen = round((PV2_suppPos_median + PV2_suppNeg_median)/2);
  if isfield(Info.Param,"NNradius") && Info.Param.NNradius < inf
    ProximityRadius = Thr_winLen*round((Info.Param.NNradius));      
  else
    ProximityRadius = 0;
  end

  %% AD_sym: spike decomposition
  Operation = struct;
  Operation.initial = 'symmetric';
  Operation.operation_sequence =  {'restrictSupportByMagnitude'};
  Operation.operation_name = '_ResSM';
  Operation.restrictSupportByMagnitude.magnitude = ValAmp_NcsRaw*Thr_ValleyMagSelectBasis;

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

  AdVal_sym = (NCS_ad-min(NCS_ad))/(max(NCS_ad)-min(NCS_ad));
  ValleyMag_ad = abs(MagNeg_ad_sym)/ValAmp_NcsRaw;
  ValleyMag_ad_DescSorted  = sort(abs(ValleyMag_ad), 'descend');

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

  %% global feature
  Thr_principalMagNegRatio = 0.2; Thr_principalMagNegSuppRatio = 0.5;
  [center_principal,segMagSum_ad_principal,segMagSum_raw_principal,mag_ad2raw_sym_principal,mag_ad2ad_sym_principal] ...
      = calc_segMagSumPrincipal(MagInfo_ad_sym,MagInfo_raw_sym,Thr_principalMagNegRatio,Thr_principalMagNegSuppRatio);
  relLenWin = length(NCS_ad)/Thr_winLen;
  [magNegValRatio_principal,magNegRawCenter_principal,magNegVal_principal] = find_rawNeib_magNeg(center_principal,MagNeg_raw_sym,NCS_raw,2*Thr_winLen);
  
  CPindicatorGlobal_names = ["relLenWin","segMagSum_ad_principal","segMagSum_raw_principal"...
                            ,"mag_ra2raw_sym", "mag_ad2raw_sym_principal","mag_ad2ad_sym_principal"];
  CPindicatorGlobal =       [relLenWin,  segMagSum_ad_principal,segMagSum_raw_principal...
                             mag_raw2raw_sym,  mag_ad2raw_sym_principal,  mag_ad2ad_sym_principal];

  if isfield(Info,"SpikeDensity") 
    Thr_SpikeDenstyNNlength = Thr_winLen*5; 
  end
  ZeroFilter = false;

  %% Four criteria for determining change points of ver.1 
  %{
  (1) Global change-point salience(globalNegMag): Global Negative Magnitude
  (2_1) Relative strength of the boundary to top (relMagDiffToTop): Magnitude Difference
  (2_2) Relative strength of the boundary to parent (relMagDiffToParent): Magnitude Difference
  (3) Simplicity of the entire segment(segMagSum): Magnitude Sum
  (4) Local change-point salience(localNegMag): Window-scale Magnitude (one-sided)
  %}
  
  %% (1) decide CpCand and SuppInterval_basis
  if contains(Method,"kGiven")
      CP_gt = Info.Param.dataset.changePointList;
      if isempty(CP_gt) 
        if Method == "kGiven"
          CPcand = [];  
        elseif contains(Method,"kGiven1over")
          CPcand = NaN(1,1);   
        end
      else
        CPcand = NaN(1,length(CP_gt)); 
      end
  
      SegDB = Info.SegInfo.SegDB;
      Names = Info.SegInfo.SegDB_names;
      LengthRatio = ceil(Info.Param.NNradius/6);  LengthRatio = 5; 
      Index_PVabs2 = abs(SegDB(:,Names=="type")) == 2;
      supp_median = median(SegDB(Index_PVabs2,Names=="length"));
      ExclusionZone = ceil(supp_median*LengthRatio);

      ExcludedZone = false(1,length(MagNeg_ad_sym));
      for i = 1:length(CPcand)
        MagNeg_ad_sym_exc = MagNeg_ad_sym;  
        MagNeg_ad_sym_exc(ExcludedZone) = zeros(sum(ExcludedZone),1); 
        [minVal, minPos] = min(MagNeg_ad_sym_exc);
        CPcand(i) = minPos;
        from = max(1,minPos-ExclusionZone+1);
        to = min(length(MagNeg_ad_sym),minPos+ExclusionZone-1);
        ExcludedZone(from:to) = ones(to-from+1,1);
      end
      CPcand= CPcand(CPcand~=1);
      CPcand_basis = CPcand;
  elseif contains(Method,"vEstimate") 
    [CP,Info_NCEC_cp] = SpikeletCP_NCEC_selectChangePoint(NCS_ad,NCS_raw,Info,Method);
    CPcand = CP; 
    Thr_ValleyMagSelectBasis = Info_NCEC_cp.Thr_ValleyMagSelectBasis;
    Thr_ValleyMagSelectMinimum = Info_NCEC_cp.Thr_ValleyMagSelectMinimum;
  end

  %% CPcand_basis
  MagNeg_ad_sym_CPcand = abs(MagNeg_ad_sym(CPcand));
  MagNegRatio_ad_sym_CPcand = abs(MagNeg_ad_sym(CPcand))/ValAmp_NcsRaw;
  CPcand_basis = CPcand(MagNegRatio_ad_sym_CPcand > Thr_ValleyMagSelectBasis);
  if isempty(CPcand_basis)
    CPcand_basis = CPcand(MagNegRatio_ad_sym_CPcand > 0.45);  % Poly 12
    if isempty(CPcand_basis)  % Euc 74
      adVal_CPcand = (NCS_ad(CPcand)-min(NCS_ad))/(max(NCS_ad)-min(NCS_ad));
      CPcand_basis_index = adVal_CPcand < Thr_advalBasis;
      CPcand_basis = CPcand(CPcand_basis_index);
    end
  end

  adVal_CPcand_basis = (NCS_ad(CPcand_basis)-min(NCS_ad))/(max(NCS_ad)-min(NCS_ad));
  rawVal_CPcand_basis = (NCS_raw(CPcand_basis)-min(NCS_raw))/(max(NCS_raw)-min(NCS_raw));
  [SuppInterval_basis,SuppInterval_basis_names] = intervalInducedByCPcand(CPcand_basis,Mag_ad_sym);
 
  %% baseline segments adjustment
  % 2.1 check segmag of principal in baseline segments
  if size(SuppInterval_basis,1) >= 2
    [principal_magNeg,principal_center] = max(abs(MagNeg_ad_sym));
    principalSeg_left= find(SuppInterval_basis(:,SuppInterval_basis_names=="from")==principal_center);
    principalSeg_right= find(SuppInterval_basis(:,SuppInterval_basis_names=="to")==principal_center);
    if isempty(principalSeg_left)
      segMagRatio_principle_left = 0;  
    else
      segMagRatio_principle_left = SuppInterval_basis(principalSeg_left,SuppInterval_basis_names=="segMagRatioByMax");
    end
    if isempty(principalSeg_right)
      segMagRatio_principle_right = 0;   
    else
      segMagRatio_principle_right = SuppInterval_basis(principalSeg_right,SuppInterval_basis_names=="segMagRatioByMax");
    end
    PrincipalNeib_left = max(1,principal_center-round(ProximityRadius/2));
    PrincipalNeib_right = min(length(NCS_ad),principal_center+round(ProximityRadius/2));
    MagNegPrincipal_neib = min( max(NCS_ad(PrincipalNeib_left:principal_center)),max(NCS_ad(principal_center:PrincipalNeib_right)));
    MagNegValleyNeib_principal = (MagNegPrincipal_neib-NCS_ad(principal_center))/(max(NCS_raw)-min(NCS_raw));
    if mag_raw2raw_sym <= 0.35 && max(segMagRatio_principle_left,segMagRatio_principle_right) >= 1.4 && min(segMagRatio_principle_left,segMagRatio_principle_right) >= 0.9 && MagNegValleyNeib_principal <= 0.5
      ZeroFilter = true;
    end
  end

  %% (2) CP indicators
    CPindicator_names = ["center","nCenter","adVal","adValDiff","rawVal","found"...
                        ,"valleyMag_ad","segMagSumRatio","segMagSumRatio_left","segMagSumRatio_right"...
                        ,"leftSegSeparationDegree","rightSegSeparationDegree"];
    CPindicator = NaN(length(CPcand), length(CPindicator_names));
    SuppRange_names = ["center","from","to","length"];
    SuppRange = NaN(length(CPcand),length(SuppRange_names)); 

    CPcand_sorted = sort(CPcand,'ascend');
    CpCand_suppresion = false(length(CPcand),1);
    for i = 1:length(CPcand)
      center_i = CPcand(i);
      sorted_index_i = find(CPcand_sorted == center_i);
      if sorted_index_i == 1
        left_cand_i = 1;
      else
        left_cand_i = CPcand_sorted(sorted_index_i-1);
      end
      if sorted_index_i == length(CPcand)
        right_cand_i = length(NCS_ad);
      else
        right_cand_i = CPcand_sorted(sorted_index_i+1);
      end

      valleyMag_ad_i =  MagNegRatio_ad_sym_CPcand(i);
      MagNeg_ad_i = MagNeg_ad_sym_CPcand(i);
      adVal_i = (NCS_ad(center_i)-min(NCS_ad))/(max(NCS_ad)-min(NCS_ad));
      Neib_from_i = max(1,center_i-2*Thr_winLen);
      NeibWinOfCenter = (Neib_from_i:min(length(NCS_raw),center_i+2*Thr_winLen));
      [rawVal_i,nCenter_rel_i] = min(NCS_raw(NeibWinOfCenter));
      if isempty(nCenter_rel_i)
        nCenter_i = NaN;  
      else
        nCenter_i = Neib_from_i + nCenter_rel_i - 1;
        rawVal_i = NCS_raw(nCenter_i)/(max(NCS_raw)-min(NCS_raw));
      end

      % default feture value
      % segMagSumRatioMax_i = NaN; 
      segMagSum_left_i = 0; segMagSum_right_i = 0; 
      leftSegSeparationDegree_i = inf; rightSegSeparationDegree_i = inf;
      % if valleyMag_ad_i > Thr_ValleyMagSelectBasis
        
      if ismember(center_i,CPcand_basis)
         adValDiff_i = adVal_i; 
         index_left =  find(SuppInterval_basis(:,SuppInterval_basis_names=="from") == center_i);
         index_right = find(SuppInterval_basis(:,SuppInterval_basis_names=="to") == center_i);
         if ~isempty(index_left)
           segMagSum_left_i = SuppInterval_basis(index_right,SuppInterval_basis_names=="segMagSumSqrt");
         else
           fprintf('[%s] left-segment non-exist at %d.\n',FuncName,center_i);  
         end
         if ~isempty(index_right)
           segMagSum_right_i = SuppInterval_basis(index_left,SuppInterval_basis_names=="segMagSumSqrt");  
         else
           fprintf('[%s] right-segment non-exist at %d.\n',FuncName,center_i);    
         end
         segMagSumRatio_left_i = segMagSum_left_i/MagNeg_ad_i;
         segMagSumRatio_right_i = segMagSum_right_i/MagNeg_ad_i;
         segMagSumRatioMax_i = max(segMagSumRatio_left_i,segMagSumRatio_right_i);
         segMagSumRatioMin_i = min(segMagSumRatio_left_i,segMagSumRatio_right_i);
         segMagSumRatioSum_i = segMagSumRatio_left_i + segMagSumRatio_right_i;
      else  
       if ~isempty(SuppInterval_basis)   
         inSegmentIndex_i = find(SuppInterval_basis(:,SuppInterval_basis_names=="from") < center_i ...
                            & center_i < SuppInterval_basis(:,SuppInterval_basis_names=="to") );
         % left_basis_i = SuppInterval_basis(inSegmentIndex_i,SuppInterval_basis_names=="from");
         % right_basis_i = SuppInterval_basis(inSegmentIndex_i,SuppInterval_basis_names=="to");

         RelaxatioOn = true;  % RelaxatioOn = false;
         NewSegment_left_i = [SuppInterval_basis(inSegmentIndex_i,SuppInterval_basis_names=="from"),center_i];
         NewSegment_right_i = [center_i,SuppInterval_basis(inSegmentIndex_i,SuppInterval_basis_names=="to")];
         
         if inSegmentIndex_i > 1 
           leftSegmentIndex_i = inSegmentIndex_i-1; 
           newSegment_BoundaryCenter_left_i = SuppInterval_basis(leftSegmentIndex_i,SuppInterval_basis_names=="to"); 
           leftSegment_length_i = SuppInterval_basis(leftSegmentIndex_i,SuppInterval_basis_names=="to") - SuppInterval_basis(leftSegmentIndex_i,SuppInterval_basis_names=="from") +1;
         end
         if inSegmentIndex_i < size(SuppInterval_basis,1)
           rightSegmentIndex_i = inSegmentIndex_i+1;
           newSegment_BoundaryCenter_right_i = SuppInterval_basis(inSegmentIndex_i+1,SuppInterval_basis_names=="from");  
           rightSegment_length_i = SuppInterval_basis(rightSegmentIndex_i,SuppInterval_basis_names=="to") - SuppInterval_basis(rightSegmentIndex_i,SuppInterval_basis_names=="from") +1;
         end
        
         NewSegmentLength_right_i = NewSegment_right_i(2) - NewSegment_right_i(1) +1;
         NewSegmentLength_left_i = NewSegment_left_i(2) - NewSegment_left_i(1) +1;
         
         %% candbasis segmag
         segMagSum_left_i = calc_segMagSumSqrtOfInterval(Mag_ad_sym,NewSegment_left_i);
         segMagSum_right_i = calc_segMagSumSqrtOfInterval(Mag_ad_sym,NewSegment_right_i);
         segMagSumRatio_left_i = segMagSum_left_i/MagNeg_ad_i;
         segMagSumRatio_right_i = segMagSum_right_i/MagNeg_ad_i;
         segMagSumRatioMax_i = max(segMagSumRatio_left_i,segMagSumRatio_right_i);
         segMagSumRatioMin_i = min(segMagSumRatio_left_i,segMagSumRatio_right_i);
         segMagSumRatioSum_i = segMagSumRatio_left_i + segMagSumRatio_right_i;
         
         %% cand segmag
         segMagSum_candLeft_i = calc_segMagSumSqrtOfInterval(Mag_ad_sym,[left_cand_i,center_i]);
         segMagSum_candRight_i = calc_segMagSumSqrtOfInterval(Mag_ad_sym,[center_i,right_cand_i]);
         segMagSumRatio_candLeft_i =segMagSum_candLeft_i/MagNeg_ad_i;
         segMagSumRatio_candRight_i = segMagSum_candRight_i/MagNeg_ad_i;
         segMagSumRatio_candMax_i = max(segMagSumRatio_candLeft_i,segMagSumRatio_candRight_i);

         % if (segMagSumRatioMax_i >= Thr_segMagSumRatio || % CpCand_suppresion(inSegmentIndex_i)) % 12/24
         if (segMagSumRatioMax_i >= Thr_segMagSumRatio && segMagSumRatio_candMax_i <= 0.35 ) ...
            || CpCand_suppresion(inSegmentIndex_i)
            CpCand_suppresion(i) = true;
            suppres_index = (NewSegment_left_i(1) < CPcand & CPcand < NewSegment_right_i(2) & ~ismember(CPcand,CPcand_basis));
            CpCand_suppresion(suppres_index) = true(sum(suppres_index),1);
         end

         if inSegmentIndex_i > 1
           % valleyMag_ad_leftSegmentBoundary_i = abs(MagNeg_ad_sym(newSegment_BoundaryCenter_left_i));
           leftSegSeparationDegree_i = NewSegmentLength_left_i/leftSegment_length_i;

           adValLeft_i = (NCS_ad(newSegment_BoundaryCenter_left_i)-min(NCS_ad))/(max(NCS_ad)-min(NCS_ad));
           adValDiff_i = adVal_i - adValLeft_i;

           if inSegmentIndex_i == size(SuppInterval_basis,1)
             rightSegSeparationDegree_i = NewSegmentLength_right_i/leftSegment_length_i;
           end
         end
         if inSegmentIndex_i < size(SuppInterval_basis,1)
           % valleyMag_ad_rightSegmentBoundary_i = abs(MagNeg_ad_sym(newSegment_BoundaryCenter_right_i));
           rightSegSeparationDegree_i = NewSegmentLength_right_i/rightSegment_length_i;
           adValRight_i = (NCS_ad(newSegment_BoundaryCenter_right_i)-min(NCS_ad))/(max(NCS_ad)-min(NCS_ad));
           adValDiff_i = adVal_i - adValRight_i;

           if inSegmentIndex_i == 1
             leftSegSeparationDegree_i = NewSegmentLength_left_i/rightSegment_length_i; 
           end
         end
         if inSegmentIndex_i == 1 &&  size(SuppInterval_basis,1) == 1 % && length(CPcand) == 1
           adValDiff_i = adVal_i;  
         end
       else
         adValDiff_i = 0; 
         segMagSumRatio_left_i = inf;   
         segMagSumRatio_right_i = inf;
         segMagSumRatioMax_i = max(segMagSumRatio_left_i,segMagSumRatio_right_i);
         segMagSumRatioMin_i = min(segMagSumRatio_left_i,segMagSumRatio_right_i);
         segMagSumRatioSum_i = segMagSumRatio_left_i + segMagSumRatio_right_i;
       end
      end
    
    %% (3) CP conditions (Change point conditions)
    if contains(Method,"kGiven") && ~contains(Method,"sdcmp") 
      SelectCpCond = true;
    else
      if ismember(center_i,CPcand_basis)
        SelectCpCond = ~CpCand_suppresion(i); 
      elseif contains(Method,"vEstimate")
          SelectCpCond = true;
      end
    end

    % add change points
    if SelectCpCond
      CP_spikelet = [CP_spikelet; center_i];  
      found_i = 1;
    else
      found_i = 0;  
    end

    CPindicator(i,:) = [center_i,nCenter_i,adVal_i,adValDiff_i,rawVal_i,found_i...
                        ,valleyMag_ad_i,segMagSumRatioMax_i,segMagSumRatio_left_i,segMagSumRatio_right_i...
                        ,leftSegSeparationDegree_i,rightSegSeparationDegree_i];
    end

   %% Post processing 2: Twin Valley
   TwinValleyRevival = true; % TwinValleyRevival = false;
   if TwinValleyRevival && ~contains(Method,"kGiven") && ~contains(Method,"vEstimate") && ~ZeroFilter
   %% out-side TwinValleyRevival  
    OutSideTwinValleyRevival = true; % OutSideTwinValleyRevival = false; 
    if OutSideTwinValleyRevival 
     [Interval_basis,Interval_basis_names] = intervalInducedByCPcand(CP_spikelet,Mag_ad_sym);
     for i = 2:size(Interval_basis,1)-1
       left_basis_i = Interval_basis(i,Interval_basis_names=="from");
       right_basis_i = Interval_basis(i,Interval_basis_names=="to");
       boundaryLR_i = [left_basis_i, right_basis_i];
       CPcandInSeg_i = CPcand(left_basis_i < CPcand & CPcand < right_basis_i);
       if i == 1
         adVal_left_i = 0;
       else
         adVal_left_i = AdVal_sym(left_basis_i);
       end
       if i == size(Interval_basis,1)
         adVal_right_i = 0;
       else
         adVal_right_i = AdVal_sym(right_basis_i);
       end
       
       [adVal_LRmax_i,adVal_index_i] = max([adVal_left_i,adVal_right_i]);
       twinValleyBoundaryOutside = boundaryLR_i(adVal_index_i);
       TwinValleyToBoundary = CPcandInSeg_i(AdVal_sym(CPcandInSeg_i) < adVal_LRmax_i*1.15);
       
       center_i = TwinValleyToBoundary;
       valleyMag_ad_i = ValleyMag_ad(center_i);
       valleyMag_ad_boundary_i = ValleyMag_ad(twinValleyBoundaryOutside);
       
       if length(TwinValleyToBoundary) == 1 && valleyMag_ad_i >= 0.4 
          MagNeg_ad_i = abs(MagNeg_ad_sym(center_i));
          segMagSum_left_i = calc_segMagSumSqrtOfInterval(Mag_ad_sym,[left_basis_i,center_i]);
          segMagSum_right_i = calc_segMagSumSqrtOfInterval(Mag_ad_sym,[center_i,right_basis_i]);
          segMagSumRatio_left_i = segMagSum_left_i/MagNeg_ad_i;
          segMagSumRatio_right_i = segMagSum_right_i/MagNeg_ad_i;
          segMagSumRatioMax_i = max(segMagSumRatio_left_i,segMagSumRatio_right_i);
          segMagSumRatioMin_i = min(segMagSumRatio_left_i,segMagSumRatio_right_i);
          segMagSumRatioSum_i = segMagSumRatio_left_i + segMagSumRatio_right_i;
          
          outsideCp_id = (CPcand == twinValleyBoundaryOutside);
          segMagSumRatio_outside = CPindicator(outsideCp_id,CPindicator_names == "segMagSumRatio");

          if segMagSumRatioMax_i < Thr_segMagSumRatio && segMagSumRatio_outside > Thr_segMagSumRatio
            CP_spikelet = setdiff(CP_spikelet,twinValleyBoundaryOutside);
            CP_spikelet = [CP_spikelet;center_i];
          end
          
       end
     end 
    end
   
    %% in-side TwinValleyRevival  
     InSideTwinValleyRevival = true; % InSideTwinValleyRevival = false; 
     if InSideTwinValleyRevival    
       [Interval_basis,Interval_basis_names] = intervalInducedByCPcand(CP_spikelet,Mag_ad_sym);
       for i = 1:size(Interval_basis,1)
         left_basis_i = Interval_basis(i,Interval_basis_names=="from");
         right_basis_i = Interval_basis(i,Interval_basis_names=="to");
         CPcandInSameSeg_i = CPcand(left_basis_i < CPcand & CPcand < right_basis_i);
         [lowest_adVal_val,lowest_adVal_index] = min(AdVal_sym(CPcandInSameSeg_i));
         lowest_center_i = CPcandInSameSeg_i(lowest_adVal_index);
         TwinValley = CPcandInSameSeg_i(abs(AdVal_sym(CPcandInSameSeg_i)- lowest_adVal_val) <= 0.15);

         if length(TwinValley) == 2 && lowest_adVal_val <= 0.2
           CP_spikelet = [CP_spikelet;lowest_center_i];
         end
       end
     end
   end

   %% Post processing 2: Basin 
   Basin = true; % Basin = false;
   if Basin && ~contains(Method,"kGiven") && ~contains(Method,"vEstimate") && ~ZeroFilter
     Thr_vallayMag_flat = 0.25; % Thr_vallayMag_flat = 0.2;
     QUOTA = 4; 
     CP_spikelet_sorted = sort([1;CP_spikelet;length(NCS_ad)],"ascend");
     for i = 2:length(CP_spikelet_sorted)-1
       % decide both CP candidates 
       center_i = CP_spikelet_sorted(i);
       valleyMag_ad_i = ValleyMag_ad(center_i);
       adVal_i = AdVal_sym(center_i);
       magNeg_ad_i = MagNeg_ad_sym(center_i);
       magNegOneside_ad_i = MagNegOneside_ad_sym(center_i);
       MagThr =  abs(magNegOneside_ad_i)*Thr_vallayMag_flat; 
       [basin_from,basin_to] = Spikelet_searchFlatRegionFromCenter(NCS_ad,center_i,MagThr);
       % [basin_from,basin_to] = Spikelet_searchFlatRegionFromCenter(AdVal_sym,center_i,Thr_vallayMag_flat);

       Basin_len = basin_to - basin_from + 1;
       TerminalInBasinQuater_left = basin_from+round(Basin_len/QUOTA)-1; 
       TerminalInBasinQuater_right = basin_to-round(Basin_len/QUOTA)+1; 
       TerminalInBasin_left =  (basin_from:TerminalInBasinQuater_left)';
       TerminalInBasin_right = (TerminalInBasinQuater_right:basin_to)';
     
       BasinLenByWin = Basin_len/Thr_winLen; 
       [TerminalAdValDiff_left,basinLeftMin_relative] = min(abs(AdVal_sym(TerminalInBasin_left) - AdVal_sym(center_i)));
       basinLeftMin_index = basin_from + basinLeftMin_relative - 1;
       adValQuater_left = AdVal_sym(basinLeftMin_index);
       [TerminalAdValDiff_right,basinRightMin_relative] =  min(abs(AdVal_sym(TerminalInBasin_right) - AdVal_sym(center_i)));
       basinRightMin_index = TerminalInBasinQuater_right + basinRightMin_relative - 1;
       adValQuater_right = AdVal_sym(basinRightMin_index);
       quaterAdvalDiff = abs(adValQuater_right-adValQuater_left);
       basinHalf_len = sum(AdVal_sym(basin_from:basin_to) - min(AdVal_sym(basin_from:basin_to)) <= Thr_vallayMag_flat/4);
       basinHalf_lenByWin = basinHalf_len/Thr_winLen;
       BasinRange_1st = (basin_from:basin_from+round(Basin_len/4)-1);
       BasinRange_2nd = (basin_from+round(Basin_len/4):basin_from+round((3*Basin_len)/4)-1);
       BasinRange_3rd = (basin_from+round((3*Basin_len)/4)-1:basin_to);
       adValMean_terminal = mean([AdVal_sym(BasinRange_1st);AdVal_sym(BasinRange_3rd)]);
       adValMean_center = mean(AdVal_sym(BasinRange_2nd));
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
                 && ((AdVal_sym(center_left)-AdVal_sym(center_i)) < 0.05 || (AdVal_sym(center_right)-AdVal_sym(center_i) < 0.05)) ...
                 && (center_right-center_left+1) > Thr_winLen*Thr_BasinLenByWin_Both

                 BasinBoth = true; 
                 CP_spikelet = setdiff(CP_spikelet,center_i);
                 CP_spikelet = [CP_spikelet;leftBoundaryCand_i;rightBoundaryCand_i];
              end
           end
         end
         if BasinBoth == false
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

            adValDiff_center = AdVal_sym(center_basin) - AdVal_sym(center_i);
            if ValleyMag_ratio > 0.6 && adValDiff_center < 0.1
                BasinOneside = true; 
                CP_spikelet = setdiff(CP_spikelet,center_i);
                CP_spikelet = [CP_spikelet;center_basin];
            end 

            %% expanded basin
            if BasinOneside == false
              left_cand = CP_spikelet_sorted(i-1);
              right_cand = CP_spikelet_sorted(i+1); 
              basin_from_new_relative = find( (ValleyMag_raw(left_cand+1:basin_from) > Thr_ValleyMagSelectBasis-0.1) ...
                  & ((AdVal_sym(left_cand+1:basin_from) - AdVal_sym(center_i)) <= 0.2), 1,'last'); 
              if ~isempty(basin_from_new_relative)
                basin_from_new = left_cand+1+basin_from_new_relative-1;
              else 
                basin_from_new = basin_from;
              end

              basin_to_new_relative = find( (ValleyMag_raw(basin_to:right_cand-1) > Thr_ValleyMagSelectBasis-0.1) ...
                  & ((AdVal_sym(basin_to:right_cand-1) - AdVal_sym(center_i)) <= 0.2), 1,'first'); 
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

                adValDiff_center = AdVal_sym(center_basin) - AdVal_sym(center_i);
                scoreDiffRatio_center = abs(Score(center_basin) - Score(center_i))/(max(Score)-min(Score));
                if ValleyMag_ratio > 0.3 && scoreDiffRatio_center > Thr_ValleyMagSelectBasis-0.1
                  CP_spikelet = setdiff(CP_spikelet,center_i);
                  CP_spikelet = [CP_spikelet;center_basin];
                end 
              end
            end 
         end
       end
     end
   end
   
   %% GlobalTerminalSuppression
   GlobalTerminalSuppression2 = true; % GlobalTerminalSuppression2 = false; 
   if GlobalTerminalSuppression2 && ~contains(Method,"kGiven") && ~contains(Method,"vEstimate") && ~ZeroFilter && length(CP_spikelet) >= 2
     %% 1. terminal within ProximityRadius  
     CP_spikelet_sorted = sort(CP_spikelet,'ascend');
     cp_right = max(CP_spikelet);
     cp_left = min(CP_spikelet);
     % right
     if cp_right > length(NCS_ad) - ProximityRadius + 1 && cp_right > length(NCS_ad)*1/4 
     % if (cp_right > length(NCS_ad) - 5*ProximityRadius + 1) && cp_right > length(NCS_ad)*1/4 

       [magNegValRatio_right,magNegRawCenter_right,magNegVal_right] = find_rawNeib_magNeg(cp_right,MagNeg_raw_sym,NCS_raw,Thr_winLen);    
       valleyMag_right = abs(MagNeg_ad_sym(cp_right));
       segMagSum_inner_right = calc_segMagSumSqrtOfInterval(Mag_ad_sym,[CP_spikelet_sorted(end-1),cp_right]);
       segMagSumRatio_inner = segMagSum_inner_right/valleyMag_right;
       intervalLR_ratio = (length(NCS_ad)-cp_right+1)/(cp_right-CP_spikelet_sorted(end-1)+1);
       valleyMagAdRatio_right = ValleyMag_ad(cp_right);
       rawVal_ratio_right  = RawVal_ratio(cp_right);
       adVal_ratio_right = AdVal_sym(cp_right);
       if magNegValRatio_right < 0.3 && rawVal_ratio_right >= 0.2 && adVal_ratio_right >= 0.2 ...
          && ( segMagSumRatio_inner > 1.25 || intervalLR_ratio < 0.33 )
         CP_spikelet = setdiff(CP_spikelet,cp_right);
       end
     end
     % left
     if cp_left < ProximityRadius
         [magNegValRatio_left,magNegRawCenter_left,magNegVal_left] = find_rawNeib_magNeg(cp_left,MagNeg_raw_sym,NCS_raw,Thr_winLen);    
       valleyMag_left = abs(MagNeg_ad_sym(cp_left));
       segMagSum_inner_left = calc_segMagSumSqrtOfInterval(Mag_ad_sym,[cp_left,CP_spikelet_sorted(2)]);
       intervalLR_ratio = cp_left/(CP_spikelet_sorted(2)-cp_left+1);
       segMagSumRatio_inner = segMagSum_inner_left/valleyMag_left;
       rawVal_ratio_left  = RawVal_ratio(cp_left);
       adVal_ratio_left = AdVal_sym(cp_left);
       if magNegValRatio_left < 0.3 && rawVal_ratio_left >= 0.2 && adVal_ratio_left >= 0.2 ...
          && (segMagSumRatio_inner > 1.25 || intervalLR_ratio < 0.33 )
         CP_spikelet = setdiff(CP_spikelet,cp_left);
       end
     end
    % 2. terminal baseline latest
    if ~isempty(SuppInterval_basis) && length(CPcand_basis) >= 2 
      cpBasis_sorted = sort(CPcand_basis,'ascend');  
      cpBasis_lmost = cpBasis_sorted(1); cpBasis_rmost = cpBasis_sorted(end);

      rawVal_ratio_lmost  = RawVal_ratio(cpBasis_lmost);
      adVal_ratio_lmost = AdVal_sym(cpBasis_lmost);
      segLen_self_left = SuppInterval_basis(1,SuppInterval_basis_names=="length");
      segLen_self_right = SuppInterval_basis(2,SuppInterval_basis_names=="length");
      segLen_right = SuppInterval_basis(3,SuppInterval_basis_names=="length");   
      [magNegNnRawRatio_lmost,magNegNnRawCenter_lmost,magNegNnRawVal_lmost] = find_rawNeib_magNeg(cpBasis_lmost,MagNeg_raw_sym,NCS_raw,Thr_winLen); 
      [magNeg_outerMax, outerMax_pos] = max(abs(MagNeg_ad_sym(1:cpBasis_lmost-1)));
      magNeg_left = abs(MagNeg_ad_sym(cpBasis_lmost));
      magNegRatioOuter_lmost = magNeg_outerMax/magNeg_left;
      % magNeg_outerMax/magNeg_left > 0.65
      % magNegValRatio_lmost < 0.3 && 
      if cpBasis_lmost == min(CP_spikelet) ...
        && ( ... 
             (rawVal_ratio_lmost > 0.4 && magNegRatioOuter_lmost > 0.65) ...  % Euc70
          || (rawVal_ratio_lmost > 0.5 && magNegRatioOuter_lmost > 0.5 && magNegNnRawRatio_lmost < 0.1) ...
          || (segLen_self_left < ProximityRadius*1.5 && rawVal_ratio_lmost > 0.3 && magNegRatioOuter_lmost > 0.3 && magNegNnRawRatio_lmost < 0.1) ...
          )
        % && adVal_ratio_lmost > 0.25 && rawVal_ratio_lmost > 0.4
        CP_spikelet = setdiff(CP_spikelet,cpBasis_lmost);
      end
      % ProximityRadius

      rawVal_ratio_rmost  = RawVal_ratio(cpBasis_rmost);
      adVal_ratio_rmost = AdVal_sym(cpBasis_rmost);
      segLen_self_right = SuppInterval_basis(end,SuppInterval_basis_names=="length");
      segLen_self_left = SuppInterval_basis(end-1,SuppInterval_basis_names=="length");
      segLen_left = SuppInterval_basis(end-2,SuppInterval_basis_names=="length");    
      [magNegNnRawRatio_rmost,magNegNnRawCenter_rmost,magNegNnRawValrmost] = find_rawNeib_magNeg(cpBasis_rmost,MagNeg_raw_sym,NCS_raw,Thr_winLen); 
      [magNeg_outerMax, outerMax_pos] = max(abs(MagNeg_ad_sym(cpBasis_rmost+1:end)));
      magNeg_right = abs(MagNeg_ad_sym(cpBasis_rmost));
      magNegRatioOuter_rmost = magNeg_outerMax/magNeg_right;
      if cpBasis_rmost == max(CP_spikelet) ...
        && ( ...      
            (rawVal_ratio_rmost > 0.4 && magNegRatioOuter_rmost > 0.65) ... % Euc70
         || (rawVal_ratio_rmost > 0.5 && magNegRatioOuter_rmost > 0.5 && magNegNnRawRatio_rmost < 0.1) ... % Poly54
         || (segLen_self_right < ProximityRadius*1.5 && rawVal_ratio_rmost > 0.3 && magNegRatioOuter_rmost > 0.3 && magNegNnRawRatio_rmost < 0.1) ...
         )
      %  || (segLen_left < ProximityRadius*4 && magNegValRatio_rmost < 0.1 )
         CP_spikelet = setdiff(CP_spikelet,cpBasis_rmost);
      end
    end
   end

    %% pick up small Valley with small Segmag  
    PickUpSmallValley = true;
    if PickUpSmallValley && ~contains(Method,"kGiven") && ~contains(Method,"vEstimate") && ~ZeroFilter
      CP_spikelet_sorted = sort(CP_spikelet,'ascend');
      CP_cand_sorted = sort(CPcand,'ascend');
      CP_cand_sorted_withSE = [1;CP_cand_sorted;length(NCS_ad)];
      CP_cand_sorted_withSE_selected = ismember(CP_cand_sorted_withSE,[1;length(NCS_ad);CP_spikelet_sorted]);
      for i = 1:length(CP_cand_sorted)
        cp_cand_i =  CP_cand_sorted(i); 
        cp_cand_index_i = find(CP_cand_sorted_withSE == cp_cand_i);
        if ~ismember(cp_cand_i, CP_spikelet_sorted) ...
            && CP_cand_sorted_withSE_selected(cp_cand_index_i-1) ...
            && CP_cand_sorted_withSE_selected(cp_cand_index_i+1) ...
          
           MagNeg_ad_i = abs(MagNeg_ad_sym(cp_cand_i));
           segMagSum_candLeft_i = calc_segMagSumSqrtOfInterval(Mag_ad_sym,[CP_cand_sorted_withSE(cp_cand_index_i-1),cp_cand_i]);  
           segMagSumRatio_candLeft_i = segMagSum_candLeft_i/MagNeg_ad_i;
           segMagSum_candRight_i = calc_segMagSumSqrtOfInterval(Mag_ad_sym,[cp_cand_i,CP_cand_sorted_withSE(cp_cand_index_i+1)]);  
           segMagSumRatio_candRight_i = segMagSum_candRight_i/MagNeg_ad_i;
           segMagSumRatio_candMax_i = max(segMagSumRatio_candLeft_i,segMagSumRatio_candRight_i);
           rawVal_ratio_i = RawVal_ratio(cp_cand_i);
           if ValleyMag_ad(cp_cand_i) <= 0.25 && segMagSumRatio_candMax_i < 0.45 && rawVal_ratio_i < 0.3
              CP_spikelet = [CP_spikelet;cp_cand_i];
           end
        end
      end
    end
    
    %% Density Adaptation
    DemsityAdaptaion = true; % DemsityAdaptaion = false;
    if DemsityAdaptaion && ~contains(Method,"kGiven") && ~contains(Method,"vEstimate") && ~ZeroFilter && isfield(Info,"SpikeDensity") && contains(Method,"-zf")
      contBlankRegions =  Info.SpikeDensity.ContBlankReigons;
      Blank = Info.SpikeDensity.Blank;
      NNlen = Thr_SpikeDenstyNNlength;
      for i = 1:length(CP_spikelet)
        cp_cand_i =  CP_spikelet(i); 
        valleyMag_ad_i = ValleyMag_ad(cp_cand_i);
        NNboundary_left = max(1,cp_cand_i-NNlen+1);
        NN_left = (NNboundary_left:cp_cand_i-1);
        NNboundary_right = min(length(Blank),center_principal+NNlen+1);
        NN_right = (center_principal+1:NNboundary_right);

        [IR,As_ir] = intersect_region(contBlankRegions,[NNboundary_left,NNboundary_right]); 
        if isempty(IR) && Blank(cp_cand_i) == 1
          % Continuous blank region
          Blank_after = Blank(cp_cand_i:end);
          BlankDiff_after = diff(Blank_after);
          endIdx_relative = find(BlankDiff_after == -1,1,"first") - 1;
          if ~isempty(endIdx_relative) 
            endIdx = cp_cand_i+endIdx_relative-1; 
          end
          Blank_before = Blank(1:cp_cand_i);
          Blank_before_flip = flipud(Blank_before);   % fliplr
          BlankDiff_before = diff(Blank_before_flip);
          startIdx_relative = find(BlankDiff_before == -1,1,"first") - 1;
          if ~isempty(startIdx_relative) 
            startIdx = cp_cand_i-startIdx_relative-1; 
          end
          if startIdx ~= cp_cand_i && endIdx ~= cp_cand_i && (endIdx-startIdx+1) > Thr_SpikeDenstyNNlength
            amp = min(valleyMag_ad_i*0.2,0.075);
            NCS_ad_norm = NCS_ad/(max(NCS_raw)-min(NCS_raw));
            NCS_ad_add = quadraticPeakArray(endIdx-startIdx+1, amp);
            NCS_ad_norm_densityAdjust_i = NCS_ad_norm(startIdx:endIdx)+NCS_ad_add';
            [minVal_i, minIdx_relative_i] = min(NCS_ad_norm_densityAdjust_i);
            cp_cand_new_i = startIdx+minIdx_relative_i-1;
            % figure(); plot(NCS_ad_norm_densityAdjust_i)
            CP_spikelet = setdiff(CP_spikelet,cp_cand_i);
            CP_spikelet = [CP_spikelet;cp_cand_new_i];
          end
        end
      end
    end

    % set ParamMethod
    CpInfo.CP_spikelet = CP_spikelet;
    CpInfo.CPindicator = CPindicator;
    CpInfo.CPindicator_names = CPindicator_names;
    CpInfo.CPindicatorGlobal = CPindicatorGlobal;
    CpInfo.CPindicatorGlobal_names = CPindicatorGlobal_names;
    CpInfo.SegmentRange = SuppRange;
    CpInfo.SegmentRange_names = SuppRange_names;
    CpInfo.MagInfo_ad = MagInfo_ad_sym; 
    CpInfo.MagInfo_raw = MagInfo_raw_sym;
    CpInfo.Param = Info.Param;
    if exist('Info_NCEC_cp','var')
      CpInfo.Info_NCEC_cp=Info_NCEC_cp;
    end

end

function y = quadraticPeakArray(N, M)
% quadraticPeakArray
%   Generate a length-N array with 0 at both ends
%   and value M at the midpoint (quadratic shape).
%
% Inputs:
%   N : length of array (N >= 2)
%   M : peak value
%
% Output:
%   y : 1-by-N row vector

    i = 1:N;
    c = (N + 1) / 2;

    y = M * (1 - ((i - c).^2) / ((c - 1)^2));
end

function  [IR,As_ir] = intersect_region(As,B)  
  IR = []; As_ir = [];
  for i = 1:size(As,1)
    I_i = intersect(As(i,:),B);
    if ~isempty(I_i)
      IR = [IR;I_i];  
      As_ir = [As_ir; As(i,:)];
    end
  end
end

function [I,tf] = intersect(A,B)
    % sort endpoints to be safe
    A = sort(A);
    B = sort(B);

     % compute closed-interval intersection
    left  = max(A(1), B(1));
    right = min(A(2), B(2));

    if left <= right
        I  = [left, right];
        tf = true;
    else
        I  = [];
        tf = false;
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

function [magNegValRatio_i,nCenter_i,magNegVal_i] = find_rawNeib_magNeg(center_i,magNeg,NCS,Thr_winLen)
      Neib_from_i = max(1,center_i-Thr_winLen);
      Neib_to_i = min(length(magNeg),center_i+Thr_winLen);
      NeibWinOfCenter = (Neib_from_i:Neib_to_i);
      [magNegVal_i,nCenter_rel_i] = min(magNeg(NeibWinOfCenter));
      nCenter_i = Neib_from_i + nCenter_rel_i - 1;
      magNegValRatio_i = abs(magNeg(nCenter_i))/(max(NCS)-min(NCS));
end

function [rawVal_i,nCenter_i] = find_rawNeib(center_i,NCS_raw,Thr_winLen)
      Neib_from_i = max(1,center_i-2*Thr_winLen);
      Neib_to_i = min(length(NCS_raw),center_i+2*Thr_winLen);
      NeibWinOfCenter = (Neib_from_i:Neib_to_i);
      [rawVal_i,nCenter_rel_i] = min(NCS_raw(NeibWinOfCenter));
      if isempty(nCenter_rel_i)
        nCenter_i = NaN;  
      else
        nCenter_i = Neib_from_i + nCenter_rel_i - 1;
        rawVal_i = NCS_raw(nCenter_i)/(max(NCS_raw)-min(NCS_raw));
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

function [magMean_diff,magMean_left,magMean_right] = magMeanDiffAbs(Mag,center,from,to,MaT_pos)
           Mag_left = Mag(from:center-1);
           Mag_right = Mag(center+1:to);
           magMean_left =  mean(Mag_left(Mag_left > MaT_pos));
           magMean_right = mean(Mag_right(Mag_right > MaT_pos));
           magMean_diff =  abs(magMean_right - magMean_left);
end

function nonMagRegion = find_nonMagRegion(center,MagIni,magMedPos,magMedNeg,left_i,right_i)
   nonMagRegion = [];
   if center == 6570
    fprintf('debug\n');
   end
   for f_right = center:right_i
     if MagIni(f_right) < magMedNeg ||  magMedPos < MagIni(f_right) 
        break;  
     end
   end
   for f_left = center:-1:left_i
     if MagIni(f_left) < magMedNeg ||  magMedPos < MagIni(f_left) 
        break;  
     end
   end
   if f_left ~= f_right
     nonMagRegion = [f_left,f_right];
   end
end

function [maxCener_magNeg_ad_sym,segMagSum_ad_principal,segMagSum_raw_principal,mag_ad2raw_sym_principal,mag_ad2ad_sym_principal] ...
    = calc_segMagSumPrincipal(MagInfo_ad_sym,MagInfo_raw_sym,Thr_principalMagNegRatio,Thr_principalMagNegSuppRatio)
  NCS_ad = MagInfo_ad_sym.data_org;
  NCS_raw = MagInfo_raw_sym.data_org;
  
  %{
  Mag_ad_sym = MagInfo_ad_sym.magnitude;
  Left_ad_sym = MagInfo_ad_sym.left;
  Right_ad_sym = MagInfo_ad_sym.right;
  MagNeg_ad_sym = Mag_ad_sym;
  MagNeg_ad_sym(Mag_ad_sym>0) = zeros(sum(Mag_ad_sym>0),1); 
  
  Mag_ad_sym_ini = MagInfo_ad_sym_ini.magnitude;
  Left_ad_sym_ini = MagInfo_ad_sym_ini.left;
  Right_ad_sym_ini = MagInfo_ad_sym.right;
  MagNeg_ad_sym_ini = Mag_ad_sym_ini;
  MagNeg_ad_sym_ini(Mag_ad_sym_ini>0) = zeros(sum(Mag_ad_sym_ini>0),1);
  %}

  %% raw
  segMagSum_raw_principal = segMagSumPrincipal(MagInfo_raw_sym,Thr_principalMagNegRatio,Thr_principalMagNegSuppRatio);
  segMagSum_ad_principal = segMagSumPrincipal(MagInfo_ad_sym,Thr_principalMagNegRatio,Thr_principalMagNegSuppRatio);

  %% mag_ad2raw, mag_ad2ad
  Mag_ad_sym = MagInfo_ad_sym.magnitude;
  MagNeg_ad_sym = Mag_ad_sym;
  MagNeg_ad_sym(Mag_ad_sym>0) = zeros(sum(Mag_ad_sym>0),1);
  [maxVal_magNeg_ad_sym, maxCener_magNeg_ad_sym] = max(abs(MagNeg_ad_sym));
  mag_ad2raw_sym_principal = abs(MagInfo_ad_sym.magnitude(maxCener_magNeg_ad_sym))/(max(NCS_raw) - min(NCS_raw));
  mag_ad2ad_sym_principal  = abs(MagInfo_ad_sym.magnitude(maxCener_magNeg_ad_sym))/(max(NCS_ad) - min(NCS_ad));

  %{
  mag_ad2raw_sym_principal = abs(MagInfo_ad_sym.magnitude(center_principal))/(max(NCS_raw) - min(NCS_raw));
  mag_ad2ad_sym_principal  = abs(MagInfo_ad_sym.magnitude(center_principal))/(max(NCS_ad) - min(NCS_ad));
  %}
end

function segMagSumSqrt = calc_segMagSumSqrtOfInterval(Mag,Interval)
  left_terminal = Interval(1);
  right_terminal = Interval(2);

  RangeAll = (1:length(Mag))';
  Range = RangeAll(left_terminal < RangeAll & RangeAll < right_terminal & Mag < 0);    
  segMagSumSqrt = sqrt(sum(abs(Mag(Range).^2))); 
end

function segMagSum_raw_principal = segMagSumPrincipal(MagInfo_raw_os,Thr_principalMagNegRatio,Thr_principalMagNegSuppRatio)
  D =MagInfo_raw_os.data_org; 
  Mag_raw_os =  MagInfo_raw_os.magnitude;
  Left_raw_os = MagInfo_raw_os.left;
  Right_raw_os = MagInfo_raw_os.right;
  MagNeg_raw_os = Mag_raw_os;
  MagNeg_raw_os(Mag_raw_os>0) = zeros(sum(Mag_raw_os>0),1); 

  ValAmp = max(D) - min(D);

  [MaxVal, center_principal] = max(abs(MagNeg_raw_os));
  if MaxVal/ValAmp < Thr_principalMagNegRatio   % Check if any MagNeg exceeds the threshold
    left_terminal = Left_raw_os(center_principal);
    right_terminal = Right_raw_os(center_principal);
  else
    CPcand = find(abs(MagNeg_raw_os) > MaxVal*Thr_principalMagNegSuppRatio);
    if length(CPcand) >= 2
      posInCpCand_rel = find(CPcand == center_principal);
      if posInCpCand_rel == 1
        left_terminal = Left_raw_os(center_principal);  
      else
        left_center = CPcand(posInCpCand_rel-1);
        [left_terminal_val,left_terminal_posRel] = max(D(left_center:center_principal));
        left_terminal = left_center + left_terminal_posRel -1 ;
      end
    
      if posInCpCand_rel == length(CPcand)
        right_terminal = Right_raw_os(center_principal);
      else
        right_center = CPcand(posInCpCand_rel+1);
        [right_terminal_val,right_terminal_posRel] = max(D(center_principal:right_center));
        right_terminal = center_principal + right_terminal_posRel -1 ;
      end
    else
      left_terminal = Left_raw_os(center_principal);
      right_terminal = Right_raw_os(center_principal);
    end
  end

  globalNegMag = MaxVal;
  RangeAll = (1:length(Mag_raw_os))';
  Range = RangeAll(left_terminal < RangeAll & RangeAll < right_terminal & Mag_raw_os < 0 & left_terminal <= Left_raw_os & Right_raw_os <= right_terminal & RangeAll ~= center_principal);    
  segMagSum_raw_principal = sqrt(sum((abs(Mag_raw_os(Range))/abs(globalNegMag)).^2)); 

end

function [SuppInterval_basis,SuppInterval_basis_names] = intervalInducedByCPcand(CPcand_basis,Mag_ad_sym)
  CPcand_basis_appearanceOrder = sort(CPcand_basis,'ascend');
  SuppInterval_basis_names = ["from","to","length","segMagSumSqrt","left_mag","right_mag","segMagRatioByMax"];
  if ~isempty(CPcand_basis_appearanceOrder)
    SuppInterval_basis = zeros(length(CPcand_basis_appearanceOrder)+1,length(SuppInterval_basis_names));   
    for i = 1:length(CPcand_basis_appearanceOrder)+1
      if i == 1
        from_i = 1;
        to_i = CPcand_basis_appearanceOrder(i); 
      elseif i == length(CPcand_basis_appearanceOrder)+1
        from_i = CPcand_basis_appearanceOrder(i-1); 
        to_i = length(Mag_ad_sym);
      else
        from_i = CPcand_basis_appearanceOrder(i-1);    
        to_i = CPcand_basis_appearanceOrder(i); 
      end
      leftMag = Mag_ad_sym(from_i);
      rightMag  = Mag_ad_sym(to_i); 
      maxMag = max(abs(leftMag),abs(rightMag));
      segMagSumSqrtOfInterval_i = calc_segMagSumSqrtOfInterval(Mag_ad_sym,[from_i,to_i]);
      segMagRatioByMax = segMagSumSqrtOfInterval_i/maxMag;
      SuppInterval_basis(i,:) = [from_i,to_i,to_i-from_i+1,segMagSumSqrtOfInterval_i,leftMag,rightMag,segMagRatioByMax];
    end
  else
    from_i = 1;
    to_i = length(Mag_ad_sym);
    leftMag = NaN;
    rightMag  = NaN; 
    maxMag = NaN;
    segMagSumSqrtOfInterval_i = NaN;
    segMagRatioByMax = NaN;
    SuppInterval_basis =  [from_i,to_i,to_i-from_i+1,segMagSumSqrtOfInterval_i,leftMag,rightMag,segMagRatioByMax];  
  end
end