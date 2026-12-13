function [SegInfo_new,SegInfo_add]= Spikelet_SegInfo_adjustSpikeDensity_MultiLevel(SegInfo,MagInfo,Param)
  Thr_MultiLevelMagRatio = 1; Thr_MultiLevelMagRatio = 0.1;

  SegDB = SegInfo.SegDB;
  SegDB_names = SegInfo.SegDB_names;
  Thr_BlanckScalingFactor = Param.NNradius; 
  SegStatistics = Param.SegStatistics;

  % 1. find blank region with sparce spike density
  [ContBlankReigons,Density,Density_timeAvg,FlatRegions] ...
              = SpikeletCP_selcectFlatRegionsForInsufficientSpikeSampling(SegDB,SegDB_names,SegStatistics,MagInfo,Thr_BlanckScalingFactor);
  if isempty(ContBlankReigons)
    SegInfo_new = SegInfo;
    SegInfo_add = []; 
    return;
  end
  % 2. the second spike decomposition
  Mag = SegDB(:,SegDB_names=="magnitude");
  mag_posMin = min(Mag(Mag >0));
  mag_negMax = max(Mag(Mag <0));
  MagBands = [Thr_MultiLevelMagRatio*mag_posMin,mag_posMin; mag_negMax,Thr_MultiLevelMagRatio*mag_negMax];
  SegInfo_add = Spikelet_MagInfo_spikeFilteringByMagnitudeClustering(MagInfo,ContBlankReigons,MagBands);

  % 3. merge SegInfo
  SegInfo_new = merge_SegInfo(SegInfo,SegInfo_add);

end

function SegInfo = merge_SegInfo(SegInfo_1,SegInfo_2)
  SegInfo = SegInfo_1;
  SegDB_names = SegInfo_1.SegDB_names;
  SegDB_1 = SegInfo_1.SegDB;
  SegDB_2 = SegInfo_2.SegDB;
  commonIds = intersect(SegDB_1(:, SegDB_names=="id"),SegDB_2(:, SegDB_names=="id"));
  rowsToRemove = ismember(SegDB_2(:, SegDB_names=="id"), commonIds);
  SegDB_2 = SegDB_2(~rowsToRemove, :); 
  SegInfo.SegDB = [SegInfo.SegDB; SegDB_2];
end

function SegInfo_add = Spikelet_MagInfo_spikeFilteringByMagnitudeClustering(MagInfo,TimeRegions,MagBand)
   %% RegionIndex
   D = MagInfo.data_org;
   RegionIndex = zeros(length(D),1);
   for i = 1:size(TimeRegions,1)
     from_i = TimeRegions(i,1);
     to_i = TimeRegions(i,2);
     len_i = to_i -from_i + 1;
     RegionIndex(from_i:to_i)  = ones(len_i,1);
   end
   if sum(RegionIndex) == 0
     SegInfo = [];
     return;
   end

   %% extract spikes
   Mag = MagInfo.magnitude;
   MagBandStr = 'Mag~=0';
   for i = 1:size(MagBand,1)      
      if i == 1
        MagBandStr_i = [' & (( Mag> ',num2str(MagBand(i,1)),' & Mag < ',num2str(MagBand(i,2)),')'];  
      elseif i == size(MagBand,1)
        MagBandStr_i = [' | ( Mag> ',num2str(MagBand(i,1)),' & Mag < ',num2str(MagBand(i,2)),'))'];  
      else
        MagBandStr_i = ['| ( Mag> ',num2str(MagBand(i,1)),' & Mag < ',num2str(MagBand(i,2)),')'];     
      end
      MagBandStr = [MagBandStr,MagBandStr_i];
   end
   Query_result_1 = (eval(MagBandStr));
   Query_result = Query_result_1.*RegionIndex;  
   SpikeId_all = find(Query_result==1);
   Mag_all = Mag(SpikeId_all);  % CM = [SpikeId_all,Mag_all];
   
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
   
   %% generate SegInfo
   SegInfo_add = SpikeletCP_SegInfo_generateFromSpike(MagInfo,SpikeId_filtered); 

end