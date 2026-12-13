function [ContBlankReigons,Density,Density_timeAvg,FlatRegions,Supp,Supp_timeAvg,Info_density] = SpikeletCP_selcectFlatRegionsForInsufficientSpikeSampling(SegDB,SegDB_names,SegStatistics,MagInfo,Thr_BlanckScalingFactor)
  
  if ~exist('Thr_BlanckScalingFactor','var')
    Thr_BlanckScalingFactor = 3;
  end

  MaT_median_neg = SegStatistics.negative2.MaT_median;
  MaT_median_pos = SegStatistics.positive2.MaT_median;
  Supp_median_neg = SegStatistics.negative2.Supp_median;
  Supp_median_pos = SegStatistics.positive2.Supp_median;
  Supp_median = round((Supp_median_pos+Supp_median_neg)/2);

  D = MagInfo.data_org;
  Mag = MagInfo.magnitude;

  %% Density
  [Density, Supp] = SpikeletCP_SegDB_spikeDensity(SegDB,SegDB_names,D);
  Density_timeAvg = movmean(Density, Supp_median);
  % Supp_timeAvg = meanNonZero(Supp, Supp_median);
  Supp_timeAvg = meanNonZeroExcludeMax(Supp, Supp_median);

  %% Statistics for finding Continuous blank region
  MedianDensity_positive = 1/Supp_median_pos;
  MedianDensity_negative = 1/Supp_median_neg;
  MedianDensity = MedianDensity_positive+MedianDensity_negative;

  indexBlank = Density < MedianDensity;
  Blank = zeros(length(D),1);
  Blank(indexBlank) = ones(sum(indexBlank),1);

  %% Continuous blank region
  d = diff([0; Blank; 0]);    % Add 0 at both ends and take the difference
  startIdx = find(d == 1);       % Starting indices of continuous 1 segments
  endIdx   = find(d == -1) - 1;  % Ending indices of continuous 1 segments
  
  % Length of each continuous 1 segment
  len = endIdx - startIdx + 1;

  % Extract only segments with length >= Supp_median
  valid = len >= Supp_median*Thr_BlanckScalingFactor;
  startIdx = startIdx(valid);
  endIdx   = endIdx(valid);

  ContBlankReigons = [startIdx(:), endIdx(:)];

  % extract Flat regions
  FlatRegions = [];
  for i = 1:size(ContBlankReigons,1)
    CBregion_from_i = ContBlankReigons(i,1);
    CBregion_to_i = ContBlankReigons(i,2);
    CBregion_len_i = CBregion_to_i - CBregion_from_i + 1;
    num_i = floor(CBregion_len_i/Supp_median);
    rem_i = CBregion_len_i - num_i*Supp_median;
    start_i = CBregion_from_i + floor(rem_i/2) - 1;
    for j = 1:num_i
      from_ij = start_i+(j-1)*Supp_median;
      to_ij = from_ij + Supp_median -1;
      FlatRegions = [FlatRegions; from_ij, to_ij];
    end
  end

  Info_density = struct;
  Info_density.ContBlankReigons = ContBlankReigons;
  Info_density.FlatRegions = FlatRegions;
  Info_density.Blank = Blank;
  Info_density.Density = Density;
  Info_density.Supp = Supp;
  Info_density.Density_timeAvg = Density_timeAvg;
  Info_density.Supp_timeAvg = Supp_timeAvg; 
  Info_density.Supp_median = Supp_median;
  Info_density.Supp_median_neg = Supp_median_neg;
  Info_density.Supp_median_pos = Supp_median_pos;
end

function m = meanNonZeroExcludeMax(A, W)
% meanNonZeroExcludeMax  
% Compute the sliding-window mean of non-zero values,
% excluding the maximum value in each window.
%
% A : input array
% W : window size
% m : output array

    n = length(A);
    m = NaN(n,1);          % Output array (NaN for boundary positions)

    halfW = floor(W/2);

    for i = 1:n

        % Window range with boundary handling
        s = max(1, i - halfW);
        e = min(n, i + halfW);

        win = A(s:e);           % Window values
        nz  = win(win ~= 0);    % Extract non-zero values only

        if isempty(nz)
            m(i) = 0;           % No non-zero values in the window
            continue;
        end

        % --- Remove one maximum value ---
        [~, idxMax] = max(nz);
        nz(idxMax) = [];        % Remove only one instance of the maximum

        if isempty(nz)
            m(i) = 0;           % No values left after removing the max
        else
            m(i) = mean(nz);    % Mean of remaining values
        end
    end
end

function m = meanNonZero(A, W)
% meanNonZero  Sliding window mean of non-zero values
% A: input array
% W: window size (integer)
% m: output array (column vector)

    n = length(A);
    m = NaN(n,1);             

    for i = 1:n
        s = max(1, i - floor(W/2));
        e = min(n, i + floor(W/2));

        win = A(s:e);         
        nz  = win(win ~= 0); 

        if ~isempty(nz)
            m(i) = mean(nz);
        else
            m(i) = 0;        
        end
    end
end