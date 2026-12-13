function weight_i = Spikelet_SegDB_spikeDensityWeight(from_i,to_i,SegDB,SegDB_names,Dlen,BaseTimeScale,ScaleMultiplier)
  FuncName = 'Spikelet_SegDB_spikeDensityWeight';
  % Global constant
  MeanSpikeDensity = size(SegDB,1)/Dlen;

  % Spikes
  From = SegDB(:,SegDB_names=="from");
  To = SegDB(:,SegDB_names=="to");

  % target spike
  Range_i = [max(1,from_i-BaseTimeScale*ScaleMultiplier), min(Dlen,to_i+BaseTimeScale*ScaleMultiplier)];
  RangeLen_i = Range_i(2) - Range_i(1) + 1;

  % calculate the number of spikes in Range_i
  Included = Range_i(1) <= From & To <= Range_i(2);
  OverlapLeft = find(From < Range_i(1) & Range_i(1) <= To & To <= Range_i(2));
  OverlapRight = find(Range_i(1) <= From & From <= Range_i(2) & Range_i(2) < To );
  Including = find(From < Range_i(1) & Range_i(2) < To);

  % included_num
  Included_Num = sum(Included);
  
  % overlaLeft_num
  OverlapLeft_Num = 0;
  for j = 1:length(OverlapLeft)
    pos_j = OverlapLeft(j);  

    from_j = From(pos_j);
    to_j = To(pos_j);
    spikeLen_j = to_j - from_j + 1;
    overlapLen_j = to_j - Range_i(1) + 1;
    OverlapLeft_Num = OverlapLeft_Num + overlapLen_j/spikeLen_j;
  end

  % overlaRright_num
  OverlapRight_Num = 0;
  for j = 1:length(OverlapRight)
    pos_j = OverlapRight(j);  

    from_j = From(pos_j);
    to_j = To(pos_j);
    spikeLen_j = to_j - from_j + 1;
    overlapLen_j = Range_i(2) - from_j + 1;
    OverlapRight_Num = OverlapRight_Num + overlapLen_j/spikeLen_j;
  end

  % including_num
  Including_Num = 0;
  for j = 1:length(Including)
    pos_j = Including(j);  

    from_j = From(pos_j);
    to_j = To(pos_j);
    spikeLen_j = to_j - from_j + 1;
    overlapLen_j = RangeLen_i;
    Including_Num =  Including_Num + overlapLen_j/spikeLen_j;
  end

  % 
  SpikeNum = Included_Num + OverlapLeft_Num + OverlapRight_Num + Including_Num;
  SpikeDensity_i = SpikeNum/RangeLen_i;
  weight_i = MeanSpikeDensity/SpikeDensity_i;

  % duplicate check
  OverlapAll_bag = [find(Included);OverlapLeft;OverlapRight;Including];
  if length(unique(OverlapAll_bag)) ~= length(OverlapAll_bag)
    fprintf('[%s] Duplicated SegDB position at %d\n',FuncName,i);
  end
end