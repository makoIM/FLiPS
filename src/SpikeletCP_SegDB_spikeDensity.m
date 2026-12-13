function [Density,SuppLen] = SpikeletCP_SegDB_spikeDensity(SegDB,SegDB_names,D)
  Density = zeros(length(D),1);
  SuppLen = zeros(length(D),1);
  for i = 1:size(SegDB,1)
    from_i = SegDB(i,SegDB_names=="from");
    to_i = SegDB(i,SegDB_names=="to");
    len_i = to_i - from_i + 1;
    center_i = SegDB(i,SegDB_names=="center");
    range_i = (from_i:to_i);
    length_i = to_i - from_i + 1;
    Density(range_i) = Density(range_i) + (1/length_i)*ones(length_i,1); 
    SuppLen(center_i) = len_i;
  end
end