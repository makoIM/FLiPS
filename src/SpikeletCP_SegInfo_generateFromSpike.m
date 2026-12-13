function SegInfo = SpikeletCP_SegInfo_generateFromSpike(MagInfo,SpikeId)
  SegDB_names = ["id","type","from","to","length","center","magnitude","fluctuation","component_1","component_2"];
  SegDB = NaN(length(SpikeId), length(SegDB_names));
  D = MagInfo.data_org;
  for i = 1:length(SpikeId)
    spikeId_i = SpikeId(i);
    % if spikeId_i == 29342; fprintf('debug\n'); end
    mag_i = MagInfo.magnitude(spikeId_i);
    from_i = MagInfo.left(spikeId_i);
    to_i = MagInfo.right(spikeId_i);
    % if from_i == 5864; DEBUG = 0; end
    fluctuation_i = max(D(from_i:to_i)) - min(D(from_i:to_i)); 
    length_i = to_i- from_i + 1;
    segDB_i = [spikeId_i,2*sign(mag_i),from_i,to_i,length_i,spikeId_i,mag_i,fluctuation_i];
    SegDB(i,1:length(segDB_i)) = segDB_i;
  end 
  
  SegInfo = struct;
  SegInfo.data_org = MagInfo.data_org;
  SegInfo.MagInfo = MagInfo;
  SegInfo.SegDB_org = SegDB;
  SegInfo.SegDB = SegDB;
  SegInfo.SegDB_names = SegDB_names;
  SegInfo.last_id = max([SegDB(:,SegDB_names=='id');length(MagInfo.data_org)]);
end