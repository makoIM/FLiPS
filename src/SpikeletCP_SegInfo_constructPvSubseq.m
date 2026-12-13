function SegInfo = SpikeletCP_SegInfo_constructPvSubseq(SegInfo,PVnum,ParamCS)
  FuncName = 'SpikeletCP_SegInfo_constructPvSubseq';

  if rem(PVnum,2) == 1
    fprintf('[%s] PVnum(%d) must be even number\n',FuncName,PVnum);  
    return;
  end

  repNum = abs(PVnum/2) - 1;
  pVsign = sign(PVnum);
  for i = 1:repNum
    basePvNum_i = i*pVsign*2;  
    SegInfo = connectSeg(SegInfo,basePvNum_i,ParamCS);
  end
end

function Bool = existInSegDB(from,to,SegDB,Names)
   Index = SegDB(:,Names=="from") == from & SegDB(:,Names=="to") == to;
   if sum(Index) >= 1
     Bool = true;
   else
     Bool = false;
   end
end

function  SegInfo = connectSeg(SegInfo_org,basePvNum,ParamCS)
  DUPLICATE = true; DUPLICATE = false; 
  % initialize output
  SegInfo = SegInfo_org; 
  
  % argument
  MagInfo = SegInfo_org.MagInfo;
  D = MagInfo.data_org;
  last_id = SegInfo_org.last_id;
  SegDB = SegInfo_org.SegDB;
  Names = SegInfo_org.SegDB_names;

  %% head segment
  Index = (SegDB(:,Names=="type") == basePvNum);
  SegDB_head = SegDB(Index,:);
  SpikeIdList = SegDB_head(:,Names=="id"); 
  ToList = SegDB_head(:,Names=="to"); 

  % "id"	"type"	"from"	"to"	"length"	"center"	"magnitude"	"fluctuation"	"component_1"	"component_2"
  %% main loop
  for i = 1:length(ToList)
    %% Front segment  
    component_1 = SpikeIdList(i);
    index_i = SegDB(:,Names=="id") == component_1;
    SegDB_i = SegDB(index_i,:);
    from_i = SegDB_i(Names=="from");
    center_i = SegDB_i(Names=="center");
    magOrg_i = MagInfo.magnitude(center_i);

    %% adjacent segments
    end_i = ToList(i);
    Index_i = (SegDB(:,Names=="type") == sign(basePvNum)*2 & SegDB(:,Names=="from") == end_i);
    AdjacentSeg_i = SegDB(Index_i,:);
    for j = 1:size(AdjacentSeg_i,1)
      to_ij = AdjacentSeg_i(j,Names=="to");
      length_ij = to_ij - from_i + 1;
      
        component_2 = AdjacentSeg_i(j,Names=="id");
        center_ij_org = AdjacentSeg_i(j,Names=="center");
        magOrg_ij = MagInfo.magnitude(center_ij_org);
        if abs(magOrg_ij) > abs(magOrg_i)
          center_ij = center_ij_org;
        else
          center_ij = center_i;  
        end
        magnitude_ij = sign(basePvNum)*max(abs(magOrg_i),abs(magOrg_ij));
        fluctuation_ij = max(D(from_i:to_ij)) - min(D(from_i:to_ij));

        last_id = last_id + 1;
        type_ij = basePvNum + sign(basePvNum)*2;
        Bool = existInSegDB(from_i,to_ij,SegDB,Names);
        if DUPLICATE || ~Bool
          SegDB = [SegDB;...
                   last_id,type_ij...
                  ,from_i,to_ij,length_ij,center_ij...
                  ,magnitude_ij,fluctuation_ij...
                  ,component_1,component_2];
        end
    end
  end

  % 
  SegInfo.SegDB = SegDB;
  SegInfo.last_id = last_id;
end

function  [SpikeIdList_i, ToList_i] = find_headSegment(SegInfo,basePvNum_i)
   %% Input argument
   SegDB = SegInfo.SegDB;
   Names =  SegInfo.SegDB_names;

   Index = (SegDB(:,Name=="type") == basePvNum_i);
   SegDB_head = SegDB(Index,:);
   SpikeIdList_i = SegDB_head(:,Names=="id"); 
   ToList_i = SegDB_head(:,Names=="to"); 

   NextLeg_Cell =  cell(size(SegDB,1),1); 
   for i = 1:size(SegDb,1)
      if rem(i,1000) == 0;  fprintf('%d ', i);end
      if rem(i,10^6) == 0;  fprintf('\n');end

      segId_i = i; 
      to_i = SegDB(segId_i,Names=="to");
      next_seg_id = find(SegDB(:,Names=="from") == to_i);
      if ~isempty(next_seg_id)
        NextLeg_Cell{i} = next_seg_id;
      end
   end
   fprintf('\n');
end

% ParamCS: param cosecutive spike
function  SegInfo = extract_ConsecutiveSpikes(NextLeg_Cell , SegInfo_org, ParamCS)
   SegInfo = SegInfo_org;
   %% input argument
   SegDB_org = SegInfo_org.SegDB;
   Names = SegInfo_org.SegDB_names;
   D = SegInfo_org.data_org;

   Pattern = ParamCS.Pattern;
   Start_spikeId = find(SegDB_org(:, Names == "type") == sign(Pattern));

   %% leg sequence
   SegDB = [];
   for i = 1:length(Start_spikeId)
      legIdList_i = Start_spikeId(i);
      Length = abs(Pattern) - 1;
      LegSeq_i = search_consecutiveSpikes(legIdList_i, NextLeg_Cell,Length);
      SegDB   = [SegDB; LegSeq_i];
   end

   if isfield(ParamCS,'MotifSuppRange')
      Min = ParamCS.MotifSuppRange(1);Max = ParamCS.MotifSuppRange(2);
      MotifLength = SegDB(SegDB(:,end), Names == "to") - SegDB(SegDB(:,1), Names == "from") + 1;
      Index = Min <= MotifLength & MotifLength <= Max;
      SegDB = SegDB(Index,:);
   end

   SegInfo.SegDB = [SegDB_org;SegDB];
 
end

function   LegSeq = search_consecutiveSpikes(LegSeqPre, NextLeg_Cell,Length)
   if Length == 0 
     LegSeq = LegSeqPre;
   else
     LegSeq_cur = [];
     for i =1:size(LegSeqPre,1)
       LegSeq_i = search_consecutiveSpikes_onseq(LegSeqPre(i,:), NextLeg_Cell,Length);
       LegSeq_cur = [LegSeq_cur; LegSeq_i];
     end
     LegSeq = search_consecutiveLegs(LegSeq_cur, NextLeg_Cell,Length-1);
   end
end

function LegSeq = search_consecutiveSpikes_onseq(LegSeqPre, NextLeg_Cell,Length)
   if Length == 0 
     LegSeq = LegSeqPre;
   else
   
     % get next
     legId_last = LegSeqPre(end);
     NestLegId_list = NextLeg_Cell{legId_last};

     % append LegSeqPre and NestLegId_list
     if isempty(NestLegId_list)
       LegSeq  = [];  
     else
       LegSeq = [];
       for i = 1:length(NestLegId_list)
          nextLegId_i = NestLegId_list(i);
          LegSeq_i = [LegSeqPre, repmat(nextLegId_i , size(LegSeqPre,1),1)];
          LegSeq = [LegSeq; LegSeq_i];
       end
     end
   end   
end