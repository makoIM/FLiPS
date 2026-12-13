function [SegInfo,ExpanedId] = SpikeletCP_SegInfo_expandSegmentsOfSuppLenThree(SegInfo,Param)
  % argument
  MmedianSupp = Param.SuppCut_Mmedian;   
  MagInfo = SegInfo.MagInfo;  D = SegInfo.data_org;
  SegDB = SegInfo.SegDB;  SegDB_org = SegDB;
  Names = SegInfo.SegDB_names;

  Order_pos = find(SegDB(:,Names=="length") == 3 & SegDB(:,Names=="type") == 2);
  Order_neg = find(SegDB(:,Names=="length") == 3 & SegDB(:,Names=="type") == -2);
  Order = [Order_pos;Order_neg];  ExpanedId = NaN(length(Order),1);
  for i = 1:length(Order)
    ord_i = Order(i);  
    id_i = SegDB(ord_i,Names=="id");
    from_i = SegDB(ord_i,Names=="from");
    to_i = SegDB(ord_i,Names=="to");
    % if from_i == 1941 || to_i == 1943;  fprintf('debug\n');end
    SegDB(ord_i,Names=="from") = max(1,from_i-1);
    SegDB(ord_i,Names=="to") = min(length(D),to_i+1);
    ExpanedId(i) = id_i;
  end

  % output
  SegInfo.SegDB = SegDB;
  SegInfo.last_id = max(length(D),max(SegDB(:,Names=="id")));

end