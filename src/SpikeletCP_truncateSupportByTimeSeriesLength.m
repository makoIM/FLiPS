function SegInfo = SpikeletCP_truncateSupportByTimeSeriesLength(SegInfo,TruncateRatioToTSlength)
        SegDB = SegInfo.SegDB;
        SegDB_names = SegInfo.SegDB_names;
        D = SegInfo.data_org;
        ThrTruncateLength = round(length(D)*TruncateRatioToTSlength);

        for s = 1:size(SegDB,1)
          if SegDB(s,SegDB_names=="length") > ThrTruncateLength 
            sing_s = sign(SegDB(s,SegDB_names=="type"));
            center_s = SegDB(s,SegDB_names=="center");
            from_s_org = SegDB(s,SegDB_names=="from");
            to_s_org = SegDB(s,SegDB_names=="to");
            len_s_org = SegDB(s,SegDB_names=="length");
                     
              [from_s,to_s,magnitude_s,fluctuation_s] = find_maximumSupp(D,center_s,sing_s,ThrTruncateLength,from_s_org,to_s_org);
            
              SegDB(s,SegDB_names=="from") = from_s;
              SegDB(s,SegDB_names=="to") = to_s;
              SegDB(s,SegDB_names=="length") = to_s - from_s + 1;
              SegDB(s,SegDB_names=="magnitude") = magnitude_s;
              SegDB(s,SegDB_names=="fluctuation") = fluctuation_s;
          end
        end
        SegInfo.SegDB = SegDB;
end

function  [from_s,to_s,magnitude_s,fluctuation_s] = find_maximumSupp(D,center,Sign,suppLenCond,from_org,to_org)
  from_s = center;
  to_s = center;

  if center == 2507
    fprintf("debug\n"); 
  end

  count = 1;
  while count < suppLenCond
    count = count + 1;
    if from_s - 1 <= 0 && to_s + 1 <= length(D)
        to_s = to_s + 1;  
    elseif to_s + 1 > length(D) && from_s - 1 >= 1
       from_s = from_s -1;
    elseif from_s - 1 <= 0 && to_s + 1 > length(D)  
       break;
    elseif D(from_s) == D(center) && D(to_s) ~= D(center)
       from_s = from_s - 1;
    elseif D(to_s) == D(center) && D(from_s) ~= D(center)
       to_s = to_s + 1; 
    elseif Sign*D(from_s-1) > Sign*D(to_s+1)
      from_s = from_s -1;
    else
      to_s = to_s + 1;  
    end
  end
  from_s1 = from_s;  to_s1 = to_s; % for debug
  % to_s - from_s + 1
  % leftmost maximum
  [magAbs_left, from_s_ref] = max(Sign*(D(center)-D(from_s:center)));
  from_s_ref = find(Sign*(D(center)-D(from_s:center)) == magAbs_left,1,"last");
  from_s = from_s + from_s_ref -1;

  % rightmost maximum
  [magAbs_right,to_s_ref] = max(Sign*(D(center)-D(center:to_s)));
  to_s = center + to_s_ref - 1;

  if magAbs_left > magAbs_right
    ref = find( Sign*(D(center) - D(from_s:center)) > magAbs_right,1,"last");
    if ~isempty(ref)
      from_s = from_s + ref - 1; 
    end
  else
     ref = find( Sign*(D(center) - D(center:to_s)) > magAbs_left,1,"first");
    if ~isempty(ref)
      to_s = center + ref - 1; 
    end     
  end

  magnitude_s = Sign*min(abs(D(center) - D(from_s)), abs(D(center) - D(to_s)));
  fluctuation_s = max(D(from_s:to_s)) - min(D(from_s:to_s)); 

  DEBUG = true; DEBUG = false;
  if DEBUG
    PlotRange = (from_org:to_org);
    fig_id = figure();
      plot(PlotRange,D(PlotRange));  xlim([max(from_org-10,1), min(to_org+10,length(D))]);
      hold on;
      xline(center,'k--');
      xline(from_s,'r--'); xline(to_s,'r--');
      title(['suppLenCond =', num2str(suppLenCond),' len=',num2str(to_s-from_s+1)]);
  end
end