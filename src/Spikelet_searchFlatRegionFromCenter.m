function [from,to] = Spikelet_searchFlatRegionFromCenter(D,center,MagThr, UpperLimit)

  %% 
  FuncName = ' Spikelet_searchFlatRegion'; 
  if ~exist('UpperLimit','var')
    UpperLimit = length(D);
  end

  from = search_left(center, D, MagThr, UpperLimit);    
  to = search_right(center, D, MagThr, UpperLimit);    

end

function from = search_right(pos_i,D,MagThr, UpperLimit)
  MagThr_half = MagThr;
  from = pos_i;
  for i = pos_i:length(D)
      if abs(D(i) - D(pos_i)) <= MagThr_half
        from = from + 1;
        if from >= UpperLimit
          break;
        end
      else
        break;  
      end
  end
end

function to = search_left(pos_i,D,MagThr, UpperLimit)
  MagThr_half = MagThr;
  to = pos_i;
  for i = pos_i:-1:1
      if abs(D(i) - D(pos_i)) <= MagThr_half
        to = to - 1;
        if to >= UpperLimit ...
           && abs(D(i) - mean(D(i:pos_i))) <= MagThr_half 
          break;
        end
      else
        break;  
      end
  end
  if to < 1
    to = 1;  
  end
end