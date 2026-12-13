% segment-consistent interval
function [NCS_un1_i,Penalty_1_i] = SpikeletCP_S2S_calcuateScScoreAndPenalty_byDpWieght(DP_pe,from_i,to_i,type_i,center_i,fromNN_i,toNN_i,centerNN_i,from_radius_i,to_radius,radiusLenOnside,SegDB_pe,SegDB_names,MagInfo,Param)
  
  % distance profile trend
  DP_i = DP_spike2trend(DP_pe,from_i,to_i,SegDB_pe,SegDB_names,MagInfo);
  [NCS_un1_i,Penalty_1_i] = SpikeletCP_Trend_calcuateScScoreAndPenalty_byDpWeight(DP_i,from_i,to_i,type_i,center_i,fromNN_i,toNN_i,centerNN_i,from_radius_i,to_radius,radiusLenOnside,SegDB_pe,SegDB_names,MagInfo,Param);
end

function DP_trend = DP_spike2trend(DP_pe,from_i,to_i,SegDB_pe,SegDB_names,MagInfo)
  D = MagInfo.data_org;
  DP_trend = inf(length(D),1);
  for j = 1:length(DP_pe)
    from_j = SegDB_pe(j,SegDB_names=="from");
    to_j = SegDB_pe(j,SegDB_names=="to");
    DP_pe_j = DP_pe(j);
    DP_trend(from_j:to_j) = min(DP_trend(from_j:to_j), DP_pe_j);
  end
  DP_trend = fillInfWithNearest(DP_trend);

  DP_trend(from_i:to_i) = NaN(to_i-from_i+1,1);
end

function x_filled = fillInfWithNearest(x)
% Replace Inf entries with the nearest non-Inf neighbor value

x = x(:);                     % ensure column vector
n = length(x);

% Initialize distances and values
left_val  = nan(n,1);
right_val = nan(n,1);
left_dist = inf(n,1);
right_dist = inf(n,1);

% Scan from left to right
last_val = nan;
last_pos = -inf;
for i = 1:n
    if isinf(x(i))
        left_val(i)  = last_val;
        left_dist(i) = i - last_pos;
    else
        last_val = x(i);
        last_pos = i;
        left_val(i)  = x(i);
        left_dist(i) = 0;
    end
end

% Scan from right to left
last_val = nan;
last_pos = inf;
for i = n:-1:1
    if isinf(x(i))
        right_val(i)  = last_val;
        right_dist(i) = last_pos - i;
    else
        last_val = x(i);
        last_pos = i;
        right_val(i)  = x(i);
        right_dist(i) = 0;
    end
end

% Build output
x_filled = x;
for i = 1:n
    if isinf(x(i))
        % choose nearest side
        if left_dist(i) <= right_dist(i)
            x_filled(i) = left_val(i);
        else
            x_filled(i) = right_val(i);
        end
    end
end
end