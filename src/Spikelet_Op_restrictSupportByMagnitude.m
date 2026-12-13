function MagInfo = Spikelet_Op_restrictSupportByMagnitude(MagInfo) 
  PLOT_1 = false;
  PLOT_2 = false;

  FuncName = 'Spikelet_Op_restrictSupportByMagnitude';  % Magnitude Time
  OpName = 'restrictSupportByMagnitude';
  %% parameters
  ParamSRM = MagInfo.param.operation.(OpName);
  THR_mag = ParamSRM.magnitude; 
  
  %% Input and ouput
  D = MagInfo.data; 
  Mag_org = MagInfo.magnitude;
  Left_org = MagInfo.left;
  Right_org = MagInfo.right;

  %% support restriction by magnitude ( 8 fields)
  [Mag_new, Left_new, Right_new] = support_restriction_by_magnitude(D,Mag_org,Left_org,Right_org,ParamSRM);
  % revised feilds (magnitude, left, right,leg_magnitude )
  MagInfo.magnitude = Mag_new;
  MagInfo.left = Left_new;
  MagInfo.right = Right_new;
  % unvaryling feilds (center,value,type)
  % post-caluculated fields (data)
  
  %% post processing
  MagInfo.param_str = [OpName, ' Mag=',num2str(THR_mag)];
  MagInfo = Spikelet_MagInfo_post_processing_ver_02(MagInfo, OpName, ParamSRM);
  
 %% PLOT
 if exist('PLOT_1','var') && PLOT_1
   fig_id = Spikelet_MagInfo_plot_current(MagInfo);
   %{
    LR = [MagInfo.left, MagInfo.right];
    Index = LR(:,1) ~= LR(:,2);
    Spike = [LR(Index,:),LR(Index,2)-LR(Index,1)+1];
   %}
 end
  if exist('PLOT_2','var') && PLOT_2
    Center = find(Mag_org < (-1)*THR_mag);
    fig_id = figure(); Row = 4; Column = 1;
      subplot(Row,Column,1);  MagStr = []; DStr = [];
        plot((1:length(D)),D);  xlim([1 length(D)]); hold on; 
        for i = 1:length(Center)
          if rem(i,2) == 0
            Color = 'k--';
          else
            Color = 'r--';  
          end
          center_i = Center(i);   xline(center_i,'k:')
          d_i = D(center_i);
          mag_i = Mag_org(center_i);
          MagStr = [MagStr,' ',num2str(mag_i)];
          DStr = [DStr,' ',num2str(d_i)];
          left_i =  Left_org(center_i);     
          right_i =  Right_org(center_i);   
          plot([center_i left_i],[D(center_i) D(left_i)],Color,'LineWidth',1);
          plot([center_i right_i],[D(center_i) D(right_i)],Color,'LineWidth',1);
        end
        title(['before ',MagStr]);
      subplot(Row,Column,2);
        NegMag_org = Mag_org;
        NegMag_org(Mag_org > 0,1) = zeros(sum(Mag_org > 0),1);
        plot((1:length(D)),NegMag_org); xlim([1 length(D)]);
        title('Negative magnitude (before)');
      subplot(Row,Column,3);  MagStr = [];
        plot((1:length(D)),D); xlim([1 length(D)]); hold on; 
        for i = 1:length(Center)
          if rem(i,2) == 0
            Color = 'k--';
          else
            Color = 'r--';  
          end    
          center_i = Center(i);   xline(center_i,'b')
          mag_i = Mag_new(center_i);
          MagStr = [MagStr,' ',num2str(mag_i)];
          left_i =  Left_new(center_i);   
          right_i =  Right_new(center_i); 
          plot([center_i left_i],[D(center_i) D(left_i)],Color,'LineWidth',1);
          plot([center_i right_i],[D(center_i) D(right_i)],Color,'LineWidth',1);
        end
        title(['after ',MagStr]);
     subplot(Row,Column,4);
        NegMag_new = Mag_new;
        NegMag_new(Mag_new > 0) = zeros(sum(Mag_new > 0),1);
        plot((1:length(D)),NegMag_new); xlim([1 length(D)]);
        title('Negative magnitude (after)');
     Fig_figtitle(['MagThr = ',num2str(THR_mag), ' val= ',DStr]);

  end
end

%% support_restriction_by_magnitude_ratio
function  [Mag, Left, Right] = support_restriction_by_magnitude(D,Mag_org,Left_org,Right_org,ParamSRM)
  DEBUG = false;
  FuncName = ['support_restriction_by_magnitude'];
  
  % argument
  THR_mag = ParamSRM.magnitude;
  Supp = [Left_org, Right_org];
  
  % output
  Left = Left_org; 
  Right = Right_org;
  
  %% main
  Center_Pos = find(abs(Mag_org) >= THR_mag);

  for i = 1:length(Center_Pos)
    center_pos_i = Center_Pos(i);  
    mag_i_org = Mag_org(center_pos_i);
    Center_Pos_SameSign = Center_Pos(  sign(Mag_org(Center_Pos)) == sign(mag_i_org));
    %{
    if t == 4015; 
      from = Left_org(t); to = Right_org(t); Len = to-from+1;  I = ceil(Len/4);
      figure(); plot(Data_org(from:to));  xlim([1 to-from+1]); xticks(1:I:Len); xticklabels(from:I:to);
      fprintf('[%s] debug t = %d\n',FuncName,t);
    end
    %}
    %% find left terminal
    left_terminal_i= max(Center_Pos_SameSign(Center_Pos_SameSign < center_pos_i));
    if ~isempty(left_terminal_i)
      if mag_i_org > 0
        [left_i_val, left_i_rel] = min(D(left_terminal_i:center_pos_i-1));
      elseif mag_i_org < 0
        [left_i_val, left_i_rel] = max(D(left_terminal_i:center_pos_i-1));
      end
      Left(center_pos_i) = left_terminal_i + left_i_rel -1;
    end

    %% find right terminal
    right_terminal_i = min(Center_Pos_SameSign(center_pos_i < Center_Pos_SameSign));
    if ~isempty(right_terminal_i)
      if mag_i_org > 0
        [right_i_val, right_i_rel] = min(D(center_pos_i+1:right_terminal_i));
      elseif mag_i_org < 0
        [right_i_val, right_i_rel] = max(D(center_pos_i+1:right_terminal_i));
      end
        Right(center_pos_i) = center_pos_i+1 + right_i_rel -1;
    end 
  end 
  %% revise magnitude
  Mag_left = D - D(Left);
  Mag_right = D - D(Right);
  Mag = sign(Mag_left) .* min(abs(Mag_left), abs(Mag_right));

end
