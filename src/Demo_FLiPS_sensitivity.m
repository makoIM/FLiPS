function Demo_FLiPS_sensitivity(Type,sensitivity,DataId,DataName)
  %{
   Demo_FLiPS_sensitivity("LNNS", 30, "all", "UCR"); 
   Demo_FLiPS_sensitivity("LNNS", 40, 1, "FLOSS");
   Demo_FLiPS_sensitivity("PVnumber", [-2,2], "all", "UCR"); 
   Demo_FLiPS_sensitivity("PVnumber", [-2,2,-4,4], 1, "FLOSS");
   Demo_FLiPS_sensitivity("Poly", 10, "all", "UCR"); 
   Demo_FLiPS_sensitivity("Poly", 12, 1, "FLOSS");

   Ablation_LNNS = [10:5:50];
   Ablation_PVnumber =  {[2],[-2],[2,-2],[2,4],[-2,-4],[2,-2,4,-4]};;
   Ablation_Poly = {[4,6],[6,8],[8,10],[10,12],[12,14],[14,16],[16,18]};
  %}

 DataSetName = char(DataName);
 Type=string(Type); 
  experimentFile=FLiPS_experimentFile("sensitivity",DataSetName,Type,sensitivity);
 SegGenRule_base = "winFree_da_nsr-30_pOn_cpm-kGiven";  
 DistMethod_base = "PolyInEnbBlcCealLAC";
 NnRangeThr = inf;
 PVnumList = [-2,2,-4,4];

 if (isstring(DataId) || ischar(DataId)) && strcmp(DataId,"all")
    if FLiPS_isTXTBenchmark(DataSetName)
       DataId=1:numel(FLiPS_benchmarkMetadata(DataSetName));
    else
       Data_Dir=fullfile('..','datasets_mat',DataSetName);
       DataId=1:numel(dir(fullfile(Data_Dir,'*.mat')));
    end
    assert(~isempty(DataId),'No input series: %s',DataSetName);
    DirPrefix = 'NoPlot';
 else
   DirPrefix = 'Cps';
 end

 if strcmp(DataSetName,'FLOSS')
    % Match the archived standard-benchmark sensitivity experiments.
    SegGenRule = SegGenRule_base;
    DistMethod = DistMethod_base + "_SwDP";
  elseif contains(DataSetName,'FLOSS')
    % Retain the existing settings for other (e.g. transformed) datasets.
    SegGenRule =  SegGenRule_base + "-minLlm-0p3";
    DistMethod = DistMethod_base;
    if isstring(DataId) && DataId == "all"
      DataId = (1:32);  
      DirPrefix = 'NoPlot';
    end
  elseif contains(DataSetName,'UCR')
    SegGenRule = SegGenRule_base;
    DistMethod = DistMethod_base + "_SwDP";
    if isstring(DataId) && DataId == "all"
      DataId = (1:75);
      DirPrefix = 'NoPlot';
    end
  end

  if Type == "LNNS"
     SegGenRule = strrep(SegGenRule,'30',num2str(sensitivity));
  elseif Type == "PVnumber"
     PVnumList = sensitivity;
  elseif Type == "Poly"
    degree = sensitivity;
    if sensitivity == 18 && any(strcmp(DataSetName,{'FLOSS','UCR'}))
        % Historical Evidence label 18 corresponds to degrees [16,18].
        % Keep the label/output filename unchanged for Evidence comparison.
        degree = 16;
    end
    SegGenRule = [char(SegGenRule),'_dim-',num2str(degree),'-',num2str(degree+2)];
    SegGenRule = string(SegGenRule);
  end



  Exec_FLiPS(SegGenRule,DistMethod,NnRangeThr,PVnumList,DirPrefix,DataSetName,DataId,experimentFile);
  
end