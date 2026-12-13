function Demo_FLiPS_ablation_scope(DataId,Type,DataName)
  %{
   Demo_FLiPS_ablation_scope(1, "Fixed-median", "FLOSS_up4"); 
   Demo_FLiPS_ablation_scope(1, "Global", "FLOSS_up4");
   Demo_FLiPS_ablation_scope(1, "Adaptive (FLiPS)", "FLOSS_up4");

   Demo_FLiPS_ablation_scope("all", "Global", "UCR2"); 
   Demo_FLiPS_ablation_scope("all", "Fixed-median", "FLOSS_up4"); 
   Demo_FLiPS_ablation_scope("all", "Adaptive (FLiPS)", "UCR3"); 
  %}

 DataSetName = char(DataName);
 Type=string(Type); 
  experimentFile=FLiPS_experimentFile("ablation",DataSetName,Type,[]);
 SegGenRule_base = "winFree_da_nsr-30_pOn_cpm-vEstimate";  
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

 DistMethod = DistMethod_base;
 SegGenRule = SegGenRule_base;
 if contains(DataSetName,'FLOSS')
    SegGenRule =  SegGenRule_base + "-minLlm-0p3";
 elseif contains(DataSetName,'UCR')
    DistMethod = DistMethod_base + "_SwDP";
 end

  %% Controll Ablation Scope
  if Type == "Global"
     SegGenRule = strrep(SegGenRule,'nsr-30','fnsr-1000');
  elseif Type == "Fixed-median"
     SegGenRule = strrep(SegGenRule,'nsr-30','fnsr-30');
  end

  Exec_FLiPS(SegGenRule,DistMethod,NnRangeThr,PVnumList,DirPrefix,DataSetName,DataId,experimentFile);
  
end