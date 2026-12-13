function Demo_FLiPS(DataId,DataName,Option)
  %{
    Demo_FLiPS(1, "UCR");
    Demo_FLiPS(2, "FLOSS");
    Demo_FLiPS("all", "UCR");
    Demo_FLiPS("all", "FLOSS");
    Demo_FLiPS_K("all", "FLOSS");
    Demo_FLiPS_K("all", "UCR");
  %}

  DataSetName = char(DataName);
  SegGenRule_base = "winFree_da_nsr-30_pOn_cpm-vEstimate";  
  if exist('Option','var') && Option == "ShapeOnly"
    DistMethod_base = "PolyInEnbBlcCeal";  
  else
    DistMethod_base = "PolyInEnbBlcCealLAC";
  end
  NnRangeThr = inf;
  PVnumList = [-2,2,-4,4];

  if isstring(DataId) && DataId == "all"
    if FLiPS_isTXTBenchmark(DataSetName)
      metadata = FLiPS_benchmarkMetadata(DataSetName);
      DataId = 1:numel(metadata);
    else
      Base_Dir = '..';
      DataSet_Dir = [Base_Dir,'/datasets_mat'];
      Data_Dir = [DataSet_Dir,'/',DataSetName];
      files = dir(fullfile(Data_Dir, "**", "*.mat"));
      DataId = 1:numel(files);
    end
    DirPrefix = 'NoPlot';
  else
    DirPrefix = 'Cps';  
  end
  
  DistMethod = DistMethod_base;
  SegGenRule = SegGenRule_base;
  if contains(DataSetName,'FLOSS') || strcmp(DataSetName,'MIT-BIH-Arr')
    SegGenRule = SegGenRule_base + "-minLlm-0p3";
  else
    DistMethod = DistMethod_base + "_SwDP";  
  end
  Exec_FLiPS(SegGenRule,DistMethod,NnRangeThr,PVnumList,DirPrefix,DataSetName,DataId);
end