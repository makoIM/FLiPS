function Demo_FLiPS_K(DataId,DataName)
  %{
    Demo_FLiPS_K(1, "UCR")
    Demo_FLiPS_K("all", "FLOSS")
    Demo_FLiPS_K("all", "UCR")
  %}

  DataSetName = char(DataName);
  SegGenRule_base = "winFree_da_nsr-30_pOn_cpm-kGiven";  
  DistMethod_base = "PolyInEnbBlcCealLAC";
  NnRangeThr = inf;
  PVnumList = [-2,2,-4,4];
  DirPrefix = 'Cps';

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