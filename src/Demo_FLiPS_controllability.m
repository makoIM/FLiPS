function Demo_FLiPS_controllability(DataId,DataName,Option)
  %{
    Demo_FLiPS_controllability(1, "Controllability_Amp_shapeGT", "ShapeOnly")  
    Demo_FLiPS_controllability(1, "Controllability_Amp_shapeGT", "AttributeAware")

    Demo_FLiPS_controllability("all", "Controllability_Amp_shapeGT", "ShapeOnly")  
    Demo_FLiPS_controllability("all", "Controllability_Amp_shapeGT", "AttributeAware")
    Demo_FLiPS_controllability("all", "Controllability_Amp_attrGT", "ShapeOnly")  
    Demo_FLiPS_controllability("all", "Controllability_Amp_attrGT", "AttributeAware")

    Demo_FLiPS_controllability("all", "Controllability_Supp_shapeGT", "ShapeOnly")  
    Demo_FLiPS_controllability("all", "Controllability_Supp_shapeGT", "AttributeAware") 
    Demo_FLiPS_controllability("all", "Controllability_Supp_attrGT", "ShapeOnly")  
    Demo_FLiPS_controllability("all", "Controllability_Supp_attrGT", "AttributeAware") 

    Demo_FLiPS_controllability("all", "Controllability_Dynamics_shapeGT", "ShapeOnly")
    Demo_FLiPS_controllability("all", "Controllability_Dynamics_shapeGT", "AttributeAware")
    Demo_FLiPS_controllability("all", "Controllability_Dynamics_attrGT", "ShapeOnly")
    Demo_FLiPS_controllability("all", "Controllability_Dynamics_attrGT", "AttributeAware")
  %}
 DataSetName = char(DataName);
 assert(~isempty(regexp(DataSetName, '^Controllability_(Amp|Supp|Dynamics)_(shapeGT|attrGT)$', 'once')), ...
     'Invalid Controllability dataset.');
 Option = string(Option);
 assert(isscalar(Option) && any(Option==["ShapeOnly","AttributeAware"]), ...
     'Specify ShapeOnly or AttributeAware.');
 if (ischar(DataId) || isstring(DataId)) && strcmp(DataId,"all")
    metadata = FLiPS_benchmarkMetadata(DataSetName);
    DataId = 1:numel(metadata);
    DirPrefix = 'NoPlot';
 else
    DirPrefix = 'Cps';  
 end

 SegGenRule = "winFree_da_nsr-30_pOn_cpm-vEstimate";
 if Option == "ShapeOnly"
    DistMethod = "PolyInEnbBlcCeal";  
 elseif Option == "AttributeAware"
   if contains(DataName, "_Amp_")
     DistMethod = "PolyInEnbBlcCealA";    
   elseif contains(DataName,"_Supp_")
     DistMethod = "PolyInEnbBlcCealL"; 
   elseif contains(DataName,"_Dynamics_")
     DistMethod = "PolyInEnbBlcCealC"; 
   end
 end

 Exec_FLiPS(SegGenRule,DistMethod,inf,[-2,2,-4,4],DirPrefix, DataSetName,DataId);
end