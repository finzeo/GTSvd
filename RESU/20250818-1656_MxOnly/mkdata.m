## Load aux functions
funcs;

d = struct;
d.do_trace = 0;
d.paral = 0;
d.comp_jac_LS = 0;
## Case

## d.udclass = "ud_buoy_t";
d.udclass = "ud_vehicle_t";
printf("using udclass: %s\n",d.udclass);

if strcmp(d.udclass,"ud_buoy_t")
  ## d.embcase = "equilibrist";
  d.embcase = "buoy";
  ## d.embcase = "slab";
  printf("embcase: %s\n",d.embcase);
  mkdatab;
elseif strcmp(d.udclass,"ud_vehicle_t")
  mkdatav;
endif

## Save params to JSON file to be loaded in CS
savejson("",d,"./data.json");
