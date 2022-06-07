//- Create fields (one for each ignition site) to be averaged on the fresh mixture surrounding the flame

scalarField XiEqStarIgnition(ign.sites().size(), 0);
scalarField lTurbForIgnition(ign.sites().size(), 0);

scalarField SuForIgnition(ign.sites().size(), 0);
scalarField rhouForIgnition(ign.sites().size(), 0);
scalarField rhobForIgnition(ign.sites().size(), 0);

scalarField XiMeanIgnition(ign.sites().size(), 0);
scalarField mutIgnition(ign.sites().size(), 0);
scalarField kForIgnition(ign.sites().size(), 0);
scalarField epsForIgnition(ign.sites().size(), 0);

scalarField TbForIgnition(ign.sites().size(), 0);
scalarField TuForIgnition(ign.sites().size(), 0);
scalarField TForIgnition(ign.sites().size(), 0);
scalarField muuForIgnition(ign.sites().size(), 0);
scalarField kappauForIgnition(ign.sites().size(), 0);
scalarField CpuForIgnition(ign.sites().size(), 0);
scalarField uprimeForIgnition(ign.sites().size(), 0);
scalarField tTurbForIgnition(ign.sites().size(), 0);

scalarField EqvrForIgnition(ign.sites().size(), 0);
scalarField actualEGRForIgnition(ign.sites().size(), 0);

vectorField UForIgnition(ign.sites().size(), vector::zero);
