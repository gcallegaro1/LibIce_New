//- Initialize a 1D flame kernel sub-model for each ignition position

PtrList< autoPtr<flameKernelModel> > monoDimFlameKernels(ign.sites().size());

Info << nl << "Constructing " << ign.sites().size() << " 1D flame kernel sub-models:" << endl;

forAll(monoDimFlameKernels, sparkI)
{
	Info << nl << (sparkI+1) << "° kernel sub-model" << endl;

    monoDimFlameKernels.set
    (
        sparkI,
		new autoPtr<flameKernelModel>
		(
        	flameKernelModel::New
        	(
        		runTime,
        		sparkI,
                combustionProperties,
                ignitionVariablesDict,
                ign.sites()[sparkI],
                deltaLThermMean,
                Mac,
                uprimeForIgnition[sparkI],
                kForIgnition[sparkI],
                epsForIgnition[sparkI],
                lTurbForIgnition[sparkI],
                muuForIgnition[sparkI],
                rhouForIgnition[sparkI],
                rhobForIgnition[sparkI],
                TuForIgnition[sparkI],
                TbForIgnition[sparkI],
                flameKernelVelocity,
                SuForIgnition[sparkI],
                XiEqStarIgnition[sparkI]
        	)
		)
    );
}
