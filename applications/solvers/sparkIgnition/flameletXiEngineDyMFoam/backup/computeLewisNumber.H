    Info << "alphauForIgnition" << endl;

    scalar alphauForIgnition = kappauForIgnition[0]/CpuForIgnition[0]/rhouForIgnition[0];	//- fresh mixture thermal diffusivity


    Info << "pre LeInVolume" << endl;

/*
	Le = LewisNumberDef().calcLewisNumber
					(
						alphauForIgnition,
						averagePressure,
						TForIgnition[0],
						Tact,
						TbForIgnition[0],
						TuForIgnition[0],
						EqvrForIgnition[0]
					);

	Info << "LeInVolume = " << Le << endl;
*/

    Le = 12.67849*::exp(-2.202744*min(max(EqvrForIgnition[0],0.7), 1.3));	
	
	forAll(Lewis, celli)
	{
	    Lewis[celli] =  12.67849*::exp(-2.202744*min(max(Eqvr[celli],0.7), 1.3));	
	}
	
	Lewis.correctBoundaryConditions(); 
	
	Info << "Lewis number, max: " << max(Lewis).value() << ", min: " << min(Lewis).value() << endl;
