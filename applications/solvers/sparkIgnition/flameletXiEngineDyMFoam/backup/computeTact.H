	Tact = TActComputing.value
						(
							averagePressure,
							EqvrForIgnition[0],		// Equivalence ratio specified by the user
							actualEGRForIgnition[0] // EGR specified by the user
						);

	Info << "TactInVolume = " << Tact << endl;

	    TactCFD[0] = 
	                        TActComputing.value
						    (
							    p[0],
							    Eqvr[0],		// Equivalence ratio specified by the user
							    actualEGR[0] 	// EGR specified by the user
						    );

	Pout << "TactInVolume single cell: " << TactCFD[0] << endl;
	
	forAll(TactCFD, celli)
	{
	    TactCFD[celli] = 
	                        TActComputing.value
						    (
							    p[celli],
							    Eqvr[celli],		// Equivalence ratio specified by the user
							    actualEGR[celli] 	// EGR specified by the user
						    );
	}
	
	TactCFD.correctBoundaryConditions();

    Pout << "Computed TactCFD" << endl;

