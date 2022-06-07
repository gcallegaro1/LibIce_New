	IOdictionary thermophysicalProperties
	(
		IOobject
		(
		    "thermophysicalProperties",
		    runTime.constant(),
		    mesh,
		    IOobject::MUST_READ,
		    IOobject::NO_WRITE
		)
	);

	//- Create Lewis number definition	
	autoPtr<LewisNumberNew> LewisNumberDef
	(
		LewisNumberNew::New
		(
	   	        combustionProperties,
				thermophysicalProperties
		)
	);	
