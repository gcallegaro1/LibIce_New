
	PtrList<autoPtr<NOxLibrary>> NOxLib(fuelNames.size());
	
	NOxLib.set
	(
		0,
		new autoPtr<NOxLibrary>
		(
			NOxLibrary::New
			(
				tableGenDict,
				runTime,
				flamelets.flameletsFuel1()
			)
		)
	);
	NOxLib.set
	(
		1,
		new autoPtr<NOxLibrary>
		(
			NOxLibrary::New
			(
				tableGenDict,
				runTime,
				flamelets.flameletsFuel2()
			)
		)
	);

	volScalarField NOx
	(
		IOobject
		(
			"NOx",
			runTime.timeName(),
			mesh,
			IOobject::READ_IF_PRESENT,
			IOobject::AUTO_WRITE
		),
		mesh,
		dimensionedScalar("zero", dimless, 0.0),
		zeroGradientFvPatchScalarField::typeName
	);
	
	PtrList<volScalarField> NOxList(fuelNames.size());
	
	forAll(NOxList, kk)
	{
		NOxList.set
		(
			kk,
			new volScalarField
			(
				IOobject
				(
					"NOx"+std::to_string(int(kk)),
					runTime.timeName(),
					mesh,
					IOobject::READ_IF_PRESENT,
					IOobject::AUTO_WRITE
				),
				mesh,
				dimensionedScalar("zero", dimless, 0.0),
				zeroGradientFvPatchScalarField::typeName
			)
		);
		Info << "NOxList[" << kk << "] name: " << NOxList[kk].name() << endl;
	}
	
	volScalarField NOxMix
	(
		IOobject
		(
			"NOxMix",
			runTime.timeName(),
			mesh,
			IOobject::READ_IF_PRESENT,
			IOobject::AUTO_WRITE
		),
		mesh,
		dimensionedScalar("zero", dimless, 0.0),
		zeroGradientFvPatchScalarField::typeName
	);
	
	PtrList<volScalarField> NOxMixList(fuelNames.size());
	
	forAll(NOxMixList, kk)
	{
		NOxMixList.set
		(
			kk,
			new volScalarField
			(
				IOobject
				(
					"NOxMix"+std::to_string(int(kk)),
					runTime.timeName(),
					mesh,
					IOobject::READ_IF_PRESENT,
					IOobject::AUTO_WRITE
				),
				mesh,
				dimensionedScalar("zero", dimless, 0.0),
				zeroGradientFvPatchScalarField::typeName
			)
		);
	}

	volScalarField maxNOx
	(
		IOobject
		(
			"maxNOx",
			runTime.timeName(),
			mesh,
			IOobject::READ_IF_PRESENT,
			IOobject::AUTO_WRITE
		),
		mesh,
		dimensionedScalar("zero", dimless, 0.0),
		zeroGradientFvPatchScalarField::typeName
	);
	

	scalar globalThermNOxRR = 0;
	scalar globalThermNOxLib = 0;
	scalar globalThermNOxDestr = 0;
	
