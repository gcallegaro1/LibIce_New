/*---------------------------------------------------------------------------*\
=========                 |
\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
\\    /   O peration     |
	\\  /    A nd           | Copyright (C) 2013 OpenFOAM Foundation
	\\/     M anipulation  |
-------------------------------------------------------------------------------
License
	This file is part of OpenFOAM.

	OpenFOAM is free software: you can redistribute it and/or modify it
	under the terms of the GNU General Public License as published by
	the Free Software Foundation, either version 3 of the License, or
	(at your option) any later version.

	OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
	ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
	FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
	for more details.

	You should have received a copy of the GNU General Public License
	along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "dualFuelFlameletCombustionLibrary.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
	defineTypeNameAndDebug(dualFuelFlameletCombustionLibrary, 0);
	defineRunTimeSelectionTable(dualFuelFlameletCombustionLibrary, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::dualFuelFlameletCombustionLibrary::dualFuelFlameletCombustionLibrary
(
	dictionary dict, const wordList fuel1Name, const wordList fuel2Name, const Time& T
)
:

dict_(dict),
Time_(T),

fuel1Name_(fuel1Name),
fuel2Name_(fuel2Name),

chemistryTablePropertiesFuel1_
(
	IOobject
	(
//         "chemistryTableProperties"+fuel1Name_,
		"chemistryTablePropertiesFuel1",
		Time_.constant(),
		Time_,
		IOobject::MUST_READ,
		IOobject::NO_WRITE,
		false
	)
),

chemistryTablePropertiesFuel2_
(
	IOobject
	(
//         "chemistryTableProperties"+fuel2Name_,
		"chemistryTablePropertiesFuel2",
		Time_.constant(),
		Time_,
		IOobject::MUST_READ,
		IOobject::NO_WRITE,
		false
	)
),


flameletsFuel1_
(
	flameletCombustionLibrary::New
	(
		chemistryTablePropertiesFuel1_,
		Time_
	)
),


flameletsFuel2_
(
	flameletCombustionLibrary::New
	(
		chemistryTablePropertiesFuel2_,
		Time_
	)
),

tMinForLibrary_(SMALL),
tMaxForLibrary_(GREAT),

outputSpeciesFuel1ToGlobalOutputSpeciesAddressing_(0),
outputSpeciesFuel2ToGlobalOutputSpeciesAddressing_(0),
outputSpeciesGlobalNames_(0)

{
	setOutputSpecies();
}




// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::dualFuelFlameletCombustionLibrary::~dualFuelFlameletCombustionLibrary()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::dualFuelFlameletCombustionLibrary::setIndexes(const PtrList<volScalarField>& Y, const wordList& fuelNames)
{
//     forAll(fuel1Name_.size(), f1n)
	for(label f1n = 0; f1n < fuel1Name_.size(); f1n++)
	{
		flameletsFuel1_->setIndexes(Y, wordList(1,fuelNames[f1n]));
	}
//     forAll(fuel2Name_.size(), f2n)
	for(label f2n = fuel1Name_.size(); f2n < fuelNames.size(); f2n++)
	{
		flameletsFuel2_->setIndexes(Y, wordList(1,fuelNames[f2n]));
	}

	fuelIndexes_.setSize(fuelNames.size(), -1);

	forAll(Y, i)
	{
		forAll(fuelNames, j)
		{
			if(fuelNames[j] == Y[i].name())
			{
				fuelIndexes_[j] = i;
			}
		}
	}

	forAll(fuelIndexes_, i)
	{
		if(fuelIndexes_[i] == -1)
		{
			FatalErrorIn("Species called ") << fuelNames[i] << "not found in mechanism, please check species definition" << abort(FatalError);
		}
	}

	forAll(Y, i)
	{
		if(Y[i].name() == "O2")
		{
			o2Index_ = i;
		}
		if(Y[i].name() == "N2")
		{
			n2Index_ = i;
		}
		if(Y[i].name() == "CO2")
		{
			co2Index_ = i;
		}
		if(Y[i].name() == "H2O")
		{
			h2oIndex_ = i;
		}
		if(Y[i].name() == "H2")
		{
			h2Index_ = i;
		}
		if(Y[i].name() == "CO")
		{
			coIndex_ = i;
		}
	}

	if(o2Index_ == -1)
	{
		FatalErrorIn("O2 not found in mechanism, please check species definition") << abort(FatalError);
	}
	if(n2Index_ == -1)
	{
		FatalErrorIn("N2 not found in mechanism, please check species definition") << abort(FatalError);
	}
	if(co2Index_ == -1)
	{
		FatalErrorIn("CO2 not found in mechanism, please check species definition") << abort(FatalError);
	}
	if(h2oIndex_ == -1)
	{
		FatalErrorIn("H2O not found in mechanism, please check species definition") << abort(FatalError);
	}
}


Foam::volScalarField Foam::dualFuelFlameletCombustionLibrary::pvSource
(
	const scalar& deltaT,
	const volScalarField& ZFuel1,
	const volScalarField& ZFuel2,
	const volScalarField& Z,
	const volScalarField& Z2,
	const volScalarField& C,
	const volScalarField& C2,
	const volScalarField& ChiSt,
	const volScalarField& Tu,
	const volScalarField& p,
	const volScalarField& rho,
	const PtrList<volScalarField>& Y,
	const volScalarField& h,
	volScalarField& Sh
)
{

	// FUELS' MIXTURE FRACTIONS CORRECTION
	// HYPOTHESIS OF SAME A/F RATIO FOR BOTH FUELS 
//     volScalarField A1 = (1 - Z)/(1 + ZFuel2/(ZFuel1 + SMALL)); // MASS FRACTION OF AIR DEDICATED TO FUEL1
//     volScalarField A2 = 1 - Z - A1;
//     volScalarField Zc1 = ZFuel1/(ZFuel1 + A1 + SMALL); // CORRECTED MIXTURE FRACTION FOR FUEL 1
//     volScalarField Zc2 = ZFuel2/(ZFuel2 + A2 + SMALL);
	
	
	Info << "pvSource1" << endl;
	
	volScalarField pvSource1 =
	flameletsFuel1_->pvSource
	(
		deltaT,
		Z,
		Z2,
		C,
		C2,
		ChiSt,
		Tu,
		p,
		rho,
		Y,
		h,
		Sh
	);

	Info << "pvSource1 done" << endl;
	Info << "pvSource2" << endl;

	volScalarField pvSource2 =
	flameletsFuel2_->pvSource
	(
		deltaT,
		Z,
		Z2,
		C,
		C2,
		ChiSt,
		Tu,
		p,
		rho,
		Y,
		h,
		Sh
	);

	Info << "pvSource2 done" << endl;
    
    volScalarField ZRatio
    (
		IOobject
		(       
			"ZRatio",
			Z().time().timeName(),
			Z.mesh(),
			IOobject::NO_READ,
			IOobject::NO_WRITE
		),
		Z.mesh(),
		dimensionedScalar("zero",dimless, 0.0),
		zeroGradientFvPatchScalarField::typeName    
    );

	//volScalarField ZRatio = ZFuel1/(ZFuel1+ZFuel2+SMALL);
    
    //Pout << "max Z1 = " << max(ZFuel1.internalField()) << ", min Z1 = " << min(ZFuel1.internalField()) << endl;
    //Pout << "max Z2 = " << max(ZFuel2.internalField()) << ", min Z2 = " << min(ZFuel2.internalField()) << endl;
    
    forAll(ZRatio, celli)
    {
        ZRatio[celli] = max(0.0, min(ZFuel1[celli],1.0)) / max(SMALL, ZFuel1[celli]+ZFuel2[celli]);        
        //Pout << "Zratio = " << ZRatio[celli] << endl;
    }

    Info << "pre: max ZRatio = " << max(ZRatio).value() << ", min ZRatio = " << min(ZRatio).value() << endl;
    
    ZRatio.correctBoundaryConditions();

	return ZRatio*pvSource1 + (1.0 - ZRatio)*pvSource2;

}


void Foam::dualFuelFlameletCombustionLibrary::updateComposition
(
	const volScalarField& ZFuel1,
	const volScalarField& ZFuel2,
	PtrList<volScalarField>& Y,
	PtrList<volScalarField>& Youtput,
	const volScalarField& Z,
	const volScalarField& Z2,
	const volScalarField& C,
	const volScalarField& C2,
	const volScalarField& ChiSt,
	const volScalarField& Tu,
	const volScalarField& p
)
{

	//Info << "In update composition" << endl;


	PtrList<volScalarField> YZ1(Y.size());
	PtrList<volScalarField> YZ2(Y.size());

	forAll(YZ1, ns)
	{
		YZ1.set(ns, new volScalarField("z1"+Y[ns].name(), Y[ns]));
		YZ2.set(ns, new volScalarField("z2"+Y[ns].name(), Y[ns]));
	}

	PtrList<volScalarField> YoutputZ1(flameletsFuel1_->outputSpecies().size());
	PtrList<volScalarField> YoutputZ2(flameletsFuel2_->outputSpecies().size());

	forAll(YoutputZ1, ns)
	{
		YoutputZ1.set(ns, new volScalarField("z1-output"+flameletsFuel1_->outputSpecies()[ns], 0.0*Y[0]));
	}

	forAll(YoutputZ2, ns)
	{
		YoutputZ2.set(ns, new volScalarField("z2-output"+flameletsFuel2_->outputSpecies()[ns], 0.0*Y[0]));
	}


//     volScalarField A1 = (1 - Z)/(1 + ZFuel2/(ZFuel1 + SMALL));
//     volScalarField A2 = 1 - Z - A1;
//     volScalarField Zc1 = ZFuel1/(ZFuel1 + A1 + SMALL);
//     volScalarField Zc2 = ZFuel2/(ZFuel2 + A2 + SMALL);
	
	flameletsFuel1_->updateComposition
	(
		YZ1,
		YoutputZ1,
		Z,
		Z2,
		C,
		C2,
		ChiSt,
		Tu,
		p
	);


	flameletsFuel2_->updateComposition
	(
		YZ2,
		YoutputZ2,
		Z,
		Z2,
		C,
		C2,
		ChiSt,
		Tu,
		p
	);

	volScalarField ZRatio = ZFuel1/(ZFuel1+ZFuel2+SMALL);

	forAll(Y, ns)
	{
		Y[ns] = ZRatio * YZ1[ns] + (1.0 - ZRatio) * YZ2[ns];
		Y[ns].correctBoundaryConditions();
	}

	if(Youtput.size())
	{
		forAll(YoutputZ1, oi)
		{
			label curIndex = outputSpeciesFuel1ToGlobalOutputSpeciesAddressing_[oi];
			Youtput[curIndex] = 0.0;
			Youtput[curIndex] = ZRatio*YoutputZ1[oi];
		}

		forAll(YoutputZ2, oi)
		{
			label curIndex = outputSpeciesFuel2ToGlobalOutputSpeciesAddressing_[oi];
			Youtput[curIndex] += (1.0-ZRatio)*YoutputZ2[oi];
		}
	}
		
	//Info << "Exit update composition" << endl;
	
}

Foam::volScalarField Foam::dualFuelFlameletCombustionLibrary::c0
(
	const scalar& deltaT,
	const volScalarField& ZFuel1,
	const volScalarField& ZFuel2,
	const volScalarField& Z,
	const volScalarField& Z2,
	const volScalarField& C,
	const volScalarField& C2,
	const volScalarField& ChiSt,
	const volScalarField& Tu,
	const volScalarField& p,
	volScalarField& Sh
)
{
//     volScalarField A1 = (1 - Z)/(1 + ZFuel2/(ZFuel1 + SMALL));
//     volScalarField A2 = 1 - Z - A1;
//     volScalarField Zc1 = ZFuel1/(ZFuel1 + A1 + SMALL);
//     volScalarField Zc2 = ZFuel2/(ZFuel2 + A2 + SMALL);
	
	volScalarField c0Fuel1 =
	flameletsFuel1_->c0
	(
		deltaT,
		Z,
		Z2,
		C,
		C2,
		ChiSt,
		Tu,
		p,
		Sh
	);

	volScalarField c0Fuel2 =
	flameletsFuel2_->c0
	(
		deltaT,
		Z,
		Z2,
		C,
		C2,
		ChiSt,
		Tu,
		p,
		Sh
	);

	volScalarField ZRatio = ZFuel1/(ZFuel1+ZFuel2+SMALL);

	return ZRatio*c0Fuel1 + (1.0 - ZRatio)*c0Fuel2;

}

Foam::volScalarField Foam::dualFuelFlameletCombustionLibrary::cMax
(
	const scalar& deltaT,
	const volScalarField& ZFuel1,
	const volScalarField& ZFuel2,
	const volScalarField& Z,
	const volScalarField& Z2,
	const volScalarField& C,
	const volScalarField& C2,
	const volScalarField& ChiSt,
	const volScalarField& Tu,
	const volScalarField& p,
	volScalarField& Sh
)
{
//     volScalarField A1 = (1 - Z)/(1 + ZFuel2/(ZFuel1 + SMALL));
//     volScalarField A2 = 1 - Z - A1;
//     volScalarField Zc1 = ZFuel1/(ZFuel1 + A1 + SMALL);
//     volScalarField Zc2 = ZFuel2/(ZFuel2 + A2 + SMALL);
	
	volScalarField cMaxFuel1 =
	flameletsFuel1_->cMax
	(
		deltaT,
		Z,
		Z2,
		C,
		C2,
		ChiSt,
		Tu,
		p,
		Sh
	);

	volScalarField cMaxFuel2 =
	flameletsFuel2_->cMax
	(
		deltaT,
		Z,
		Z2,
		C,
		C2,
		ChiSt,
		Tu,
		p,
		Sh
	);

	volScalarField ZRatio = ZFuel1/(ZFuel1+ZFuel2+SMALL);

	return ZRatio*cMaxFuel1 + (1.0 - ZRatio)*cMaxFuel2;

}

void Foam::dualFuelFlameletCombustionLibrary::setOutputSpecies()
{
	wordList outputSpeciesNamesFuel1(flameletsFuel1_->outputSpecies());
	wordList outputSpeciesNamesFuel2(flameletsFuel2_->outputSpecies());

	scalarField outputSpeciesWFuel1(flameletsFuel1_->outputSpeciesW());
	scalarField outputSpeciesWFuel2(flameletsFuel2_->outputSpeciesW());

	Info << "fuel 1" << outputSpeciesNamesFuel1 << endl;
	Info << "fuel 2" << outputSpeciesNamesFuel2 << endl;

	outputSpeciesFuel1ToGlobalOutputSpeciesAddressing_.setSize(outputSpeciesNamesFuel1.size(), -1);
	outputSpeciesFuel2ToGlobalOutputSpeciesAddressing_.setSize(outputSpeciesNamesFuel2.size(), -1);

	outputSpeciesGlobalNames_ = outputSpeciesNamesFuel1;
	outputSpeciesGlobalW_ = outputSpeciesWFuel1;
	
	forAll(outputSpeciesFuel1ToGlobalOutputSpeciesAddressing_, i)
	{
		outputSpeciesFuel1ToGlobalOutputSpeciesAddressing_[i] = i;
	}

	forAll(outputSpeciesNamesFuel2, i)
	{

		bool foundOutputSpecie = false;

		forAll(outputSpeciesGlobalNames_, j)
		{
			if(outputSpeciesNamesFuel2[i] == outputSpeciesGlobalNames_[j])
			{
				foundOutputSpecie = true;
				outputSpeciesFuel2ToGlobalOutputSpeciesAddressing_[i] = j;
			}
		}

		if(!foundOutputSpecie)
		{
			label curSize = outputSpeciesGlobalNames_.size();
			outputSpeciesGlobalNames_.setSize(curSize+1);
			outputSpeciesGlobalW_.setSize(curSize+1);
			outputSpeciesFuel2ToGlobalOutputSpeciesAddressing_[i] = curSize;
			outputSpeciesGlobalNames_.setSize(curSize+1);
			outputSpeciesGlobalNames_[curSize] = outputSpeciesNamesFuel2[i];
			outputSpeciesGlobalW_[curSize] = outputSpeciesWFuel2[i];
		}
	}
	
	Info << "Output species are: " << outputSpeciesGlobalNames_ << endl;
	Info << "outputSpeciesFuel1ToGlobalOutputSpeciesAddressing = " << outputSpeciesFuel1ToGlobalOutputSpeciesAddressing_ << endl;
	Info << "outputSpeciesFuel2ToGlobalOutputSpeciesAddressing = " << outputSpeciesFuel2ToGlobalOutputSpeciesAddressing_ << endl;

	
}

void Foam::dualFuelFlameletCombustionLibrary::checkTables()
{

	if(flameletsFuel1_->assumeMixingLine() != flameletsFuel2_->assumeMixingLine())
	{
		FatalErrorIn("Different mixing lines assumptions between the two tables") << abort(FatalError);
	}
	if(flameletsFuel1_->includeFuelEvaporation() != flameletsFuel2_->includeFuelEvaporation())
	{
		FatalErrorIn("Different assumptions on fuel evaporation between the two tables") << abort(FatalError);
	}

	if(flameletsFuel1_->assumeMixingLine() && flameletsFuel2_->assumeMixingLine())
	{
		Info << "Fuel 1 is " << fuel1Name_ << ", Tfuel = " << flameletsFuel1_->TFuelMixingLine() << endl;
		Info << "Fuel 2 is " << fuel2Name_ << ", Tfuel = " << flameletsFuel2_->TFuelMixingLine() << endl;
	}

}



// ************************************************************************* //
