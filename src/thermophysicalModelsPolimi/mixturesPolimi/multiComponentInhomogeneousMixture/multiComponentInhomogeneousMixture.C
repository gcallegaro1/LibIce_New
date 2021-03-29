/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright held by original author
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM; if not, write to the Free Software Foundation,
    Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA

\*---------------------------------------------------------------------------*/

#include "multiComponentInhomogeneousMixture.H"
#include "fvMesh.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

template<class ThermoType>
const ThermoType& multiComponentInhomogeneousMixture<ThermoType>::constructSpeciesData
(
    const dictionary& thermoDict
)
{
    forAll(species_, i)
    {
        speciesData_.set
        (
            i,
            new ThermoType(thermoDict.lookup(species_[i]))
        );
    }

    return speciesData_[0];
}


template<class ThermoType>
void multiComponentInhomogeneousMixture<ThermoType>::correctMassFractions()
{
    volScalarField Yt = Y_[0];

    for(label n=1; n<Y_.size(); n++)
    {
        Yt += Y_[n];
    }

    forAll (Y_, n)
    {
        Y_[n] /= Yt;
    }
}

template<class ThermoType>
void multiComponentInhomogeneousMixture<ThermoType>::setIndexes()
{

	label nMixIndex = 0;

	forAll(species_, i)
	{

		bool foundSpecie = false;

		forAll(fuelSpecies_, j)
		{
			if(Y_[i].name() == fuelSpecies_[j])
			{
				fuelIndexes_[j] = i;
				foundSpecie = true;
			}
		}

		forAll(airSpecies_, j)
		{
			if(Y_[i].name() == airSpecies_[j])
			{
				airIndexes_[j] = i;
				foundSpecie = true;
			}
		}

		if(!foundSpecie)
		{
			mixIndexes_[nMixIndex] = i;
			nMixIndex++;
		}

	}

	Info << "fuelIndexes = " << fuelIndexes_ << endl;
	Info << "airIndexes = " << airIndexes_ << endl;
	Info << "mixIndexes = " << mixIndexes_ << endl;

}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class ThermoType>
multiComponentInhomogeneousMixture<ThermoType>::multiComponentInhomogeneousMixture
(
    const dictionary& thermoDict,
    const wordList& specieNames,
    const HashPtrTable<ThermoType>& specieThermoData,
    const fvMesh& mesh
)
:
    combustionMixture(thermoDict, specieNames, mesh),
    speciesData_(species_.size()),
    mixture_("mixture", *specieThermoData[specieNames[0]]),
    airSpecies_(thermoDict.lookup("airSpecies")),
	airIndexes_(airSpecies_.size()),
    fuelSpecies_(thermoDict.lookup("fuelSpecies")),
	fuelIndexes_(fuelSpecies_.size()),
	mixIndexes_(species_.size() - fuelSpecies_.size() - airSpecies_.size())

{
    forAll(species_, i)
    {
        speciesData_.set
        (
            i,
            new ThermoType(*specieThermoData[species_[i]])
        );
    }

    correctMassFractions();
	setIndexes();

}


template<class ThermoType>
multiComponentInhomogeneousMixture<ThermoType>::multiComponentInhomogeneousMixture
(
    const dictionary& thermoDict,
    const fvMesh& mesh
)
:
    combustionMixture(thermoDict, thermoDict.lookup("species"), mesh),
    speciesData_(species_.size()),
    mixture_("mixture", constructSpeciesData(thermoDict)),
    airSpecies_(thermoDict.lookup("airSpecies")),
	airIndexes_(airSpecies_.size()),
    fuelSpecies_(thermoDict.lookup("fuelSpecies")),
	fuelIndexes_(fuelSpecies_.size()),
	mixIndexes_(species_.size() - fuelSpecies_.size() - airSpecies_.size())
{
    correctMassFractions();
	setIndexes();
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class ThermoType>
const ThermoType& multiComponentInhomogeneousMixture<ThermoType>::cellMixture
(
    const label celli
) const
{
    mixture_ = Y_[0][celli]/speciesData_[0].W()*speciesData_[0];

    for (label n=1; n<Y_.size(); n++)
    {
        mixture_ += Y_[n][celli]/speciesData_[n].W()*speciesData_[n];
    }

    return mixture_;
}


template<class ThermoType>
const ThermoType& multiComponentInhomogeneousMixture<ThermoType>::patchFaceMixture
(
    const label patchi,
    const label facei
) const
{
    mixture_ =
        Y_[0].boundaryField()[patchi][facei]
       /speciesData_[0].W()*speciesData_[0];

    for (label n=1; n<Y_.size(); n++)
    {
        mixture_ +=
            Y_[n].boundaryField()[patchi][facei]
           /speciesData_[n].W()*speciesData_[n];
    }

    return mixture_;
}


template<class ThermoType>
const ThermoType& multiComponentInhomogeneousMixture<ThermoType>::cellReactants
(
    const label celli
) const
{

	scalar mixY = 0;

	forAll(airIndexes_, i)
	{
		mixY += Y_[airIndexes_[i]][celli];
	}

	forAll(fuelIndexes_, i)
	{
		mixY += Y_[fuelIndexes_[i]][celli];
	}

	if(mixY < 0.01)
	{
		return cellMixture(celli);
	}


	mixture_ = 	Y_[airIndexes_[0]][celli]
				/(speciesData_[airIndexes_[0]].W()*mixY)*speciesData_[airIndexes_[0]];

	for(label n = 1; n < airIndexes_.size(); n++)
	{
		mixture_ += Y_[airIndexes_[n]][celli]
					/(speciesData_[airIndexes_[n]].W()*mixY)*speciesData_[airIndexes_[n]];
	}
	for(label n = 0; n < fuelIndexes_.size(); n++)
	{
		mixture_ += Y_[fuelIndexes_[n]][celli]
					/(speciesData_[fuelIndexes_[n]].W()*mixY)*speciesData_[fuelIndexes_[n]];
	}

    return mixture_;

}

template<class ThermoType>
const ThermoType& multiComponentInhomogeneousMixture<ThermoType>::patchFaceReactants
(
    const label patchi,
    const label facei
) const
{

	scalar mixY = 0;

	forAll(airIndexes_, i)
	{
		mixY += Y_[airIndexes_[i]].boundaryField()[patchi][facei];
	}

	forAll(fuelIndexes_, i)
	{
		mixY += Y_[fuelIndexes_[i]].boundaryField()[patchi][facei];
	}

/*
	if(mixY < 0.01)
	{
		return patchFaceMixture(patchi, facei);
	}
*/

	mixture_ = 	Y_[airIndexes_[0]].boundaryField()[patchi][facei]
				/(speciesData_[airIndexes_[0]].W()*mixY)*speciesData_[airIndexes_[0]];

	for(label n = 1; n < airIndexes_.size(); n++)
	{
		mixture_ += Y_[airIndexes_[n]].boundaryField()[patchi][facei]
					/(speciesData_[airIndexes_[n]].W()*mixY)*speciesData_[airIndexes_[n]];
	}

	for(label n = 0; n < fuelIndexes_.size(); n++)
	{
		mixture_ += Y_[fuelIndexes_[n]].boundaryField()[patchi][facei]
					/(speciesData_[fuelIndexes_[n]].W()*mixY)*speciesData_[fuelIndexes_[n]];
	}

    return mixture_;

}

template<class ThermoType>
const ThermoType& multiComponentInhomogeneousMixture<ThermoType>::cellProducts
(
    const label celli
) const
{

	scalar mixY = 0;

	forAll(mixIndexes_, i)
	{
		mixY += Y_[mixIndexes_[i]][celli];
	}

	if(mixY < .01)
	{
		return cellReactants(celli);
	}

	mixture_ = Y_[mixIndexes_[0]][celli]/(speciesData_[mixIndexes_[0]].W()*mixY)*speciesData_[mixIndexes_[0]];

	for(label n = 1; n < mixIndexes_.size(); n++)
	{
		mixture_ += Y_[mixIndexes_[n]][celli]/(speciesData_[mixIndexes_[n]].W()*mixY)*speciesData_[mixIndexes_[n]];
	}

	return mixture_;

}

template<class ThermoType>
const ThermoType& multiComponentInhomogeneousMixture<ThermoType>::patchFaceProducts
(
    const label patchi,
    const label facei
) const
{

	scalar mixY = 0;

	forAll(mixIndexes_, i)
	{
		mixY += Y_[mixIndexes_[i]].boundaryField()[patchi][facei];
	}

	if(mixY < .01)
	{
		return patchFaceReactants(patchi, facei);
	}

	mixture_ = 	Y_[mixIndexes_[0]].boundaryField()[patchi][facei]
				/(speciesData_[mixIndexes_[0]].W()*mixY)*speciesData_[mixIndexes_[0]];

	for(label n = 1; n < mixIndexes_.size(); n++)
	{
		mixture_ += Y_[mixIndexes_[n]].boundaryField()[patchi][facei]
					/(speciesData_[mixIndexes_[n]].W()*mixY)*speciesData_[mixIndexes_[n]];
	}

    return mixture_;

}



template<class ThermoType>
void multiComponentInhomogeneousMixture<ThermoType>::read(const dictionary& thermoDict)
{
    forAll(species_, i)
    {
        speciesData_[i] = ThermoType(thermoDict.lookup(species_[i]));
    }
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
