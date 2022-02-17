/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2018 OpenFOAM Foundation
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

#include "SinglePhaseMultiComponentMixture.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

template<class CloudType>
void Foam::SinglePhaseMultiComponentMixture<CloudType>::constructIds()
{
    forAll(this->phaseProps(), phaseI)
    {
        switch (this->phaseProps()[phaseI].phase())
        {
            case phaseProperties::GAS:
            {
                idGas_ = phaseI;
                Info << "Phase" << phaseI << " is gas" << endl;
                break;
            }
            case phaseProperties::LIQUID:
            {
                idLiquid_ = phaseI;
                Info << "Phase" << phaseI << " is liquid" << endl;
                break;
            }
            case phaseProperties::SOLID:
            {
                idSolid_ = phaseI;
                Info << "Phase" << phaseI << " is solid" << endl;
                break;
            }
            default:
            {
                FatalErrorInFunction
                    << "Unknown phase enumeration" << nl << abort(FatalError);
            }
        }
    }

    if ((idGas_ > 0 && idLiquid_ > 0)||(idGas_ > 0 && idSolid_ > 0)||(idLiquid_ > 0 && idSolid_ > 0))
    {
        FatalErrorInFunction
            << "the same phase shold be used in phase list:" << nl
            << this->phaseTypes() << exit(FatalError);
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::SinglePhaseMultiComponentMixture<CloudType>::SinglePhaseMultiComponentMixture
(
    const dictionary& dict,
    CloudType& owner
)
:
    CompositionModel<CloudType>(dict, owner, typeName),
    idGas_(-1),
    idLiquid_(-1),
    idSolid_(-1),
    phaseId_(0)
{
    constructIds();
}


template<class CloudType>
Foam::SinglePhaseMultiComponentMixture<CloudType>::SinglePhaseMultiComponentMixture
(
    const SinglePhaseMultiComponentMixture<CloudType>& cm
)
:
    CompositionModel<CloudType>(cm),
    idGas_(cm.idGas_),
    idLiquid_(cm.idLiquid_),
    idSolid_(cm.idSolid_),
    phaseId_(cm.phaseId_)
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

template<class CloudType>
Foam::SinglePhaseMultiComponentMixture<CloudType>::~SinglePhaseMultiComponentMixture()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class CloudType>
const Foam::scalarField&
Foam::SinglePhaseMultiComponentMixture<CloudType>::YMixture0() const
{
    const label phaseI = phaseId();
    return this->phaseProps()[phaseI].Y();
}


template<class CloudType>
Foam::label Foam::SinglePhaseMultiComponentMixture<CloudType>::idGas() const
{
    return idGas_;
}


template<class CloudType>
Foam::label Foam::SinglePhaseMultiComponentMixture<CloudType>::idLiquid() const
{
    return idLiquid_;
}


template<class CloudType>
Foam::label Foam::SinglePhaseMultiComponentMixture<CloudType>::idSolid() const
{
    return idSolid_;
}

template<class CloudType>
Foam::label Foam::SinglePhaseMultiComponentMixture<CloudType>::phaseId() const
{
    return phaseId_;
}

template<class CloudType>
void Foam::SinglePhaseMultiComponentMixture<CloudType>::setPhaseId (const label phaseI)
{
    phaseId_ = phaseI;
}
// ************************************************************************* //
