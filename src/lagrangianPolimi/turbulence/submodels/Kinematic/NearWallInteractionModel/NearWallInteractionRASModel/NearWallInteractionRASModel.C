/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2020 OpenFOAM Foundation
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

#include "NearWallInteractionRASModel.H"
#include "demandDrivenData.H"
#include "momentumTransportModel.H"

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

template<class CloudType>
Foam::tmp<Foam::volScalarField>
Foam::NearWallInteractionRASModel<CloudType>::kModel() const
{
    const objectRegistry& obr = this->owner().mesh();
    const word turbName =
        IOobject::groupName
        (
            momentumTransportModel::typeName,
            this->owner().U().group()
        );

    if (obr.foundObject<momentumTransportModel>(turbName))
    {
        const momentumTransportModel& model =
            obr.lookupObject<momentumTransportModel>(turbName);
        return model.k();
    }
    else
    {
        FatalErrorInFunction
            << "Turbulence model not found in mesh database" << nl
            << "Database objects include: " << obr.sortedToc()
            << abort(FatalError);

        return tmp<volScalarField>(nullptr);
    }
}

template<class CloudType>
Foam::tmp<Foam::FieldField<Foam::fvPatchField, double> >
Foam::NearWallInteractionRASModel<CloudType>::yModel() const
{
    const objectRegistry& obr = this->owner().mesh();
    const word turbName =
        IOobject::groupName
        (
            momentumTransportModel::typeName,
            this->owner().U().group()
        );

    if (obr.foundObject<momentumTransportModel>(turbName))
    {
        const momentumTransportModel& model =
            obr.lookupObject<momentumTransportModel>(turbName);
        return model.y();
    }
    else
    {
        FatalErrorInFunction
            << "Turbulence model not found in mesh database" << nl
            << "Database objects include: " << obr.sortedToc()
            << abort(FatalError);

        return tmp<Foam::FieldField<Foam::fvPatchField, double> >(nullptr);
    }
}

template<class CloudType>
Foam::tmp<Foam::volScalarField>
Foam::NearWallInteractionRASModel<CloudType>::nutModel() const
{
    const objectRegistry& obr = this->owner().mesh();
    const word turbName =
        IOobject::groupName
        (
            momentumTransportModel::typeName,
            this->owner().U().group()
        );

    if (obr.foundObject<momentumTransportModel>(turbName))
    {
        const momentumTransportModel& model =
            obr.lookupObject<momentumTransportModel>(turbName);
        return model.nut();
    }
    else
    {
        FatalErrorInFunction
            << "Turbulence model not found in mesh database" << nl
            << "Database objects include: " << obr.sortedToc()
            << abort(FatalError);

        return tmp<volScalarField>(nullptr);
    }
}

template<class CloudType>
Foam::tmp<Foam::volScalarField>
Foam::NearWallInteractionRASModel<CloudType>::mutModel() const
{
    const objectRegistry& obr = this->owner().mesh();
    const word turbName =
        IOobject::groupName
        (
            momentumTransportModel::typeName,
            this->owner().U().group()
        );

    if (obr.foundObject<momentumTransportModel>(turbName))
    {
        const momentumTransportModel& model =
            obr.lookupObject<momentumTransportModel>(turbName);
        return model.mut();
    }
    else
    {
        FatalErrorInFunction
            << "Turbulence model not found in mesh database" << nl
            << "Database objects include: " << obr.sortedToc()
            << abort(FatalError);

        return tmp<volScalarField>(nullptr);
    }
}

template<class CloudType>
Foam::tmp<Foam::volScalarField>
Foam::NearWallInteractionRASModel<CloudType>::nuModel() const
{
    const objectRegistry& obr = this->owner().mesh();
    const word turbName =
        IOobject::groupName
        (
            momentumTransportModel::typeName,
            this->owner().U().group()
        );

    if (obr.foundObject<momentumTransportModel>(turbName))
    {
        const momentumTransportModel& model =
            obr.lookupObject<momentumTransportModel>(turbName);
        return model.nu();
    }
    else
    {
        FatalErrorInFunction
            << "Turbulence model not found in mesh database" << nl
            << "Database objects include: " << obr.sortedToc()
            << abort(FatalError);

        return tmp<volScalarField>(nullptr);
    }
}

template<class CloudType>
Foam::tmp<Foam::volScalarField>
Foam::NearWallInteractionRASModel<CloudType>::muModel() const
{
    const objectRegistry& obr = this->owner().mesh();
    const word turbName =
        IOobject::groupName
        (
            momentumTransportModel::typeName,
            this->owner().U().group()
        );

    if (obr.foundObject<momentumTransportModel>(turbName))
    {
        const momentumTransportModel& model =
            obr.lookupObject<momentumTransportModel>(turbName);
        return model.mu();
    }
    else
    {
        FatalErrorInFunction
            << "Turbulence model not found in mesh database" << nl
            << "Database objects include: " << obr.sortedToc()
            << abort(FatalError);

        return tmp<volScalarField>(nullptr);
    }
}

template<class CloudType>
Foam::scalar
Foam::NearWallInteractionRASModel<CloudType>::CmuModel() const
{
    const objectRegistry& obr = this->owner().mesh();
    const word turbName =
        IOobject::groupName
        (
            momentumTransportModel::typeName,
            this->owner().U().group()
        );

    if (obr.foundObject<momentumTransportModel>(turbName))
    {
        const momentumTransportModel& model =
            obr.lookupObject<momentumTransportModel>(turbName);
        const dictionary& turbCoeff = model.coeffDict();
        scalar Cmu = turbCoeff.lookup<scalar>("Cmu");
        return Cmu;
    }
    else
    {
        FatalErrorInFunction
            << "Turbulence model not found in mesh database" << nl
            << "Database objects include: " << obr.sortedToc()
            << abort(FatalError);

        return -1;
    }
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::NearWallInteractionRASModel<CloudType>::NearWallInteractionRASModel
(
    const dictionary&,
    CloudType& owner
)
:
    NearWallInteractionModel<CloudType>(owner),
    kPtr_(nullptr),
    ownK_(false),
    yPtr_(nullptr),
    ownY_(false),
    nutPtr_(nullptr),
    ownNut_(false),
    mutPtr_(nullptr),
    ownMut_(false),
    nuPtr_(nullptr),
    ownNu_(false),
    muPtr_(nullptr),
    ownMu_(false),
    ownCmu_(false)
{}


template<class CloudType>
Foam::NearWallInteractionRASModel<CloudType>::NearWallInteractionRASModel
(
    const NearWallInteractionRASModel<CloudType>& dm
)
:
    NearWallInteractionModel<CloudType>(dm),
    kPtr_(dm.kPtr_),
    ownK_(dm.ownK_),
    yPtr_(dm.yPtr_),
    ownY_(dm.ownY_),
    nutPtr_(dm.nutPtr_),
    ownNut_(dm.ownNut_),
    mutPtr_(dm.mutPtr_),
    ownMut_(dm.ownMut_),
    nuPtr_(dm.nuPtr_),
    ownNu_(dm.ownNu_),
    muPtr_(dm.muPtr_),
    ownMu_(dm.ownMu_),
    ownCmu_(dm.ownMu_)

{
    dm.ownK_ = false;
    dm.ownY_ = false;
    dm.ownNut_ = false;
    dm.ownMut_ = false;
    dm.ownNu_ = false;
    dm.ownMu_ = false;
    dm.ownCmu_ = false;
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

template<class CloudType>
Foam::NearWallInteractionRASModel<CloudType>::~NearWallInteractionRASModel()
{
    cacheFields(false);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class CloudType>
void Foam::NearWallInteractionRASModel<CloudType>::cacheFields(const bool store)
{
    if (store)
    {
        tmp<volScalarField> tk = this->kModel();
        if (tk.isTmp())
        {
            kPtr_ = tk.ptr();
            ownK_ = true;
        }
        else
        {
            kPtr_ = &tk();
            ownK_ = false;
        }

        tmp<Foam::FieldField<Foam::fvPatchField, double> > y = this->yModel();
        if (y.isTmp())
        {
            yPtr_ = y.ptr();
            ownY_ = true;
        }
        else
        {
            yPtr_ = &y();
            ownY_ = false;
        }

        tmp<volScalarField> tnut = this->nutModel();
        if (tnut.isTmp())
        {
            nutPtr_ = tnut.ptr();
            ownNut_ = true;
        }
        else
        {
            nutPtr_ = &tnut();
            ownNut_ = false;
        }

        tmp<volScalarField> tmut = this->mutModel();
        if (tmut.isTmp())
        {
            mutPtr_ = tmut.ptr();
            ownMut_ = true;
        }
        else
        {
            mutPtr_ = &tmut();
            ownMut_ = false;
        }

        tmp<volScalarField> tnu = this->nuModel();
        if (tnu.isTmp())
        {
            nuPtr_ = tnu.ptr();
            ownNu_ = true;
        }
        else
        {
            nuPtr_ = &tnu();
            ownNu_ = false;
        }

        tmp<volScalarField> tmu = this->muModel();
        if (tmu.isTmp())
        {
            muPtr_ = tmu.ptr();
            ownMu_ = true;
        }
        else
        {
            muPtr_ = &tmu();
            ownMu_ = false;
        }

        scalar tCmu = this->CmuModel();
        Cmu_ = tCmu;
        ownCmu_ = false;

    }
    else
    {
        if (ownK_ && kPtr_)
        {
            deleteDemandDrivenData(kPtr_);
            ownK_ = false;
        }
        if (ownY_ && yPtr_)
        {
            deleteDemandDrivenData(yPtr_);
            ownY_ = false;
        }
        if (ownNut_ && nutPtr_)
        {
            deleteDemandDrivenData(nutPtr_);
            ownNut_ = false;
        }
        if (ownMut_ && mutPtr_)
        {
            deleteDemandDrivenData(mutPtr_);
            ownMut_ = false;
        }
        if (ownNu_ && nuPtr_)
        {
            deleteDemandDrivenData(nuPtr_);
            ownNu_ = false;
        }
        if (ownMu_ && muPtr_)
        {
            deleteDemandDrivenData(muPtr_);
            ownMu_ = false;
        }
    }
}


template<class CloudType>
void Foam::NearWallInteractionRASModel<CloudType>::write(Ostream& os) const
{
    NearWallInteractionModel<CloudType>::write(os);
    writeEntry(os, "ownK", ownK_);
    writeEntry(os, "ownNut", ownNut_);
    writeEntry(os, "ownMut", ownMut_);
    writeEntry(os, "ownNu", ownNu_);
    writeEntry(os, "ownMu", ownMu_);
    writeEntry(os, "ownY", ownY_);

}


// ************************************************************************* //
