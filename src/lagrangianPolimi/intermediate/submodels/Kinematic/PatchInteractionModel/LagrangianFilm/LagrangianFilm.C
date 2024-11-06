/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2019 OpenFOAM Foundation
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

#include "LagrangianFilm.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::LagrangianFilm<CloudType>::LagrangianFilm
(
    const dictionary& dict,
    CloudType& cloud
)
:
    PatchInteractionModel<CloudType>(dict, cloud, typeName),
    thermo_
    (
        this->owner().db().objectRegistry::template lookupObject<SLGThermo>("SLGThermo")
    ),
    massImpRatePtr_(nullptr),
    momImpRatePtr_(nullptr),
    thermImpRatePtr_(nullptr),
    oldMassImpRatePtr_(nullptr),
    oldMomImpRatePtr_(nullptr),
    oldThermImpRatePtr_(nullptr),
    heightPtr_(nullptr),
    momentum_(this->coeffDict().template lookup<bool>("filmMomentum")),
    excludedPatches_(this->coeffDict().template lookup<wordList>("patchToExclude"))

{
    setRatePtr();
}


template<class CloudType>
Foam::LagrangianFilm<CloudType>::LagrangianFilm(const LagrangianFilm<CloudType>& pim)
:
    PatchInteractionModel<CloudType>(pim),
    thermo_(pim.thermo_),
    massImpRatePtr_(nullptr),
    momImpRatePtr_(nullptr),
    thermImpRatePtr_(nullptr),
    oldMassImpRatePtr_(nullptr),
    oldMomImpRatePtr_(nullptr),
    oldThermImpRatePtr_(nullptr),
    heightPtr_(nullptr),
    momentum_(pim.momentum_),
    excludedPatches_(pim.excludedPatches_)

{
    setRatePtr();
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

template<class CloudType>
Foam::LagrangianFilm<CloudType>::~LagrangianFilm()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class CloudType>
Foam::volScalarField& Foam::LagrangianFilm<CloudType>::massImpingementRate()
{
    if (!massImpRatePtr_.valid())
    {
        const fvMesh& mesh = this->owner().mesh();

        massImpRatePtr_.reset
        (
            new volScalarField
            (
                IOobject
                (
                    this->owner().name() + ":massImpingementRate",
                    mesh.time().timeName(),
                    mesh,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedScalar(dimMass/(dimArea*dimTime), 0)
            )
        );
    }

    return massImpRatePtr_();
}


template<class CloudType>
Foam::volVectorField& Foam::LagrangianFilm<CloudType>::momentumImpingementRate()
{
    if (!momImpRatePtr_.valid())
    {
        const fvMesh& mesh = this->owner().mesh();

        momImpRatePtr_.reset
        (
            new volVectorField
            (
                IOobject
                (
                    this->owner().name() + ":momentumImpingementRate",
                    mesh.time().timeName(),
                    mesh,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedVector(dimVelocity*dimMass/(dimArea*dimTime), vector::zero)
            )
        );
    }

    return momImpRatePtr_();
}


template<class CloudType>
Foam::volScalarField& Foam::LagrangianFilm<CloudType>::thermalImpingementRate()
{
    if (!thermImpRatePtr_.valid())
    {
        const fvMesh& mesh = this->owner().mesh();

        thermImpRatePtr_.reset
        (
            new volScalarField
            (
                IOobject
                (
                    this->owner().name() + ":thermalImpingementRate",
                    mesh.time().timeName(),
                    mesh,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedScalar(dimEnergy*dimMass/(dimArea*dimTime), 0)
            )
        );
    }

    return thermImpRatePtr_();
}

template<class CloudType>
Foam::volScalarField& Foam::LagrangianFilm<CloudType>::oldMassImpingementRate()
{
    if (!oldMassImpRatePtr_.valid())
    {
        const fvMesh& mesh = this->owner().mesh();

        oldMassImpRatePtr_.reset
        (
            new volScalarField
            (
                IOobject
                (
                    this->owner().name() + ":oldMassImpingementRate",
                    mesh.time().timeName(),
                    mesh,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedScalar(dimMass/(dimArea*dimTime), 0)
            )
        );
    }

    return oldMassImpRatePtr_();
}


template<class CloudType>
Foam::volVectorField& Foam::LagrangianFilm<CloudType>::oldMomentumImpingementRate()
{
    if (!oldMomImpRatePtr_.valid())
    {
        const fvMesh& mesh = this->owner().mesh();

        oldMomImpRatePtr_.reset
        (
            new volVectorField
            (
                IOobject
                (
                    this->owner().name() + ":oldMomentumImpingementRate",
                    mesh.time().timeName(),
                    mesh,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedVector(dimVelocity*dimMass/(dimArea*dimTime), vector::zero)
            )
        );
    }

    return oldMomImpRatePtr_();
}


template<class CloudType>
Foam::volScalarField& Foam::LagrangianFilm<CloudType>::oldThermalImpingementRate()
{
    if (!oldThermImpRatePtr_.valid())
    {
        const fvMesh& mesh = this->owner().mesh();

        oldThermImpRatePtr_.reset
        (
            new volScalarField
            (
                IOobject
                (
                    this->owner().name() + ":oldThermalImpingementRate",
                    mesh.time().timeName(),
                    mesh,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedScalar(dimEnergy*dimMass/(dimArea*dimTime), 0)
            )
        );
    }

    return oldThermImpRatePtr_();
}

template<class CloudType>
Foam::volScalarField& Foam::LagrangianFilm<CloudType>::filmHeight()
{
    if (!heightPtr_.valid())
    {
        const fvMesh& mesh = this->owner().mesh();

        heightPtr_.reset
        (
            new volScalarField
            (
                IOobject
                (
                    this->owner().name() + ":filmHeight",
                    mesh.time().timeName(),
                    mesh,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedScalar(dimLength, 0)
            )
        );
    }

    return heightPtr_();
}

template<class CloudType>
void Foam::LagrangianFilm<CloudType>::setRatePtr()
{

    Info << "SET RATE PTR" << endl;

    if (!massImpRatePtr_.valid())
    {
        const fvMesh& mesh = this->owner().mesh();

        massImpRatePtr_.reset
        (
            new volScalarField
            (
                IOobject
                (
                    this->owner().name() + ":massImpingementRate",
                    mesh.time().timeName(),
                    mesh,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedScalar(dimMass/(dimArea*dimTime), 0)
            )
        );
    }

    if (!momImpRatePtr_.valid())
    {
        const fvMesh& mesh = this->owner().mesh();

        momImpRatePtr_.reset
        (
            new volVectorField
            (
                IOobject
                (
                    this->owner().name() + ":momentumImpingementRate",
                    mesh.time().timeName(),
                    mesh,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedVector(dimVelocity*dimMass/(dimArea*dimTime), vector::zero)
            )
        );
    }

    if (!thermImpRatePtr_.valid())
    {
        const fvMesh& mesh = this->owner().mesh();

        thermImpRatePtr_.reset
        (
            new volScalarField
            (
                IOobject
                (
                    this->owner().name() + ":thermalImpingementRate",
                    mesh.time().timeName(),
                    mesh,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedScalar(dimEnergy*dimMass/(dimArea*dimTime), 0)
            )
        );
    }
    
    if (!oldMassImpRatePtr_.valid())
    {
        const fvMesh& mesh = this->owner().mesh();

        oldMassImpRatePtr_.reset
        (
            new volScalarField
            (
                IOobject
                (
                    this->owner().name() + ":oldMassImpingementRate",
                    mesh.time().timeName(),
                    mesh,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedScalar(dimMass/(dimArea*dimTime), 0)
            )
        );
    }
    if (!oldMomImpRatePtr_.valid())
    {
        const fvMesh& mesh = this->owner().mesh();

        oldMomImpRatePtr_.reset
        (
            new volVectorField
            (
                IOobject
                (
                    this->owner().name() + ":oldMomentumImpingementRate",
                    mesh.time().timeName(),
                    mesh,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedVector(dimVelocity*dimMass/(dimArea*dimTime), vector::zero)
            )
        );
    }
    if (!oldThermImpRatePtr_.valid())
    {
        const fvMesh& mesh = this->owner().mesh();

        oldThermImpRatePtr_.reset
        (
            new volScalarField
            (
                IOobject
                (
                    this->owner().name() + ":oldThermalImpingementRate",
                    mesh.time().timeName(),
                    mesh,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedScalar(dimEnergy*dimMass/(dimArea*dimTime), 0)
            )
        );
    }

    if (!heightPtr_.valid())
    {
        const fvMesh& mesh = this->owner().mesh();

        heightPtr_.reset
        (
            new volScalarField
            (
                IOobject
                (
                    this->owner().name() + ":filmHeight",
                    mesh.time().timeName(),
                    mesh,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedScalar(dimLength, 0)
            )
        );
    }

}



template<class CloudType>
bool Foam::LagrangianFilm<CloudType>::resetSourceTerms
(
)
{
	if (sum(massImpingementRate().boundaryFieldRef()) != 0)
	{
		oldMassImpingementRate().boundaryFieldRef() = massImpingementRate().boundaryFieldRef();
		oldMomentumImpingementRate().boundaryFieldRef() = momentumImpingementRate().boundaryFieldRef();
		oldThermalImpingementRate().boundaryFieldRef() = thermalImpingementRate().boundaryFieldRef();
	}
	else
	{
		oldMassImpingementRate().boundaryFieldRef() = 0.0;
		oldMomentumImpingementRate().boundaryFieldRef() = vector::zero;
		oldThermalImpingementRate().boundaryFieldRef() = 0.0;
	}
	if (sum(filmHeight().boundaryFieldRef()) == 0)
	{
		filmHeight().boundaryFieldRef() = 0.0;
	}
	massImpingementRate().boundaryFieldRef() = 0.0;
	momentumImpingementRate().boundaryFieldRef() = vector::zero;
	thermalImpingementRate().boundaryFieldRef() = 0.0;
	
    return true;
}

template<class CloudType>
bool Foam::LagrangianFilm<CloudType>::changeCellFilmCorrection 
(
    typename CloudType::parcelType& p,
    const scalar pIOld,
    const scalar fIOld
)
{
    scalar magSf = this->owner().mesh().magSf().boundaryField()[p.pI()][p.fI()];
	scalar magSfOld = this->owner().mesh().magSf().boundaryField()[pIOld][fIOld];
    scalar dm = p.mass()*p.nParticle();
 
	const liquidMixtureProperties& liquids_ = thermo_.liquids();
	const scalar& pc = thermo_.thermo().p()[p.cell()];
	const scalar rhol = liquids_.properties()[0].rho(pc,p.T());	
	 
	filmHeight().boundaryFieldRef()[pIOld][fIOld] -= dm/(rhol*magSfOld);
	
	filmHeight().boundaryFieldRef()[p.pI()][p.fI()] += dm/(rhol*magSf);
	return true;
}

template<class CloudType>
bool Foam::LagrangianFilm<CloudType>::correctFilmHeight 
(
    const scalar pI,
    const scalar fI,
	const scalar dhFilm
)
{
    scalar magSf = this->owner().mesh().magSf().boundaryField()[pI][fI];
    filmHeight().boundaryFieldRef()[pI][fI] -= dhFilm/magSf;    
    if (filmHeight().boundaryFieldRef()[pI][fI] < ROOTVSMALL)
    {
    	filmHeight().boundaryFieldRef()[pI][fI] = ROOTVSMALL;	
    }
    return true;
    
}

template<class CloudType>
bool Foam::LagrangianFilm<CloudType>::correct
(
    typename CloudType::parcelType& p,
    const polyPatch& pp,
    bool& keepParticle
)
{
    if (isA<wallPolyPatch>(pp))
    {
        bool patchExcluted_ = false;
        forAll(excludedPatches_,patchName)
        {
            if (pp.name() == excludedPatches_[patchName])
            {
                patchExcluted_ = true;
                vector& U = p.U();

                keepParticle = true;
                p.active() = true;

                vector nw;
                vector Up;

                this->owner().patchData(p, pp, nw, Up);

                // Calculate motion relative to patch velocity
                U -= Up;

                scalar Un = U & nw;

                if (Un > 0.0)
                {
                    U -= 2.0*Un*nw;
                }

                // Return velocity to global space
                U += Up;

                WarningIn("Parcels should make film but patch " + pp.name() + " excluted from dict") <<  endl;

                break;
            }
        }
        
        if(!patchExcluted_)
        {
            vector& U = p.U();
            const vector UImp = p.U();
            p.impactTime() = this->owner().mesh().time().timeIndex();
            keepParticle = true;
            
            //Include film momentum
            if (momentum_)
            {
                p.active() = true;
            }
            else
            {
                p.active() = false;
            }

            p.film() = true;
            p.cellFilm() = p.cell();
            U = Zero;
            
            // Write film source terms
            scalar dm = p.mass()*p.nParticle();
            label pI = pp.index();
            label fI = pp.whichFace(p.face());
            scalar magSf = this->owner().mesh().magSf().boundaryField()[pI][fI]; 
            
            const liquidMixtureProperties& liquids_ = thermo_.liquids();
            const scalar& pc = thermo_.thermo().p()[p.cell()];
            const scalar hImp = p.hs(); //liquids_.properties()[0].Hs(pc,p.T());
            const scalar rhol = liquids_.properties()[0].rho(pc,p.T());	   
            // Already a film parcel, just update the film height, no source terms since no impingement
            if (p.pI() != -1)
            {
                scalar magSfOld = this->owner().mesh().magSf().boundaryField()[p.pI()][p.fI()];
                
                filmHeight().boundaryFieldRef()[p.pI()][p.fI()] -= dm/(rhol*magSfOld);
                
                filmHeight().boundaryFieldRef()[pI][fI] += dm/(rhol*magSf);
                
                p.fI() = fI;
                
                p.pI() = pI;
            }
            // New film parcel, update the film height, add source terms 
            else
            {
                p.fI() = fI;
                p.pI() = pI;

                scalar deltaT = this->owner().mesh().time().deltaTValue();
                
                massImpingementRate().boundaryFieldRef()[pI][fI] += dm/(magSf*deltaT);
                
                momentumImpingementRate().boundaryFieldRef()[pI][fI] += UImp*dm/(magSf*deltaT);
                
                thermalImpingementRate().boundaryFieldRef()[pI][fI] += hImp*dm/(magSf*deltaT);
                
                filmHeight().boundaryFieldRef()[pI][fI] += dm/(rhol*magSf);
            }
        }

        return true;
    }
    return false;
}





// ************************************************************************* //
