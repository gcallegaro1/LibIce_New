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

Class
    Foam::EffervescentBreakupModel

Description
    Templated Effervescent break-up model class

SourceFiles
    Effervescent BreakupModel.C
    Effervescent BreakupModelNew.C

\*---------------------------------------------------------------------------*/

#ifndef EffervescentBreakupModel_H
#define EffervescentBreakupModel_H

#include "IOdictionary.H"
#include "autoPtr.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                       Class BreakupModel Declaration
\*---------------------------------------------------------------------------*/

template<class CloudType>
class EffervescentBreakupModel
		:
				public CloudSubModelBase<CloudType>
{

protected:

	// Protected data




public:

	//- Runtime type information
	TypeName("effervescentBreakupModel");

	//- Declare runtime constructor selection table
	declareRunTimeSelectionTable
	(
		autoPtr,
        EffervescentBreakupModel,
		dictionary,
		(
		    const dictionary& dict,
			CloudType& owner
        ),
        (dict, owner)
	);

	// Constructors

	//- Construct null from owner
	EffervescentBreakupModel(CloudType& owner);

	//- Construct from dictionary
	EffervescentBreakupModel
	(
        const dictionary& dict,
        CloudType& owner,
        const word& type
	);

	//- Construct copy
	EffervescentBreakupModel(const EffervescentBreakupModel<CloudType>& bum);

	//- Construct and return a clone
	virtual autoPtr<EffervescentBreakupModel<CloudType>> clone() const = 0;


	//- Destructor
	virtual ~EffervescentBreakupModel();


	//- Selector
	static autoPtr<EffervescentBreakupModel<CloudType>> New
	(
        const dictionary& dict,
        CloudType& owner
	);


	// Access


	// Member Functions

	//- Update the parcel properties and return true if a child parcel
	//  should be added
	virtual bool update
	(
        const scalar dt,
        scalar& d,
        scalar& tcEb,
        scalar& nParticle,
        const scalar d0,
        const scalar rho,
        const scalar mu,
        const scalar sigma,
        vector& U,
        const scalar rhoc,
        const scalar muc,
        const scalar& injectorDiameter,
        const scalar pAmbient,
        Random& rndGen,
        const scalar rhoAmbient,
        const scalar muAmbient,
        const scalar Usound,
        scalar& Ri,
		vector& Ur,
		scalar& kbt,
		scalar& Vo,
		const scalar pSatu,
		const scalar rhoGi,
		const scalar rhoGo,
		const scalar eta0,
		scalar& Ro
	) = 0;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#define makeEffervescentBreakupModel(CloudType)                                \
		\
		typedef Foam::CloudType::sprayCloudType sprayCloudType;                    \
		defineNamedTemplateTypeNameAndDebug                                        \
		(                                                                          \
				Foam::EffervescentBreakupModel<sprayCloudType>,                        \
				0                                                                      \
		);                                                                         \
		\
		namespace Foam                                                             \
		{                                                                          \
			defineTemplateRunTimeSelectionTable                                    \
			(                                                                      \
					EffervescentBreakupModel<sprayCloudType>,                      \
					dictionary                                                         \
			);                                                                     \
		}


#define makeEffervescentBreakupModelType(SS, CloudType)                        \
		\
		typedef Foam::CloudType::sprayCloudType sprayCloudType;                    \
		defineNamedTemplateTypeNameAndDebug(Foam::SS<sprayCloudType>, 0);          \
		\
		Foam::EffervescentBreakupModel<sprayCloudType>::                           \
		adddictionaryConstructorToTable<Foam::SS<sprayCloudType>>              \
		add##SS##CloudType##sprayCloudType##ConstructorToTable_;


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
#include "EffervescentBreakupModel.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
