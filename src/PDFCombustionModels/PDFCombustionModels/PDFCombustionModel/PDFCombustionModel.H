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

Class
    Foam::PDFCombustionModel

Description

SourceFiles
    PDFCombustionModel.C

\*---------------------------------------------------------------------------*/

#ifndef PDFCombustionModel_H
#define PDFCombustionModel_H

#include "autoPtr.H"
#include "runTimeSelectionTables.H"
#include "psiReactionThermo.H"

#include "thermoPhysicsTypes.H"
//#include "basicMultiComponentMixture.H"
#include "Time.H"

#include "momentumTransportModel.H"
#include "fluidThermophysicalTransportModel.H"
#include "psiReactionThermophysicalTransportModel.H"
#include "basicSprayCloud.H"
#include "multivariateSurfaceInterpolationScheme.H"
#include "convectionScheme.H"

#include "CombustionModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


/*---------------------------------------------------------------------------*\
                         Class PDFCombustionModel Declaration
\*---------------------------------------------------------------------------*/

class PDFCombustionModel
{

protected:

        // species data
        dictionary dict_;
        const Time& Time_;

private:

        PtrList<volScalarField>& Y_;
        volScalarField& h_;
        const volScalarField& Z_;

        const volScalarField& rho_;
        multivariateSurfaceInterpolationScheme<scalar>::fieldTable& mvFields_;

        const psiReactionThermo& thermo_;
        const compressible::momentumTransportModel& turbulence_;
        const psiReactionThermophysicalTransportModel& thermophysicalTransport_;
        const label inertIndex_;

    // Private Member Functions

        //- Disallow default bitwise copy construct
        PDFCombustionModel(const PDFCombustionModel&);

        //- Disallow default bitwise assignment
        void operator=(const PDFCombustionModel&);

public:

        //- Runtime type information
        TypeName("PDFCombustionModel");

    // Static data members

        declareRunTimeSelectionTable
        (
            autoPtr,
            PDFCombustionModel,
            dictionary,
            (
                dictionary dict,
                const Time& T,
                PtrList<volScalarField>& Y,
                volScalarField& h,
                const volScalarField& Z,
                const volScalarField& rho,
                const psiReactionThermo& thermo,
                const compressible::momentumTransportModel& turbulence,
                const psiReactionThermophysicalTransportModel& thermophysicalTransport,
                multivariateSurfaceInterpolationScheme<scalar>::fieldTable& mvFields,
                label inertIndex
            ),
            (dict, T, Y, h, Z, rho, thermo, turbulence, thermophysicalTransport, mvFields, inertIndex)
        );

    // Constructors

        //- Construct from components
        PDFCombustionModel
        (
            dictionary dict,
            const Time& T,
            PtrList<volScalarField>& Y,
            volScalarField& h,
            const volScalarField& Z,
            const volScalarField& rho,
            const psiReactionThermo& thermo,
            const compressible::momentumTransportModel& turbulence,
            const psiReactionThermophysicalTransportModel& thermophysicalTransport,
            multivariateSurfaceInterpolationScheme<scalar>::fieldTable& mvFields,
            label inertIndex
        );

    // Selectors

        //- Select null constructed
        static autoPtr<PDFCombustionModel> New
        (
            dictionary dict,
            const Time& T,
            PtrList<volScalarField>& Y,
            volScalarField& h,
            const volScalarField& Z,
            const volScalarField& rho,
            const psiReactionThermo& thermo,
            const compressible::momentumTransportModel& turbulence,
            const psiReactionThermophysicalTransportModel& thermophysicalTransport,
            multivariateSurfaceInterpolationScheme<scalar>::fieldTable& mvFields,
            label inertIndex
        );

    //- Destructor
    virtual ~PDFCombustionModel();

    // access

    inline const PtrList<volScalarField>& Y() const
    {
        return Y_;
    }

    inline PtrList<volScalarField>& Y()
    {
        return Y_;
    }

    inline const volScalarField& h() const
    {
        return h_;
    }

    inline volScalarField& h()
    {
        return h_;
    }

    inline const volScalarField& Z() const
    {
        return Z_;
    }

    inline const volScalarField& rho() const
    {
        return rho_;
    }

    inline const psiReactionThermo& thermo() const
    {
        return thermo_;
    }

    inline const compressible::momentumTransportModel& turbulence() const
    {
        return turbulence_;
    }

    inline const psiReactionThermophysicalTransportModel& thermophysicalTransport() const
    {
        return thermophysicalTransport_;
    }

    inline const multivariateSurfaceInterpolationScheme<scalar>::fieldTable& mvFields() const
    {
        return mvFields_;
    }

    inline multivariateSurfaceInterpolationScheme<scalar>::fieldTable& mvFields()
    {
        return mvFields_;
    }

    inline label inertIndex() const
    {
        return inertIndex_;
    }

    // edit

    virtual void correct
    (
        tmp<fv::convectionScheme<scalar>>& mvConvection,
        const surfaceScalarField& phi,
        const basicSprayCloud& spray,
        const volScalarField& DpDt,
        psiReactionThermo& thermo,
        volScalarField& rho,
        volScalarField& h
    ) = 0;

    virtual void updateAverageFields() = 0;

    virtual inline const volScalarField& pdfZ() const = 0;
/*
    virtual void solveChemistry
    (
        CombustionModel<psiReactionThermo>& combustion,
        psiReactionThermo& thermo,
        volScalarField& rho,
        volScalarField& h
    ) = 0;
*/

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
