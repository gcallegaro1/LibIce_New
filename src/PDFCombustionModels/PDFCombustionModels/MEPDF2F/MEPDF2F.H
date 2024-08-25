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
    Foam::MEPDF2F

Description

SourceFiles
    MEPDF2F.C

\*---------------------------------------------------------------------------*/

#ifndef MEPDF2F_H
#define MEPDF2F_H

#include "autoPtr.H"
#include "runTimeSelectionTables.H"
#include "psiReactionThermo.H"

#include "thermoPhysicsTypes.H"
//#include "basicMultiComponentMixture.H"
#include "Time.H"
#include "PDFCombustionModel.H"
#include "MEPDFstochasticField.H"
#include "BasicChemistryModel.H"
#include "multivariateSurfaceInterpolationScheme.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


/*---------------------------------------------------------------------------*\
                         Class MEPDF2F Declaration
\*---------------------------------------------------------------------------*/

class MEPDF2F
:
    public PDFCombustionModel
{

protected:


private:

        static const label nMEPDFFields;
        static const scalar coeffsMEPDF[2];

        PtrList<MEPDFstochasticField> MEPDFFields_;
        dictionary MEPDFDict_;
        label sprayField_;
        scalar Cphi_;
        scalar minpMEPDF_;
        scalar minYMixing_;
        scalar Cbvar_;
        dimensionedScalar Sct_;
        scalar TFuel_;
        PtrList<gasHThermoPhysics> gasProperties_;
        scalar CbLim_;

        label nVarMixIter_;

        volScalarField MEPDFZ_;
        volScalarField MEPDFZ2_;

        Switch includeSpray_;
        Switch includeSprayEvaporation_;


        autoPtr<BasicChemistryModel<psiReactionThermo>> chemistryPtr_;

        BasicChemistryModel<psiReactionThermo>& chemistry_;

        Switch verbose_;

        scalar minYBa_;

        scalar minDTBa_;

        multivariateSurfaceInterpolationScheme<scalar>::fieldTable MEPDFfields_;

        Switch computeBA_;

        wordList excludeZoneNames_;

    // Private Member Functions

        //- Disallow default bitwise copy construct
        MEPDF2F(const MEPDF2F&);

        //- Disallow default bitwise assignment
        void operator=(const MEPDF2F&);

        void initializeFields();

public:

        //- Runtime type information
        TypeName("MEPDF2F");

    // Constructors

        //- Construct from components
        MEPDF2F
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


    //- Destructor
    virtual ~MEPDF2F();

    // access
    inline PtrList<MEPDFstochasticField>& MEPDFFields()
    {
        return MEPDFFields_;
    }

    inline const PtrList<MEPDFstochasticField>& MEPDFFields() const
    {
        return MEPDFFields_;
    }

    inline const volScalarField& pdfZ() const
    {
        return MEPDFZ_;
    }

    // edit
    void correct
    (
        tmp<fv::convectionScheme<scalar>>& mvConvection,
        const surfaceScalarField& phi,
        const basicSprayCloud& spray,
        const volScalarField& DpDt,
        psiReactionThermo& thermo,
        volScalarField& rho,
        volScalarField& h
    );

    void updateAverageFields();

    void correctThermo();

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
