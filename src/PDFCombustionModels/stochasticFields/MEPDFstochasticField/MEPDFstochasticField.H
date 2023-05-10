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
    Foam::MEPDFstochasticField

Description

SourceFiles
    MEPDFstochasticField.C

\*---------------------------------------------------------------------------*/

#ifndef MEPDFstochasticField_H
#define MEPDFstochasticField_H

#include "autoPtr.H"
#include "runTimeSelectionTables.H"
#include "psiReactionThermo.H"

#include "thermoPhysicsTypes.H"
//#include "basicMultiComponentMixture.H"
#include "Time.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


/*---------------------------------------------------------------------------*\
                         Class MEPDFstochasticField Declaration
\*---------------------------------------------------------------------------*/

class MEPDFstochasticField
{

protected:

private:

        // species data

        label fieldIndex_;

        const psiReactionThermo& thermo_;
        const PtrList<gasHThermoPhysics>& gasProperties_;
        const fvMesh& mesh_;

        volScalarField pMEPDF_;
        PtrList<volScalarField> MEPDFY_;
        PtrList<volScalarField> pMEPDFY_;

        volScalarField pMEPDFZ_;
        volScalarField MEPDFZ_;

        volScalarField MEPDFT_;
        volScalarField MEPDFCp_;

        volScalarField pMEPDFh_;
        volScalarField MEPDFh_;

        volScalarField MEPDFrho_;

        PtrList<volScalarField> MEPDFRR_;
        volScalarField MEPDFQ_;

    // Private Member Functions

        //- Disallow default bitwise copy construct
        MEPDFstochasticField(const MEPDFstochasticField&);

        //- Disallow default bitwise assignment
        void operator=(const MEPDFstochasticField&);

        void initialize();
        void initializeThermo();
        wordList MEPDFhBoundaryTypes();

public:

        //- Runtime type information
        TypeName("MEPDFstochasticField");

        declareRunTimeSelectionTable
        (
            autoPtr,
            MEPDFstochasticField,
            dictionary,
            (
                const psiReactionThermo& thermo, const PtrList<gasHThermoPhysics>& gasProperties, label nField
            ),
            (thermo, gasProperties, nField)
        );

    // Constructors

        //- Construct from components
        MEPDFstochasticField
        (
            const psiReactionThermo& thermo,
            const PtrList<gasHThermoPhysics>& gasProperties,
            label nField
        );

    // Selectors

    //- Destructor
    virtual ~MEPDFstochasticField();


    // member functions

    // access


    inline const volScalarField& p() const
    {
        return pMEPDF_;
    }

    inline volScalarField& p()
    {
        return pMEPDF_;
    }

    inline const PtrList<volScalarField>& Y() const
    {
        return MEPDFY_;
    }

    inline PtrList<volScalarField>& Y()
    {
        return MEPDFY_;
    }

    inline const PtrList<volScalarField>& pY() const
    {
        return pMEPDFY_;
    }

    inline PtrList<volScalarField>& pY()
    {
        return pMEPDFY_;
    }

    inline const volScalarField& Z() const
    {
        return MEPDFZ_;
    }

    inline volScalarField& Z()
    {
        return MEPDFZ_;
    }

    inline const volScalarField& pZ() const
    {
        return pMEPDFZ_;
    }

    inline volScalarField& pZ()
    {
        return pMEPDFZ_;
    }


    inline const volScalarField& h() const
    {
        return MEPDFh_;
    }

    inline volScalarField& h()
    {
        return MEPDFh_;
    }

    inline const volScalarField& ph() const
    {
        return pMEPDFh_;
    }

    inline volScalarField& ph()
    {
        return pMEPDFh_;
    }

    inline const volScalarField& T() const
    {
        return MEPDFT_;
    }

    inline volScalarField& T()
    {
        return MEPDFT_;
    }


    inline const volScalarField& rho() const
    {
        return MEPDFrho_;
    }

    inline volScalarField& rho()
    {
        return MEPDFrho_;
    }

    inline const volScalarField& Cp() const
    {
        return MEPDFCp_;
    }

    inline const PtrList<volScalarField>& RR() const
    {
        return MEPDFRR_;
    }

    inline PtrList<volScalarField>& RR()
    {
        return MEPDFRR_;
    }

    inline const volScalarField& Q() const
    {
        return MEPDFQ_;
    }

    inline volScalarField& Q()
    {
        return MEPDFQ_;
    }

    // update

    void correctThermo();

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
