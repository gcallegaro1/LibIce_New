// The FOAM Project // File: lateralValves.H
/*
-------------------------------------------------------------------------------
 =========         | Class Interface
 \\      /         |
  \\    /          | Name:   lateralValves
   \\  /           | Family: engine
    \\/            |
    F ield         | FOAM version: 2.3
    O peration     |
    A and          | Copyright (C) 1991-2004 Nabla Ltd.
    M anipulation  |          All Rights Reserved.
-------------------------------------------------------------------------------
CLASS
    WiebeYCCV

DESCRIPTION


C++
    listOfSourceFiles
        WiebeYCCV.C
    endListOfSourceFiles

AUTHOR


NOTES

*/
// ------------------------------------------------------------------------- //

#ifndef WiebeYCCV_H
#define WiebeYCCV_H

#include "heatRelease.H"

#include "simplePipe.H"
#include "transferPipe.H"
#include "OFstream.H"
#include "Random.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class WiebeYCCV Declaration
\*---------------------------------------------------------------------------*/


class WiebeYCCV
:
    public heatRelease
{

private:

    // Private data
    dictionary coeffsDict_;

    Random rndGen_;

    //- cylinder cells name
    word cellZoneName_;

    //-
    scalar tStart_;
    scalar dtComb_;
    scalar deltaDTComb_;
    scalar cycleDtComb_;
    scalar a_;
    scalar m_;

    //-
    scalar AFRatio_;
    //-
    scalar fuelHi_;
    //-
    scalar combEff_;

    //
    scalar fuelMass0_;
    scalar airMass0_;

    //-
    fileName pathFileName_;

    //-
    OFstream WiebeSummary_;
    


public:

    //- Runtime type information
    TypeName("WiebeYCCV");

    // Constructors

        //- Construct from components
        WiebeYCCV
        (
            const dictionary& dict,
            const psiReactionThermo& ct,
            const engineTime& engineDB,
            const scalar& stoichiometricMixtureFraction
        );

    // Destructor

        ~WiebeYCCV();

    // Member Functions

        virtual void setIgnitionTime(const scalar ts);

        virtual void unsetIgnition()
        {
            tStart_ = GREAT;
        }

        virtual scalar combustionDuration() const;
        
    //- calculate the soot distribution
        void update(const PtrList<gasHThermoPhysics>& thermoData);

};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
