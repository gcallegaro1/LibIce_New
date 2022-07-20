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
    WiebeY

DESCRIPTION


C++
    listOfSourceFiles
        WiebeY.C
    endListOfSourceFiles

AUTHOR


NOTES

*/
// ------------------------------------------------------------------------- //

#ifndef WiebeY_H
#define WiebeY_H

#include "heatRelease.H"

#include "simplePipe.H"
#include "transferPipe.H"
#include "OFstream.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class WiebeY Declaration
\*---------------------------------------------------------------------------*/


class WiebeY
:
    public heatRelease
{

private:

    // Private data
    dictionary coeffsDict_;

    //- cylinder cells name
    word cellZoneName_;

    //-
    scalar thetaStart_;
    scalar thetaEnd_;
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
    TypeName("WiebeY");

    // Constructors

        //- Construct from components
        WiebeY
        (
            const dictionary& dict,
            const psiReactionThermo& ct,
            const engineTime& engineDB,
            const scalar& stoichiometricMixtureFraction
        );

    // Destructor

        ~WiebeY();

    // Member Functions

        virtual void setIgnitionTime(const scalar ts);

        virtual void unsetIgnition()
        {
            //tStart_ = GREAT;
        }

        scalar combustionDuration() const
        {
            return 0;
        }       
        
    //- calculate the soot distribution
        void update(const PtrList<gasHThermoPhysics>& thermoData);
        bool ignitionTime() const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
