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
    WiebeQ

DESCRIPTION


C++
    listOfSourceFiles
        WiebeQ.C
    endListOfSourceFiles

AUTHOR


NOTES

*/
// ------------------------------------------------------------------------- //

#ifndef WiebeQ_H
#define WiebeQ_H

#include "heatRelease.H"

#include "simplePipe.H"
#include "transferPipe.H"
#include "OFstream.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class WiebeQ Declaration
\*---------------------------------------------------------------------------*/


class WiebeQ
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

    //-
    fileName pathFileName_;

    //-
    OFstream WiebeSummary_;


public:

    //- Runtime type information
    TypeName("WiebeQ");

    // Constructors

        //- Construct from components
        WiebeQ
        (
            const dictionary& dict,
            const psiReactionThermo& ct,
            const engineTime& engineDB,
            const scalar& stoichiometricMixtureFraction
        );

    // Destructor

        ~WiebeQ();

    // Member Functions

        virtual void setIgnitionTime(const scalar ts)
        {
            //tStart_ = ts;
        }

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
