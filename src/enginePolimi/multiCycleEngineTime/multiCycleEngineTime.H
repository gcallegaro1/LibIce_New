/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright held by original author
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM; if not, write to the Free Software Foundation,
    Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA

Class
    multiCycleEngineTime

Description

    Class to handle multi-cycle simulation of four stroke engines.

Author

SourceFiles
    multiCycleEngineTime.C

\*---------------------------------------------------------------------------*/

#ifndef multiCycleEngineTime_H
#define multiCycleEngineTime_H

#include "IOdictionary.H"
#include "engineTime.H"
#include "crankConRod.H"

#include "scalarField.H"
#include "engineTopoChangerMesh.H"
#include "IFstream.H"
#include "OFstream.H"

#include <math.h>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


/*---------------------------------------------------------------------------*\
                           Class multiCycleEngineTime Declaration
\*---------------------------------------------------------------------------*/

class multiCycleEngineTime
:
    public crankConRod
{
    // Private data


        //IO data

        //  number of cycles to be simulated
        label nCycles_;

        // name of the meshes to be used for multi-cycle simulation
//        wordList meshNames_;

        // start time for each used mesh in the cycle
        scalarField startTimes_;

        // start time for each used mesh in the cycle
        scalarField endTimes_;

        // time-step to be used
        scalarField multiCycleDeltaT_;

        // time interval for writing output
        scalarField writeIntervals_;


    // Other variables

        // start time
        scalar startTime_;

        // start time
        scalar endTime_;

        // current simulation crank angle, set to zero at startTime
        scalar curTheta_;

        //
        label curCycle_;

        //
        word cylinderOutputZone_;

        //
        wordList averageDataOutput_;

        //
        wordList massFlowPatches_;

        //
        label meshIndex_;

        //
        scalar thetaCycle_;

        //
        label nMeshes_;

        //
        label initialMeshIndex_;

        //
        scalar thetaOutput_;

        //
        scalar deltaThetaOutput_;

        //
        List<List<OFstream*> > averageDOFiles_;

        //
        List<List<OFstream*> > massFlowFiles_;

    // Private Member Functions

        //- Disallow default bitwise copy construct
        multiCycleEngineTime(const multiCycleEngineTime&);

        //- Disallow default bitwise assignment
        void operator=(const multiCycleEngineTime&);


public:

    // Constructors

        //- Construct from objectRegistry arguments
        multiCycleEngineTime
        (
            const dictionary multiCycleDict,
            const word& name,
            const fileName& rootPath,
            const fileName& caseName,
            const fileName& systemName = "system",
            const fileName& constantName = "constant",
            const fileName& dictName = "engineGeometry"
        );

    // Destructor

        virtual ~multiCycleEngineTime()
        {}


    // Member Functions

        // Access

        const label& nCycles() const
        {
            return nCycles_;
        }

//       const wordList& meshNames() const
//        {
//            return meshNames_;
//        }

        const scalarField& startTimes() const
        {
            return startTimes_;
        }

        const scalarField& endTimes() const
        {
            return endTimes_;
        }

        const scalarField& multiCycleDeltaT() const
        {
            return multiCycleDeltaT_;
        }

        const scalarField& writeIntervals() const
        {
            return writeIntervals_;
        }

        const scalar& multiCycleStartTime() const
        {
            return startTime_;
        }

        const scalar& curTheta() const
        {
            return curTheta_;
        }

        label curCycle() const
        {
            //            return curCycle_;
            return fmod(curTheta_,720.0);
        }

        const label& meshIndex() const
        {
            return meshIndex_;
        }

        const label& nMeshes() const
        {
            return nMeshes_;
        }

        const label& initialMeshIndex() const
        {
            return initialMeshIndex_;
        }

        word curCase() const;
        word nextCase();


/*
        word curCase() const
        {
            return ("case" + Foam::name(startTimes_[meshIndex()] + 720 * curCycle_));
        }

        word nextCase() const
        {
            return ("case" + Foam::name(startTimes_[meshIndex()+ 1] + 720 * curCycle_));
        }
*/

        const scalar& multiCycleEndTime() const
        {
            return endTime_;
        }

        void update(const scalar& deltaT);

        const word& getNewMesh();

        const scalar& curStartTime();
        const scalar& curEndTime();
        const scalar& curDeltaT();

        void setMeshIndex();
        void changeMesh();

        void createDataOutput();
        void writeDataOutput(const engineTime&, const engineTopoChangerMesh& mesh);

        void correctMeshAngles();

        label nextMesh();

        bool run();

    // Friend Functions

    // Friend Operators

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
