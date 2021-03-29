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

\*---------------------------------------------------------------------------*/

#include "multiCycleEngineTime.H"


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::multiCycleEngineTime::multiCycleEngineTime
(
    const dictionary multiCycleDict,
    const word& name,
    const fileName& rootPath,
    const fileName& caseName,
    const fileName& systemName,
    const fileName& constantName,
    const fileName& dictName
)
:
    crankConRod(name, rootPath, caseName, systemName, constantName, dictName),
    nCycles_(readLabel(multiCycleDict.lookup("nCycles"))),
    startTimes_(multiCycleDict.lookup("startTimes")),
    endTimes_(multiCycleDict.lookup("endTimes")),
    multiCycleDeltaT_(multiCycleDict.lookup("deltaT")),
    writeIntervals_(multiCycleDict.lookup("writeIntervals")),
    startTime_(readScalar(multiCycleDict.lookup("startTime"))),
    endTime_(nCycles_*720.0),
    curTheta_(startTime_),
    curCycle_(0),
    cylinderOutputZone_(multiCycleDict.lookup("cylinderOutputZone")),
    averageDataOutput_(multiCycleDict.lookup("averageDataFields")),
    massFlowPatches_(multiCycleDict.lookup("massFlowPatches")),
    meshIndex_(-1),
    nMeshes_(startTimes_.size()),
    initialMeshIndex_(-1),
    thetaOutput_(readScalar(multiCycleDict.lookup("thetaOutput"))),
    deltaThetaOutput_(0.0)
{

    curCycle_ = (startTime_)/720;

    curTheta_ = startTime_;

    thetaCycle_ = curTheta_ - 720. * curCycle_;

    Info << "curCycle = " << curCycle_ << endl;
    Info << "curTheta = " << curTheta_ << endl;
    Info << "thetaCycle = " << thetaCycle_ << endl;

    Info << "nMeshes = " << nMeshes_ << endl;

    correctMeshAngles();
    setMeshIndex();
    Info << "meshIndex = " << meshIndex_ << endl;
    initialMeshIndex_ = meshIndex_;

    averageDOFiles_.setSize(averageDataOutput_.size());
    for(label i = 0; i < averageDataOutput_.size(); i++)
    {
        averageDOFiles_[i].setSize(nCycles_+1);
    }

    massFlowFiles_.setSize(massFlowPatches_.size());
    for(label i = 0; i < massFlowPatches_.size(); i++)
    {
        massFlowFiles_[i].setSize(nCycles_+1);
    }


    for(label i = 0; i < averageDataOutput_.size(); i++)
    {
//        Info << "i = " << i << endl;
        for(label j = curCycle_; j < nCycles_; j++)
        {
//            Info << "j = " << j << endl;
            fileName path = rootPath+"/"+caseName+"/dataOutput";

            averageDOFiles_[i][j] =
//            new OFstream(path+"/avgCyl"+averageDataOutput_[i]+Foam::name(j));
            new OFstream(path+"/"+averageDataOutput_[i]+".CylAvg.Cycle"+Foam::name(j));

        }
    }

    for(label i = 0; i < massFlowPatches_.size(); i++)
    {
//        Info << "i = " << i << endl;
        for(label j = curCycle_; j < nCycles_; j++)
        {
//            Info << "j = " << j << endl;
            fileName path = rootPath+"/"+caseName+"/dataOutput";

            massFlowFiles_[i][j] =
            new OFstream(path+"/"+massFlowPatches_[i]+".MassFlow.Cycle"+Foam::name(j));

        }
    }


    if(startTimes_.size() != writeIntervals_.size())
    {
        FatalErrorIn("Foam::multiCycleEngineTime")
            << "writeIntervals and startTimes arrays should have the same size"
            << abort(FatalError);
    }

    if(multiCycleDict.found("endTime"))
    {
        endTime_ = readScalar(multiCycleDict.lookup("endTime"));
    }


}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //


void Foam::multiCycleEngineTime::operator=(const multiCycleEngineTime& rhs)
{
    // Check for assignment to self
    if (this == &rhs)
    {
        FatalErrorIn("Foam::multiCycleEngineTime::operator=(const Foam::multiCycleEngineTime&)")
            << "Attempted assignment to self"
            << abort(FatalError);
    }
}

void Foam::multiCycleEngineTime::correctMeshAngles()
{


    if(startTimes_[0] + 720 != endTimes_[nMeshes_-1])
    {
        FatalErrorIn("Foam::multiCycleEngineTime::correctMeshAngles()")
            << "the entire number of mesh cannot be used to cover one engine cycle"
            << "since the validity of the last mesh is = " << endTimes_[nMeshes_-1]
            << "while in the second cycle the next one will start from " << startTimes_[0] + 720.0
            << abort(FatalError);
    }

    if(startTimes_.size() != endTimes_.size())
    {
        FatalErrorIn("Foam::multiCycleEngineTime::correctMeshAngles()")
            << "startTimes and endTimes arrays should have the same size"
            << abort(FatalError);
    }

    for(label i = 0; i < nMeshes_ - 1; i++)
    {
        if(startTimes_[i+1] != endTimes_[i])
        {
            FatalErrorIn("Foam::multiCycleEngineTime::correctMeshAngles()")
                << "Error in mesh no. " << i << " since its validity interval is not consistent with the validity interval of the next mesh"
                << abort(FatalError);
        }
    }


/*
    forAll(startTimes_, i)
    {
        if(startTimes_[i] < 0.0)
        {
            startTimes_[i] += 720.0;
        }
        if(startTimes_[i] > 720.0)
        {
            startTimes_[i] -= 720.0;
        }

    }

    forAll(endTimes_, i)
    {
        if(endTimes_[i] < 0.0)
        {
            endTimes_[i] += 720.0;
        }
        if(endTimes_[i] > 720.0)
        {
            endTimes_[i] -= 720.0;
        }
    }
*/

}

void Foam::multiCycleEngineTime::changeMesh()
{
    if(meshIndex_ < nMeshes_ - 1)
    {
        meshIndex_++;
    }
    else
    {
        meshIndex_ = 0;
    }
}

void Foam::multiCycleEngineTime::setMeshIndex()
{
    for(label i = 0; i < nMeshes_ - 1; i++)
    {
        label ltheta = thetaCycle_;
        label lstart = startTimes_[i];
        label lend = endTimes_[i];

        if(thetaCycle_ >= startTimes_[i] && thetaCycle_ < endTimes_[i])
        {
            meshIndex_ = i;
        }

    }
    if(thetaCycle_ >= startTimes_[nMeshes_- 1])
    {
        meshIndex_ = nMeshes_ - 1;
    }
}

Foam::label Foam::multiCycleEngineTime::nextMesh()
{
    if(meshIndex_ < nMeshes_ - 1)
    {
        return meshIndex_ + 1;
    }
    else
    {
        // reset initial mesh index when a new cycle starts
        initialMeshIndex_ = 0;
        return 0;
    }
}

bool Foam::multiCycleEngineTime::run()
{

    if(curCycle_ < nCycles_)
    {
        return true;
    }
    else
    {
        return false;
    }
}

void Foam::multiCycleEngineTime::update(const scalar& deltaT)
{
    curTheta_ += deltaT;
//    curCycle_ = (curTheta_ - startTime_)/720;
    curCycle_ = (curTheta_)/720;
    thetaCycle_ = curTheta_ - 720. * curCycle_;
    deltaThetaOutput_ += deltaT;
//    setMeshIndex();

    Info << "thetaCycle = " << thetaCycle_ << endl;

}

void Foam::multiCycleEngineTime::writeDataOutput
(
    const engineTime& time,
    const engineTopoChangerMesh& mesh
)
{


    if(deltaThetaOutput_ >= thetaOutput_)
    {
        deltaThetaOutput_ = 0.0;

//      write average data

        scalar vSet = 0.0;
        scalar massSet = 0.0;

        scalarField dataAv(averageDataOutput_.size());

//        if(mesh.cellZones().findZoneID("cylinderOutputCells") > -1)
        if(mesh.cellZones().findZoneID(cylinderOutputZone_) > -1)
        {
            const labelList& cylinderOutputAddressing =
                mesh.cellZones()[mesh.cellZones().findZoneID(cylinderOutputZone_)];

            const volScalarField& rho =
                mesh.lookupObject<volScalarField>("rho");

            forAll(cylinderOutputAddressing, i)
            {
                vSet+= mesh.V()[cylinderOutputAddressing[i]];
                massSet += rho[cylinderOutputAddressing[i]] * mesh.V()[cylinderOutputAddressing[i]];
            }

            forAll(cylinderOutputAddressing, i)
            {

                forAll(averageDataOutput_, datai)
                {

                    const volScalarField& data =
                    mesh.lookupObject<volScalarField>(averageDataOutput_[datai]);

                    if(averageDataOutput_[datai] == "p")
                    {
                        dataAv[datai] += data[cylinderOutputAddressing[i]]*mesh.V()[cylinderOutputAddressing[i]];
                    }
                    else
                    {
                        dataAv[datai] += rho[cylinderOutputAddressing[i]]*data[cylinderOutputAddressing[i]]*mesh.V()[cylinderOutputAddressing[i]];
                    }
                }

            }

            forAll(averageDataOutput_, datai)
            {
                if(averageDataOutput_[datai] == "p")
                {
                    dataAv[datai] /= vSet;
                }
                else
                {
                    dataAv[datai] /= massSet;
                }
                *averageDOFiles_[datai][curCycle_] << thetaCycle_ << "\t" << dataAv[datai] << endl;

                // write also the output for 720 CAD of the previous cycle
                if(thetaCycle_ < 1e-3 && curCycle_ > 0)
                {
                    *averageDOFiles_[datai][curCycle_-1] << 720.0 << "\t" << dataAv[datai] << endl;
                }
            }
        }

//      write mass flow on defined patches

        labelList patchIDs(massFlowPatches_.size(), -1);
        for(label i = 0; i < patchIDs.size(); i++)
        {
            patchIDs[i] = mesh.boundaryMesh().findPatchID(massFlowPatches_[i]);
            if(patchIDs[i] < 0)
            {
                FatalErrorIn("Foam::multiCycleEngineTime::writeDataOutput")
                    << "patch called " << massFlowPatches_[i] << " does not exist"
                    << abort(FatalError);
            }
        }

        // density
        const volScalarField& rho = const_cast<volScalarField&>
        (mesh.lookupObject<volScalarField>("rho"));

        // velocity
        const volVectorField& U = const_cast<volVectorField&>
        (mesh.lookupObject<volVectorField>("U"));


        forAll(patchIDs, i)
        {
            scalar flow =
            sum
            (
                (
                    rho.boundaryField()[patchIDs[i]]
                    * U.boundaryField()[patchIDs[i]]
                    & mesh.boundary()[patchIDs[i]].Sf()
                )
            );
            *massFlowFiles_[i][curCycle_] << thetaCycle_ << "\t" << flow << endl;

            // write also the output for 720 CAD of the previous cycle
            if(thetaCycle_ < 1e-3 && curCycle_ > 0)
            {
                *massFlowFiles_[i][curCycle_-1] << 720.0 << "\t" << flow << endl;
            }

        }



    }



}

Foam::word Foam::multiCycleEngineTime::curCase() const
{
    scalar time = startTimes_[meshIndex()] + 720 * curCycle_;

//    word angle(Foam::name(Foam::name(startTimes_[meshIndex()] + 720 * curCycle_)));
    word angle = Foam::name(startTimes_[meshIndex_] + curCycle_*720.0 );

    if(time < 10)
    {
        angle = "000"+angle;
    }
    else if(time < 100)
    {
        angle = "00"+angle;
    }
    else if(time < 1000.0)
    {
        angle = "0"+angle;
    }

    return ("case" + angle);

}

Foam::word Foam::multiCycleEngineTime::nextCase()
{

//    scalar time = startTimes_[meshIndex_+1] + 720 * curCycle_;

//    word angle = Foam::name(startTimes_[meshIndex_+1] + curCycle_*720.0 );

    scalar time = startTimes_[nextMesh()] + 720 * curCycle_;

    word angle = Foam::name(startTimes_[nextMesh()] + curCycle_*720.0 );


    if(time < 10)
    {
        angle = "000"+angle;
    }
    else if(time < 100)
    {
        angle = "00"+angle;
    }
    else if(time < 1000.0)
    {
        angle = "0"+angle;
    }

    return ("case" + angle);

}


void Foam::multiCycleEngineTime::createDataOutput()
{

// create output files as a list of OFstream
// data to be averaged can be taken from
// averageDataOutput_ wordList

// example




}


// ************************************************************************* //
