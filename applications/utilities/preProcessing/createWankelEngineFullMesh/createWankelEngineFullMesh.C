/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 1991-2005 OpenCFD Ltd.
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

Application
    moveDynamicMesh

Description
    Mesh motion and topological mesh changes utility.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"

#include "argList.H"
#include "OFstream.H"
#include "IFstream.H"
#include "timeSelector.H"
#include "pointMesh.H"
#include "pointFields.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
// Main program:

label runCommand(const string& cmd, const bool& test, const bool& endScript=true)
{

    if(test)
    {

        Info << "TEST running " << cmd << endl;
        return 0;

    }
    else
    {

        Info << "Running " << cmd << endl;
        label kk = system(cmd);

        if(endScript && kk != 0)
        {
            Foam::FatalError << "Error running\n" << cmd << "\nAborted" << Foam::abort(Foam::FatalError) << endl;
        }

        return kk;

    }

}


int main(int argc, char *argv[])
{

    timeSelector::addOptions();

    argList::addBoolOption
    (
        "test",
        "displays only the commands but does not run them"
    );

    argList::addBoolOption
    (
        "parallel",
        "generate grids for parallel run"
    );

    argList::addBoolOption
    (
        "clean",
        "clean existing directories before running mesh generation"
    );

    #include "addTimeOptions.H"

    #include "setRootCase.H"

    const bool test = args.optionFound("test");
    const bool parRun = args.optionFound("parallel");
    const bool cleanGrids = args.optionFound("clean");

    #include "createTime.H"

    #include "readGeometryAndMeshData.H"

    #include "readParallelData.H"

    bool firstDecomposition = true;

    if(cleanGrids)
    {
        string cmd0 = "rm -rf [0-9]*; rm -rf ./-[0-9]*";
        system(cmd0);
    }

    if(mergeMesh)
    {
        string cmd0 = "makeWankelIntakeExhaust -case " + caseToMerge;
        Info << "cmd0 = " << cmd0 << endl;
        runCommand(cmd0, test);

        string cmd1 = "blockMesh -case " + caseToMerge;
        Info << "cmd1 = " << cmd1 << endl;
        runCommand(cmd1, test);
        
        if(snapIntakeExhaust)
        {
            string cmd1 = "foamExec -v " + ofSnappyVersion + " snappyHexMesh -case " + caseToMerge + " -overwrite";
            Info << "cmd1 = " << cmd1 << endl;
            runCommand(cmd1, test);        
        }

        Switch extrudeIntake(meshParametersDict.lookupOrDefault("extrudeIntake", false));
        Switch extrudeExhaust(meshParametersDict.lookupOrDefault("extrudeExhaust", false));

        label nLayersExtrudeIntake = 0;
        scalar lExtrudeIntake = 0;
        label nLayersExtrudeExhaust = 0;
        scalar lExtrudeExhaust = 0;

        if(extrudeIntake)
        {
           nLayersExtrudeIntake =  readLabel(meshParametersDict.lookup("nLayersExtrudeIntake"));
           lExtrudeIntake =  readScalar(meshParametersDict.lookup("lExtrudeIntake"));
        }

        if(extrudeExhaust)
        {
           nLayersExtrudeExhaust =  readLabel(meshParametersDict.lookup("nLayersExtrudeExhaust"));
           lExtrudeExhaust =  readScalar(meshParametersDict.lookup("lExtrudeExhaust"));
        }
                
        if(extrudeIntake)
        {

            fileName masterDir = args.rootPath();
            fileName caseToMergeName = caseToMerge;
            Time intakeTime  
            (
                Time::controlDictName,
                masterDir,
                caseToMergeName
            );
            
            IOdictionary extrudeMeshDict
            (
                IOobject
                (
                    "extrudeMeshDict.intake",
                    intakeTime.system(),
                    intakeTime,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE,
                    false
                )
            );

            extrudeMeshDict.remove("nLayers");
            extrudeMeshDict.add("nLayers", nLayersExtrudeIntake);               
            
            extrudeMeshDict.remove("thickness");
            extrudeMeshDict.add("thickness", lExtrudeIntake);               
            
            extrudeMeshDict.remove("linearNormalCoeffs");
            dictionary linearNormalCoeffs;
            linearNormalCoeffs.add("thickness", lExtrudeIntake);
            
            extrudeMeshDict.add("linearNormalCoeffs", linearNormalCoeffs);
            
            extrudeMeshDict.regIOobject::write();
                        

            string cmd1 = "cp " + caseToMerge + "/system/extrudeMeshDict.intake " + caseToMerge + "/system/extrudeMeshDict";
            runCommand(cmd1, test);
            
            string cmd2 = "extrudeMesh -case " + caseToMerge ;
            runCommand(cmd2, test);
            
        }

        if(extrudeExhaust)
        {

            fileName masterDir = args.rootPath();
            fileName caseToMergeName = caseToMerge;
            Time intakeTime  
            (
                Time::controlDictName,
                masterDir,
                caseToMergeName
            );
            
            IOdictionary extrudeMeshDict
            (
                IOobject
                (
                    "extrudeMeshDict.exhaust",
                    intakeTime.system(),
                    intakeTime,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE,
                    false
                )
            );

            extrudeMeshDict.remove("nLayers");
            extrudeMeshDict.add("nLayers", nLayersExtrudeExhaust);               
            
            extrudeMeshDict.remove("thickness");
            extrudeMeshDict.add("thickness", lExtrudeExhaust);               
            
            extrudeMeshDict.remove("linearNormalCoeffs");
            dictionary linearNormalCoeffs;
            linearNormalCoeffs.add("thickness", lExtrudeExhaust);
            
            extrudeMeshDict.add("linearNormalCoeffs", linearNormalCoeffs);
            
            extrudeMeshDict.regIOobject::write();
                        

            string cmd1 = "cp " + caseToMerge + "/system/extrudeMeshDict.exhaust " + caseToMerge + "/system/extrudeMeshDict";
            runCommand(cmd1, test);
            
            string cmd2 = "extrudeMesh -case " + caseToMerge ;
            runCommand(cmd2, test);
            
        }

        word backgroundMeshType = "separatedIntakeExhaust";

        if(meshParametersDict.found("backgroundMeshType"))
        {
            backgroundMeshType = word(meshParametersDict.lookup("backgroundMeshType"));
        }
        
        if(backgroundMeshType == "singleBlock")
        {
            string cmd4 = "createPatch -case " + caseToMerge + " -dict system/createPatchDict.boundary -overwrite";
            runCommand(cmd4, test);
        }                                
    }

    // protrusions
    

    if(mergeProtrusion)
    {
        
        Info << "Creating stator protrusions" << endl;
    
        string cmd0 = "makeWankelStatorProtrusions -case " + caseProtrusion;
        Info << "cmd0 = " << cmd0 << endl;
        runCommand(cmd0, test);

        string cmd1 = "blockMesh -case " + caseProtrusion;
        Info << "cmd1 = " << cmd1 << endl;
        runCommand(cmd1, test);
        
        if(snapProtrusion)
        {
            string cmd2 = "foamExec -v " + ofSnappyVersion + " snappyHexMesh -case " + caseProtrusion + " -overwrite";
            Info << "cmd2 = " << cmd2 << endl;
            runCommand(cmd2, test);        
        }
        
        string cmd4 = "createPatch -case " + caseProtrusion + " -dict system/createPatchDict.boundary -overwrite";
        runCommand(cmd4, test);

    }
    else
    {
        Info << "not merging protrusions" << endl;
    }
    
    forAll(thetaAngles, thetai)
    {

        /*
        #include "createMesh.H"
        pointField points(mesh.points());
        */

        if(includeRotorGeometry)
        {
            string cmdRot0 = "rotateWankelRotor " + rotorGeometryPath + "/" + rotorGeometryFile + " " + rotorGeometryPath + "/rotorRot.stl" 
                                + " -angle " +  Foam::name(thetaAngles[thetai])
                                + " -eccentricity " +  Foam::name(ecc);
            runCommand(cmdRot0, test);        
        }


        Info << "Rotation angle is : " << thetaAngles[thetai] << endl;

        string cmd0 = "makeWankelFullMesh -case " + args.caseName() + " -theta " + Foam::name(thetaAngles[thetai]) ;
        Info << "cmd0 = " << cmd0 << endl;
        runCommand(cmd0, test);

        string cmd1 = "blockMesh -case " + args.caseName();
        runCommand(cmd1, test);


        // eventually merge to include the ducts

        if(mergeMesh && !mergeProtrusion)
        {
            Info << "merging meshes" << endl;
            string cmd3 = "mergeMeshes " + args.caseName() + " " + caseToMerge + " -overwrite";
            runCommand(cmd3, test);
            if(setACMI)
            {
                string cmd4 = "topoSet -case " + args.caseName();
                runCommand(cmd4, test);
                
                if(useAlternativeCreateBaffles)
                {
                    string cmd5 = "foamExec -v " + ofSnappyVersion + " createBaffles -case " + args.caseName() + " -overwrite" ; 
                    runCommand(cmd5, test);
                }
                else
                {
                    string cmd5 = "createBaffles -case " + args.caseName() + " -overwrite" ; 
                    runCommand(cmd5, test);
                }
                
                //string cmd6 = " changeDictionary -case " + args.caseName() ; 
                //runCommand(cmd6, test);

                string cmd6 = "foamDictionary " + args.caseName() + "/constant/polyMesh/boundary  -entry entry0.ACMI1_couple.transform -set none";
                runCommand(cmd6, test);

                string cmd7 = "foamDictionary " + args.caseName() + "/constant/polyMesh/boundary  -entry entry0.ACMI2_couple.transform -set none";
                runCommand(cmd7, test);

            }
        }
        else if(mergeMesh && mergeProtrusion)
        {
            Info << "merging meshes" << endl;
            string cmd3 = "mergeMeshes " + args.caseName() + " " + caseToMerge + " -overwrite";
            runCommand(cmd3, test);

            string cmd3b = "mergeMeshes " + args.caseName() + " " + caseProtrusion + " -overwrite";
            runCommand(cmd3b, test);

            if(setACMI)
            {
                string cmd4 = "topoSet -case " + args.caseName();
                runCommand(cmd4, test);
                
                if(useAlternativeCreateBaffles)
                {
                    string cmd5 = "foamExec -v " + ofSnappyVersion + " createBaffles -case " + args.caseName() + " -overwrite" ; 
                    runCommand(cmd5, test);
                }
                else
                {
                    string cmd5 = "createBaffles -case " + args.caseName() + " -overwrite" ; 
                    runCommand(cmd5, test);
                }
                
                //string cmd6 = " changeDictionary -case " + args.caseName() ; 
                //runCommand(cmd6, test);

                string cmd6 = "foamDictionary " + args.caseName() + "/constant/polyMesh/boundary  -entry entry0.ACMI1_couple.transform -set none";
                runCommand(cmd6, test);

                string cmd7 = "foamDictionary " + args.caseName() + "/constant/polyMesh/boundary  -entry entry0.ACMI2_couple.transform -set none";
                runCommand(cmd7, test);

            }
        }        
        else if(mergeProtrusion && !mergeMesh)
        {
            Info << "merging meshes" << endl;
            string cmd3b = "mergeMeshes " + args.caseName() + " " + caseProtrusion + " -overwrite";
            runCommand(cmd3b, test);

            if(setACMI)
            {
                string cmd4 = "topoSet -case " + args.caseName();
                runCommand(cmd4, test);
                
                if(useAlternativeCreateBaffles)
                {
                    string cmd5 = "foamExec -v " + ofSnappyVersion + " createBaffles -case " + args.caseName() + " -overwrite" ; 
                    runCommand(cmd5, test);
                }
                else
                {
                    string cmd5 = "createBaffles -case " + args.caseName() + " -overwrite" ; 
                    runCommand(cmd5, test);
                }
                
                //string cmd6 = " changeDictionary -case " + args.caseName() ; 
                //runCommand(cmd6, test);

                string cmd6 = "foamDictionary " + args.caseName() + "/constant/polyMesh/boundary  -entry entry0.ACMI1_couple.transform -set none";
                runCommand(cmd6, test);

                string cmd7 = "foamDictionary " + args.caseName() + "/constant/polyMesh/boundary  -entry entry0.ACMI2_couple.transform -set none";
                runCommand(cmd7, test);

            }
        
        }
        else
        {
            Info << "Not merging meshes" << endl;
        }
        


        {
            string cmd2 = "cp " + args.caseName() + "/constant/polyMesh/points " + args.caseName() + "/constant/pointsTheta" + Foam::name(thetaAngles[thetai]);
            runCommand(cmd2, test);
        }


    }

    #include "createMesh.H"

    for(label tai = 0; tai < thetaAngles.size()-1; tai++)
    {

        Info << "tai = " << tai << ", theta = " << thetaAngles[tai] << ", size = " << thetaAngles.size() << endl;
        runTime.setTime(thetaAngles[tai], 0);

        string cmd0 = "mkdir " + args.caseName() + "/" +  Foam::name(thetaAngles[tai]);
        system(cmd0);

        Info << "points" << endl;

        pointIOField points
        (
            IOobject
            (
                "pointsTheta" + Foam::name(thetaAngles[tai]),
                runTime.constant(),
                mesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        );

        Info << "newPoints" << endl;

        pointIOField newPoints
        (
            IOobject
            (
                "pointsTheta" + Foam::name(thetaAngles[tai+1]),
                runTime.constant(),
                mesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        );

        Info << "wantedDispl" << endl;

        pointVectorField wantedDispl
        (
            IOobject
            (
                "wantedDispl",
                runTime.timeName(),
                //Foam::name(thetaAngles[tai]),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            pointMesh::New(mesh),
            vector::zero
        );

        Info << "wantedDispl loop" << endl;

        forAll(wantedDispl, pointI)
        {
            //wantedDispl[pointI] = newPoints[pointI] - points[pointI];
            wantedDispl[pointI] = points[pointI];
        }

        wantedDispl.write();


    }

    // remove auxiliary pointsTheta files
    string cmd1 = "rm " + args.caseName() + "/constant/pointsTheta*";
    system(cmd1);


    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
