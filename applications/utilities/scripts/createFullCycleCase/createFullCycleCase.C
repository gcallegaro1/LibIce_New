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

Application
    createFullCycleCase

Description
    Create a "fullCycleCase" directory to allow the post-processing of
    full-cycle simulations as a single global case.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "multiCycleEngineTime.H"
#include "IFstream.H"
#include "OFstream.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

label runCommand(const string& cmd, const bool& test)
{

    if(test)
    {
        Info << "Running " << cmd << endl;
        return 0;
    }
    else
    {
        Info << "Running " << cmd << endl;
        label kk = system(cmd);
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
        "copy",
        "copy files from the different cases, does not use soft links"
    );

    argList::addBoolOption
    (
        "mergeOutputFiles",
        "merge output files"
    );
    
    argList::addBoolOption
    (
        "soft",
        "use soft links instead of hard links"
    );




#   include "setRootCase.H"

    const bool test = args.optionFound("test");

    const bool copyFiles = args.optionFound("copy");

    const bool mergeOutputFiles = args.optionFound("mergeOutputFiles");
    
    const bool softLinks = args.optionFound("soft");
    
    if(copyFiles)
    {
        if(softLinks)
        {
            FatalErrorIn(args.executable())
                << "Impossible to do both copy and soft links! Please, chose only one of the options:" << nl << nl
                << "    -copy" << nl
                << "    OR" << nl 
                << "    -soft" << nl << nl
                << exit(FatalError);
        }
    }

#   include "createFullCyclesTime.H"

    wordList filesToMerge(0);
    wordList mergedFileNames(0);

    if(mergeOutputFiles)
    {
        
        Info << "merge output files" << endl;

        filesToMerge = wordList(engineControlDict.lookup("filesToMerge"));
        mergedFileNames = wordList(engineControlDict.lookup("mergedFileNames"));

        if(filesToMerge.size() != mergedFileNames.size())
        {
            FatalErrorIn(args.executable())
                << "Inconsistent size between filesToMerge = "
                << filesToMerge.size()
                << " and mergedFileNames = "
                << mergedFileNames.size()
                << ", they should be of the same size." << nl << nl
                << exit(FatalError);
        }

    }


    string startDir = "mkdir fullCycleCase";
    runCommand(startDir, test);

    string copyConstant = "cp -r init/constant/ fullCycleCase/constant";
    runCommand(copyConstant, test);

    string copySystem = "cp -r init/system/ fullCycleCase/system";
    runCommand(copySystem, test);

    string op = "ln ";

    if(copyFiles)
    {
        op = "cp -r";
    }
    
    if(softLinks)
    {
        op = "ln -s";   
    }

    label outputFileSize = mergedFileNames.size();
    List<OFstream*> outputFiles(mergedFileNames.size());

    fileName path = args.rootPath() +"/" + args.globalCaseName()+"/fullCycleCase";

    if(mergeOutputFiles)
    {
        for(label i = 0; i < outputFileSize; i++)
        {
	        Info << "path = " << path << ", mergedFileNames[i] = " << mergedFileNames[i] << endl;
            
            fileName outputFilesPath = path + "/" + mergedFileNames[i];
            
            Info << "outputFilesPath = " << outputFilesPath << endl;

            outputFiles[i] = new OFstream(outputFilesPath);

            if(outputFiles[i]->good())
            {
                Info << "outputFiles good" << endl;
            }
            else
            {
                Info << "!!!outputFiles" << endl;
            }

        } 
    }
    
    for(label iCycle = 0; iCycle < engineCycles.nCycles(); iCycle++)
    {
        for(label iMesh = 0; iMesh < engineCycles.nMeshes(); iMesh++)
        {
            scalar caseStartTime = engineCycles.startTimes()[iMesh] + iCycle*720;

            label idir = 0;

            if(caseStartTime >= engineCycles.multiCycleStartTime())
            {
                string caseName = "case";

                scalar theta = engineCycles.startTimes()[iMesh] + iCycle*720.0;

                word angle = Foam::name(engineCycles.startTimes()[iMesh] + iCycle*720.0 );
                if(caseStartTime<10)
                {
                    angle="000"+angle;
                }
                else if(caseStartTime<100)
                {
                    angle="00"+angle;
                }
                else if(caseStartTime<1000)
                {
                    angle="0"+angle;
                }

                caseName += angle;

                while
                (
//                    theta < engineCycles.endTimes()[iMesh] + iCycle*720.0
//                    ||
                    theta < engineCycles.multiCycleEndTime()  - SMALL              
                )
                {

                    word thetaAngle = Foam::name(theta);

                    {

                        string checkFilep = args.rootPath() + "/" + args.globalCaseName() + "/" + caseName + "/" + thetaAngle + "/p";
                        string checkFileU = args.rootPath() + "/" + args.globalCaseName() + "/" + caseName + "/" + thetaAngle + "/U";
                        string checkLagrangian = args.rootPath() + "/" + args.globalCaseName() + "/" + caseName + "/" + thetaAngle + "/lagrangian/sprayCloud/positions";
                        Info << "Checking fields in directory " << caseName + "/" + thetaAngle << endl;

                        bool foundp = false;
                        bool foundLagrangian = false;

                        if
                        (
                            isFile(checkFilep, false) || isFile(checkFileU, false)
                        )
                        {
                            foundp = true;
                        }

                        if
                        (
                            isFile(checkLagrangian, false)
                        )
                        {
                            foundLagrangian = true;
                        }


                        if(foundp)
                        {
                            Info << "Found fields in " << caseName + "/" + thetaAngle << endl;

                            string makeDirectory = "mkdir fullCycleCase/" + thetaAngle;
                            runCommand(makeDirectory, test);

                            string pathToLink = args.rootPath() + "/" + args.globalCaseName() + "/" + caseName + "/" + thetaAngle;

//                            string linkFiles = "ln -s " +  pathToLink +  "/* " + "fullCycleCase/" + thetaAngle +"/";
                            string linkFiles = op + " " +  pathToLink +  "/* " + "fullCycleCase/" + thetaAngle +"/";

                            runCommand(linkFiles, test);

                            if(idir == 0)
                            {
                               idir++;

                               string makePolyMeshDir = "mkdir fullCycleCase/" + thetaAngle + "/polyMesh/";
                               runCommand(makePolyMeshDir, test);

//                               string linkPolyMesh = "ln -s " + pathToLink  + "../constant/polyMesh/* " + "fullCycleCase/" + thetaAngle + "/polyMesh";
                               string linkPolyMesh = op + " " + pathToLink  + "/../constant/polyMesh/* " + "fullCycleCase/" + thetaAngle + "/polyMesh";
                               runCommand(linkPolyMesh, test);
                            }
                            else
                            {

                                string removePolyMesh = "rm " + pathToLink  + "/" +thetaAngle + "/polyMesh";

                                string makePolyMeshDir = "mkdir fullCycleCase/" + thetaAngle + "/polyMesh/";
                                runCommand(makePolyMeshDir, test);
                               

                                string linkPolyMeshPoints = op + " " + pathToLink  + "/polyMesh/points" + " "  + "fullCycleCase/" + thetaAngle + "/polyMesh/";
                                runCommand(linkPolyMeshPoints, test);
                                
                                string linkPolyMesh1 = op + " " + pathToLink  + "/../constant/polyMesh/owner " + "fullCycleCase/" + thetaAngle + "/polyMesh/";
                                runCommand(linkPolyMesh1, test);
                                string linkPolyMesh2 = op + " " + pathToLink  + "/../constant/polyMesh/neighbour " + "fullCycleCase/" + thetaAngle + "/polyMesh";
                                runCommand(linkPolyMesh2, test);
                                string linkPolyMesh3 = op + " " + pathToLink  + "/../constant/polyMesh/boundary " + "fullCycleCase/" + thetaAngle + "/polyMesh";
                                runCommand(linkPolyMesh3, test);

                                string linkPolyMesh4 = op + " " + pathToLink  + "/../constant/polyMesh/faces " + "fullCycleCase/" + thetaAngle + "/polyMesh/";
                                runCommand(linkPolyMesh4, test);
                                string linkPolyMesh5 = op + " " + pathToLink  + "/../constant/polyMesh/pointZones " + "fullCycleCase/" + thetaAngle + "/polyMesh";
                                runCommand(linkPolyMesh5, test);
                                string linkPolyMesh6 = op + " " + pathToLink  + "/../constant/polyMesh/cellZones " + "fullCycleCase/" + thetaAngle + "/polyMesh";
                                runCommand(linkPolyMesh6, test);

                                string linkPolyMesh7 = op + " " + pathToLink  + "/../constant/polyMesh/faceZones " + "fullCycleCase/" + thetaAngle + "/polyMesh";
                                runCommand(linkPolyMesh7, test); 

                            }
                            if(foundLagrangian)
                            {
                                
                                Info << "FOUND LAGRANGIAN" << endl;        
                            
                                string makeLagrangianDir = "mkdir fullCycleCase/" + thetaAngle + "/lagrangian/";
                                runCommand(makeLagrangianDir, test);

                                string makeDefaultCloudDir = "mkdir fullCycleCase/" + thetaAngle + "/lagrangian/sprayCloud";
                                runCommand(makeDefaultCloudDir, test);

                                string pathToLink = args.rootPath() + "/" + args.globalCaseName() + "/" + caseName + "/" + thetaAngle + "/lagrangian/sprayCloud/";

                                string linkFiles = op + " " +  pathToLink +  "/* " + "fullCycleCase/" + thetaAngle + "/lagrangian/sprayCloud/";

                                runCommand(linkFiles, test);

                            }

                        }

                        theta += min(engineCycles.writeIntervals()[iMesh], (engineCycles.multiCycleEndTime() - theta));
                        
                        Info << "theta is = " << theta << ",  engineCycles.endTimes()[iMesh] + iCycle*720.0 = " << engineCycles.endTimes()[iMesh] + iCycle*720.0  << endl;


                        if(mag(theta - engineCycles.multiCycleEndTime()) < SMALL)
                        {
                            thetaAngle = Foam::name(theta);


                            string checkFilep = args.rootPath() + "/" + args.globalCaseName() + "/" + caseName + "/" + thetaAngle + "/p";
                            string checkFileU = args.rootPath() + "/" + args.globalCaseName() + "/" + caseName + "/" + thetaAngle + "/U";                            
                            string checkLagrangian = args.rootPath() + "/" + args.globalCaseName() + "/" + caseName + "/" + thetaAngle + "/lagrangian/sprayCloud/positions";
                            Info << "Checking fields in directory " << caseName + "/" + thetaAngle << endl;

                            bool foundp = false;
                            bool foundLagrangian = false;

                            if
                            (
                                isFile(checkFilep, false) || isFile(checkFileU, false)
                            )
                            {
                                foundp = true;
                            }

                            if
                            (
                                isFile(checkLagrangian, false)
                            )
                            {
                                foundLagrangian = true;
                            }


                            if(foundp)
                            {
                                Info << "Found fields in " << caseName + "/" + thetaAngle << endl;

                                string makeDirectory = "mkdir fullCycleCase/" + thetaAngle;
                                runCommand(makeDirectory, test);

                                string pathToLink = args.rootPath() + "/" + args.globalCaseName() + "/" + caseName + "/" + thetaAngle;

    //                            string linkFiles = "ln -s " +  pathToLink +  "/* " + "fullCycleCase/" + thetaAngle +"/";
                                string linkFiles = op + " " +  pathToLink +  "/* " + "fullCycleCase/" + thetaAngle +"/";

                                runCommand(linkFiles, test);

                                if(idir == 0)
                                {
                                   idir++;

                                   string makePolyMeshDir = "mkdir fullCycleCase/" + thetaAngle + "/polyMesh/";
                                   runCommand(makePolyMeshDir, test);

    //                               string linkPolyMesh = "ln -s " + pathToLink  + "../constant/polyMesh/* " + "fullCycleCase/" + thetaAngle + "/polyMesh";
                                   string linkPolyMesh = op + " " + pathToLink  + "/../constant/polyMesh/* " + "fullCycleCase/" + thetaAngle + "/polyMesh";
                                   runCommand(linkPolyMesh, test);
                                }
                                else
                                {

                                    string removePolyMesh = "rm " + pathToLink  + "/" +thetaAngle + "/polyMesh";

                                    string makePolyMeshDir = "mkdir fullCycleCase/" + thetaAngle + "/polyMesh/";
                                    runCommand(makePolyMeshDir, test);
                                   

                                    string linkPolyMeshPoints = op + " " + pathToLink  + "/polyMesh/points" + " "  + "fullCycleCase/" + thetaAngle + "/polyMesh/";
                                    runCommand(linkPolyMeshPoints, test);
                                    
                                    string linkPolyMesh1 = op + " " + pathToLink  + "/../constant/polyMesh/owner " + "fullCycleCase/" + thetaAngle + "/polyMesh/";
                                    runCommand(linkPolyMesh1, test);
                                    string linkPolyMesh2 = op + " " + pathToLink  + "/../constant/polyMesh/neighbour " + "fullCycleCase/" + thetaAngle + "/polyMesh";
                                    runCommand(linkPolyMesh2, test);
                                    string linkPolyMesh3 = op + " " + pathToLink  + "/../constant/polyMesh/boundary " + "fullCycleCase/" + thetaAngle + "/polyMesh";
                                    runCommand(linkPolyMesh3, test);

                                    string linkPolyMesh4 = op + " " + pathToLink  + "/../constant/polyMesh/faces " + "fullCycleCase/" + thetaAngle + "/polyMesh/";
                                    runCommand(linkPolyMesh4, test);
                                    string linkPolyMesh5 = op + " " + pathToLink  + "/../constant/polyMesh/pointZones " + "fullCycleCase/" + thetaAngle + "/polyMesh";
                                    runCommand(linkPolyMesh5, test);
                                    string linkPolyMesh6 = op + " " + pathToLink  + "/../constant/polyMesh/cellZones " + "fullCycleCase/" + thetaAngle + "/polyMesh";
                                    runCommand(linkPolyMesh6, test);

                                    string linkPolyMesh7 = op + " " + pathToLink  + "/../constant/polyMesh/faceZones " + "fullCycleCase/" + thetaAngle + "/polyMesh";
                                    runCommand(linkPolyMesh7, test); 

                                }
                                if(foundLagrangian)
                                {
                                    
                                    Info << "FOUND LAGRANGIAN" << endl;        
                                
                                    string makeLagrangianDir = "mkdir fullCycleCase/" + thetaAngle + "/lagrangian/";
                                    runCommand(makeLagrangianDir, test);

                                    string makeDefaultCloudDir = "mkdir fullCycleCase/" + thetaAngle + "/lagrangian/sprayCloud";
                                    runCommand(makeDefaultCloudDir, test);

                                    string pathToLink = args.rootPath() + "/" + args.globalCaseName() + "/" + caseName + "/" + thetaAngle + "/lagrangian/sprayCloud/";

                                    string linkFiles = op + " " +  pathToLink +  "/* " + "fullCycleCase/" + thetaAngle + "/lagrangian/sprayCloud/";

                                    runCommand(linkFiles, test);

                                }

                            }

                        }

                    }
                }
                
                if(mergeOutputFiles)
                {



                    // merging files
                    List<IFstream*> inputFiles(outputFileSize);
                    for(label i = 0; i < outputFileSize; i++)
                    {
			
                        Info << 

                                                    args.rootPath()
                                                    +
                                                    "/"
                                                    +
                                                    args.globalCaseName()
                                                    +
                                                    "/"
                                                    +
                                                    caseName
                                                    +
                                                    "/"
                                                    +
                                                    filesToMerge[i]


                        << endl;

	                    fileName inputFilesPath = 
                                                    args.rootPath()
                                                    +
                                                    "/"
                                                    +
                                                    args.globalCaseName()
                                                    +
                                                    "/"
                                                    +
                                                    caseName
                                                    +
                                                    "/"
                                                    +
                                                    filesToMerge[i];

		           	    inputFiles[i] = new IFstream(inputFilesPath);			

      		  	        if (inputFiles[i]->good())
			            {
			                Info << "inputFiles[i]->good()" << endl;
			            }
        			    else
        			    {
        			        Info << "!inputFiles[i]->good()" << endl;
        			    }

//                  	    while(inputFiles[i]->eof())
                        
                        label pos = 0;
                        scalar start = -GREAT; 
                        do
                        {
                            *inputFiles[i] >> start;
                            scalar temp;
                            *inputFiles[i] >> temp;
//                            Info << "start = " << start << ", temp = " << temp << endl;
                            if(start != engineCycles.endTimes()[iMesh])
                            {
                                *outputFiles[i] << start << "\t" << temp << endl;
                            }

                        }while(start != engineCycles.endTimes()[iMesh]);
                    }
                }
            }
        }
    }

    return(0);

}


// ************************************************************************* //
