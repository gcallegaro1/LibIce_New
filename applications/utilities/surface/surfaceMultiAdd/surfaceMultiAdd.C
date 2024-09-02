/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2018 OpenFOAM Foundation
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

Application
    surfaceMultiAdd

Description
    Add iteratively multiple surfaces positioned at a user-specified path. 
    Does geometric merge on points. 
    Does not check for overlapping/intersecting triangles.

    Keeps patches separate by renumbering.

\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "fileName.H"
#include "triSurface.H"
#include "OFstream.H"
#include "IFstream.H"
#include "triFace.H"
#include "triFaceList.H"
#include <dirent.h>

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


int main(int argc, char *argv[])
{
    #include "removeCaseOptions.H"

    argList::addNote
    (
        "add iteratively multiple surfaces positioned at a user-specified path via a geometric merge on points."
    );

    argList::validArgs.append("single surfaces path");
    argList::validArgs.append("output surface file name");

    argList::addBoolOption
    (
        "mergeRegions",
        "combine regions from both surfaces"
    );

    argList args(argc, argv);
 
    const word surfFilesPath = args[1];
    const fileName outFileName = args[2];
    
    // * * Create a char with surfFilesPath 
    std::string surfFilesPathString = surfFilesPath;   
    const int surfFilesPathStringLength = surfFilesPathString.length(); 
  
    // declaring character array (+1 for null terminator) 
    char* surfFilesPathChar = new char[surfFilesPathStringLength + 1]; 
  
    // copying the contents of the 
    // string to char array 
    strcpy(surfFilesPathChar, surfFilesPathString.c_str()); 
    
    
    
    // * * Read surfaces from specified path
      
    //- List of surfaces to be merged
    DynamicList<fileName> surfFiles(0);
    label surfFielsNumb = 0;

    const bool mergeRegions = args.optionFound("mergeRegions");

    {
        Info<< "Reading all surfaces at path '"
            << surfFilesPath
            << "'; merging points and writing the surface to another file"
            << nl << endl;
            
        DIR *dir; 
        struct dirent *fileI;

        if ((dir = opendir(surfFilesPathChar)) != nullptr) 
        {
            while ((fileI = readdir(dir)) != nullptr) 
            {
            
                if ( !strcmp( fileI->d_name, "."  )) continue;
                if ( !strcmp( fileI->d_name, ".." )) continue;

                // in linux hidden files all start with '.'
                if ( fileI->d_name[0] == '.' ) continue;

                // dirFile.name is the name of the file. Do whatever string comparison 
                // you want here.
                if ( strstr( fileI->d_name, ".stl" ))
                {
                    word surfFileNameI = fileI->d_name;
                    fileName surfFileFullNameI = surfFilesPath+"/"+surfFileNameI;
                    
                    Info<< "Surface" << surfFielsNumb << " : " << surfFileNameI << endl;
            
                    surfFiles.append(surfFileFullNameI);
                    surfFielsNumb++;
                }                
            }
            closedir (dir);
        } 
        else 
        {
            perror ("opendir");
            return EXIT_FAILURE;
        }

        if (mergeRegions)
        {
            Info<< nl << "Regions from all files will get merged" << nl
                << "Do not use this option if you want to keep the regions"
                << " separate" << nl << endl;
        }
        else
        {
            Info<< nl << "Regions from all files will not get merged" << nl << endl;
        }


        Info<< "Writing  : " << outFileName << nl << endl;
    }


    // Final surface
    triSurface combinedSurf;

    // Surface merge counter
    label mergeCount = 0;
    
    forAll(surfFiles, surfI)
    {
        //- Skip 1 merging after first operation
        if ( surfI == 1 ) continue;
        
        //- Create the two surfaces to be merged (empty)
        triSurface surface1;
        triSurface surface2;
        
        
        //- Initialize Surf1
        if(mergeCount == 0)
        {
            surface1 = surfFiles[surfI];
        }
        else
        {
            surface1 = combinedSurf;
        }

        Info<< "---> START Merge" << mergeCount << ", surfI = " << surfI << endl;
        Info<< "SurfaceA:" << endl;
        surface1.writeStats(Info);
        Info<< endl;

        const pointField& points1 = surface1.points();
    
        
        //- Initialize Surf2
        if(mergeCount == 0)
        {
            surface2 = surfFiles[surfI+1];
        }
        else
        {
            surface2 = surfFiles[surfI];
        }

        Info<< "SurfaceB:" << endl;
        surface2.writeStats(Info);
        Info<< endl;


        // Make new storage
        List<labelledTri> facesAll(surface1.size() + surface2.size());

        const pointField& points2 = surface2.points();

        vectorField pointsAll(points1.size() + points2.size());


        label pointi = 0;
        // Copy points1 into pointsAll
        forAll(points1, point1i)
        {
            pointsAll[pointi++] = points1[point1i];
        }
        // Add surface2 points
        forAll(points2, point2i)
        {
            pointsAll[pointi++] = points2[point2i];
        }


        label trianglei = 0;

        // Copy triangles1 into trianglesAll
        forAll(surface1, facei)
        {
            facesAll[trianglei++] = surface1[facei];
        }
        label nRegions1 = surface1.patches().size();


        if (!mergeRegions)
        {
            Info<< "SurfaceA has " << nRegions1
                << " regions"
                << nl
                << "All region numbers in SurfaceB will be offset"
                << " by this amount" << nl << endl;
        }

        // Add (renumbered) surface2 triangles
        forAll(surface2, facei)
        {
            const labelledTri& tri = surface2[facei];

            labelledTri& destTri = facesAll[trianglei++];
            destTri[0] = tri[0] + points1.size();
            destTri[1] = tri[1] + points1.size();
            destTri[2] = tri[2] + points1.size();
            if (mergeRegions)
            {
                destTri.region() = tri.region();
            }
            else
            {
                destTri.region() = tri.region() + nRegions1;
            }
        }

        label nRegions2 = surface2.patches().size();

        geometricSurfacePatchList newPatches;

        if (mergeRegions)
        {
            // Overwrite
            newPatches.setSize(max(nRegions1, nRegions2));

            forAll(surface1.patches(), patchi)
            {
                newPatches[patchi] = surface1.patches()[patchi];
            }
            forAll(surface2.patches(), patchi)
            {
                newPatches[patchi] = surface2.patches()[patchi];
            }
            
            forAll(newPatches, patchi)
            {
                newPatches[patchi].name() = outFileName.name(true);
            }
        }
        else
        {
            Info<< "Regions from SurfaceA have been renumbered:"
                << nl
                << "    old\tnew" << nl;

            for (label regionI = 0; regionI < nRegions2; regionI++)
            {
                Info<< "    " << regionI << '\t' << regionI+nRegions1
                    << nl;
            }
            Info<< nl;

            newPatches.setSize(nRegions1 + nRegions2);

            label newPatchi = 0;

            forAll(surface1.patches(), patchi)
            {
                newPatches[newPatchi++] = surface1.patches()[patchi];
            }

            forAll(surface2.patches(), patchi)
            {
                newPatches[newPatchi++] = surface2.patches()[patchi];
            }
        }


        Info<< "New patches:" << nl;
        forAll(newPatches, patchi)
        {
            Info<< "    " << patchi << '\t' << newPatches[patchi].name() << nl;
        }
        Info<< endl;


        // Construct new surface mesh
        combinedSurf = triSurface(facesAll, newPatches, pointsAll);
        
        // Merge all common points and do some checks
        combinedSurf.cleanup(true);

        Info<< "Merged surface:" << endl;

        combinedSurf.writeStats(Info);

        Info<< endl;
        
        Info<< "---> END Merge" << mergeCount << endl;
        
        mergeCount++;
    }

    Info<< nl << "Total files merged : " << surfFielsNumb << endl;
    Info<< "Total recursively merging operations : " << mergeCount << endl;
    Info<< "Writing : " << outFileName << endl;

    // No need to 'group' while writing since all in correct order anyway.
    combinedSurf.write(outFileName);

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
