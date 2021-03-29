
List<labelList> arcPoints(0);
vectorField arcR(0);


labelList nResInSlice(8);
nResInSlice[0] = n[1];
nResInSlice[1] = n[2];
nResInSlice[2] = n[0];
nResInSlice[3] = n[4];
nResInSlice[4] = n[2];
nResInSlice[5] = n[1];
nResInSlice[6] = n[4];
nResInSlice[7] = n[0];


forAll(cylinderSlices, slicei)
{
    curBlock = blocks.size();
    blocks.setSize(blocks.size()+1);
    sizes.setSize(sizes.size()+1);

    Info << "slice = " << slicei << endl;

    Info << "Creating oriented block (1), slice: " << slicei << endl;

    if(slicei < 7)
    {

        label a = 2; label b = 3; label c = 0; label d = 1;

        #include "addCylBlocksAndArcs.H"

        sizes[curBlock].append(cylMeshResX[cylMeshRes::CX0]);
        sizes[curBlock].append(nResInSlice[slicei]);
        sizes[curBlock].append(nz[0]);

        //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

        blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
        blockString += " headCellZone ";
        blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

        prechamberBlockStrings.append(blockString);

    }
    else
    {

        label a = 2; label b = 3; label c = 0; label d = 1;

        #include "addCylBlocksAndArcsLast.H"

        sizes[curBlock].append(cylMeshResX[cylMeshRes::CX0]);
        sizes[curBlock].append(nResInSlice[slicei]);
        sizes[curBlock].append(nz[0]);

        //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

        blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
        blockString += " headCellZone ";
        blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

        prechamberBlockStrings.append(blockString);

    }

    Info << "Creating block (3), slice: " << slicei << endl;
    curBlock = blocks.size();
    blocks.setSize(blocks.size()+1);
    sizes.setSize(sizes.size()+1);


    if(slicei < 7)
    {

        label a = 0; label b = 1; label c = 8; label d = 9;

        #include "addCylBlocksAndArcs.H"

        sizes[curBlock].append(cylMeshResX[cylMeshRes::CX0]);
        sizes[curBlock].append(nResInSlice[slicei]);
        sizes[curBlock].append(nz[2]);

        blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
        blockString += " pistonCellZone ";
        blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

        prechamberBlockStrings.append(blockString);

    }
    else
    {

        label a = 0; label b = 1; label c = 8; label d = 9;

        #include "addCylBlocksAndArcsLast.H"

        sizes[curBlock].append(cylMeshResX[cylMeshRes::CX0]);
        sizes[curBlock].append(nResInSlice[slicei]);
        sizes[curBlock].append(nz[2]);

//        blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
//        prechamberBlockStrings.append(blockString);

        blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
        blockString += " pistonCellZone ";
        blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

        prechamberBlockStrings.append(blockString);

    }


    Info << "Creating block (4), slice: " << slicei << endl;
    curBlock = blocks.size();
    blocks.setSize(blocks.size()+1);
    sizes.setSize(sizes.size()+1);


    if(slicei < 7)
    {

        label a = 1; label b = 3; label c = 9; label d = 10;

        #include "addCylBlocksAndArcs.H"
        sizes[curBlock].append(nz[0]);
        sizes[curBlock].append(nResInSlice[slicei]);
        sizes[curBlock].append(nz[2]);

        //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
        //prechamberBlockStrings.append(blockString);

        blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
        blockString += " pistonCellZone ";
        blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

        prechamberBlockStrings.append(blockString);

    }
    else
    {

        label a = 1; label b = 3; label c = 9; label d = 10;

        #include "addCylBlocksAndArcsLast.H"

        sizes[curBlock].append(nz[0]);
        sizes[curBlock].append(nResInSlice[slicei]);
        sizes[curBlock].append(nz[2]);

        //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
        //prechamberBlockStrings.append(blockString);

        blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
        blockString += " pistonCellZone ";
        blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

        prechamberBlockStrings.append(blockString);

    }


    Info << "Creating block (5), slice: " << slicei << endl;
    curBlock = blocks.size();
    blocks.setSize(blocks.size()+1);
    sizes.setSize(sizes.size()+1);


    if(slicei < 7)
    {

        label a = 3; label b = 4; label c = 10; label d = 11;

        #include "addCylBlocksAndArcs.H"

        sizes[curBlock].append(cylMeshResX[cylMeshRes::CX3]);
        sizes[curBlock].append(nResInSlice[slicei]);
        sizes[curBlock].append(nz[2]);

        //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
        //prechamberBlockStrings.append(blockString);

        blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
        blockString += " pistonCellZone ";
        blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

        prechamberBlockStrings.append(blockString);

    }
    else
    {

        label a = 3; label b = 4; label c = 10; label d = 11;

        #include "addCylBlocksAndArcsLast.H"

        sizes[curBlock].append(cylMeshResX[cylMeshRes::CX3]);
        sizes[curBlock].append(nResInSlice[slicei]);
        sizes[curBlock].append(nz[2]);


        //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
        //prechamberBlockStrings.append(blockString);

        blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
        blockString += " pistonCellZone ";
        blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

        prechamberBlockStrings.append(blockString);

    }

    Info << "Creating block (6), slice: " << slicei << endl;
    curBlock = blocks.size();
    blocks.setSize(blocks.size()+1);
    sizes.setSize(sizes.size()+1);


    if(slicei < 7)
    {

        label a = 6; label b = 7; label c = 3; label d = 4;

        #include "addCylBlocksAndArcs.H"

        sizes[curBlock].append(cylMeshResX[cylMeshRes::CX3]);
        sizes[curBlock].append(nResInSlice[slicei]);
        sizes[curBlock].append(nz[1]);

        //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

        blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
        blockString += " headCellZone ";
        blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

        prechamberBlockStrings.append(blockString);

    }
    else
    {

        label a = 6; label b = 7; label c = 3; label d = 4;

        #include "addCylBlocksAndArcsLast.H"

        sizes[curBlock].append(cylMeshResX[cylMeshRes::CX3]);
        sizes[curBlock].append(nResInSlice[slicei]);
        sizes[curBlock].append(nz[1]);


        //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

        blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
        blockString += " headCellZone ";
        blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

        prechamberBlockStrings.append(blockString);

    }


    Info << "Creating block (1), slice: " << slicei << endl;
    curBlock = blocks.size();
    blocks.setSize(blocks.size()+1);
    sizes.setSize(sizes.size()+1);


    if(slicei < 7)
    {

        label a = 5; label b = 6; label c = 2; label d = 3;

        #include "addCylBlocksAndArcs.H"

        sizes[curBlock].append(cylMeshResX[cylMeshRes::CX0]);
        sizes[curBlock].append(nResInSlice[slicei]);
        sizes[curBlock].append(nz[1]);

        //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

        blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
        blockString += " headCellZone ";
        blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

        prechamberBlockStrings.append(blockString);

    }
    else
    {

        label a = 5; label b = 6; label c = 2; label d = 3;

        #include "addCylBlocksAndArcsLast.H"

        sizes[curBlock].append(cylMeshResX[cylMeshRes::CX0]);
        sizes[curBlock].append(nResInSlice[slicei]);
        sizes[curBlock].append(nz[1]);


        //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

        blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
        blockString += " headCellZone ";
        blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

        prechamberBlockStrings.append(blockString);

    }


}
