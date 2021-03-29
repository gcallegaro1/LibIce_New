/*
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
*/

forAll(cylinderSlices, slicei)
{
    label actBlock = 0;

    curBlock = blocks.size();
    blocks.setSize(blocks.size()+1);
    sizes.setSize(sizes.size()+1);

    Info << "slice = " << slicei << endl;

    Info << "Creating oriented block (7), slice: " << slicei << endl;

    if(slicei < 7)
    {

        label a = 4; label b = 13; label c = 11; label d = 14;

        Info << "ptsPrechamber block 7: slice " << slicei << endl;

        Info << "pa = " << ptsPrechamber[pointLabelsInSlices[slicei][a]] << endl;
        Info << "pb = " << ptsPrechamber[pointLabelsInSlices[slicei][b]] << endl;
        Info << "pc = " << ptsPrechamber[pointLabelsInSlices[slicei][c]] << endl;
        Info << "pd = " << ptsPrechamber[pointLabelsInSlices[slicei][d]] << endl;

        Info << "pa L = " << pointLabelsInSlices[slicei][a] << endl;
        Info << "pb L = " << pointLabelsInSlices[slicei][b] << endl;
        Info << "pc L = " << pointLabelsInSlices[slicei][c] << endl;
        Info << "pd L = " << pointLabelsInSlices[slicei][d] << endl;

        #include "addCylBlocksAndArcsLiner.H"

        sizes[curBlock].append(cylMeshResX[cylMeshRes::CX4]);
        sizes[curBlock].append(nResInSlice[slicei]);
        sizes[curBlock].append(nz[2]);

//        blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
//        prechamberBlockStrings.append(blockString);

        blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
        blockString += " pistonCellZone ";
        blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
        prechamberBlockStrings.append(blockString);

    }
    else
    {

        label a = 4; label b = 13; label c = 11; label d = 14;

        Info << "ptsPrechamber block 7: slice " << slicei << endl;

        Info << "pa = " << ptsPrechamber[pointLabelsInSlices[slicei][a]] << endl;
        Info << "pb = " << ptsPrechamber[pointLabelsInSlices[slicei][b]] << endl;
        Info << "pc = " << ptsPrechamber[pointLabelsInSlices[slicei][c]] << endl;
        Info << "pd = " << ptsPrechamber[pointLabelsInSlices[slicei][d]] << endl;

        Info << "pa L = " << pointLabelsInSlices[slicei][a] << endl;
        Info << "pb L = " << pointLabelsInSlices[slicei][b] << endl;
        Info << "pc L = " << pointLabelsInSlices[slicei][c] << endl;
        Info << "pd L = " << pointLabelsInSlices[slicei][d] << endl;

        #include "addCylBlocksAndArcsLinerLast.H"

        sizes[curBlock].append(cylMeshResX[cylMeshRes::CX4]);
        sizes[curBlock].append(nResInSlice[slicei]);
        sizes[curBlock].append(nz[2]);

        //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
        //prechamberBlockStrings.append(blockString);

        blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
        blockString += " pistonCellZone ";
        blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
        prechamberBlockStrings.append(blockString);


    }

    actBlock  = actBlock + 1;

    Info << "Creating oriented block (8), slice: " << slicei << endl;
    curBlock = blocks.size();
    blocks.setSize(blocks.size()+1);
    sizes.setSize(sizes.size()+1);

    if(slicei < 7)
    {

        label a = 7; label b = 12; label c = 4; label d = 13;

        Info << "ptsPrechamber block 8: slice " << slicei << endl;

        Info << "pa = " << ptsPrechamber[pointLabelsInSlices[slicei][a]] << endl;
        Info << "pb = " << ptsPrechamber[pointLabelsInSlices[slicei][b]] << endl;
        Info << "pc = " << ptsPrechamber[pointLabelsInSlices[slicei][c]] << endl;
        Info << "pd = " << ptsPrechamber[pointLabelsInSlices[slicei][d]] << endl;

        Info << "pa L = " << pointLabelsInSlices[slicei][a] << endl;
        Info << "pb L = " << pointLabelsInSlices[slicei][b] << endl;
        Info << "pc L = " << pointLabelsInSlices[slicei][c] << endl;
        Info << "pd L = " << pointLabelsInSlices[slicei][d] << endl;


        #include "addCylBlocksAndArcsLiner.H"

        sizes[curBlock].append(cylMeshResX[cylMeshRes::CX4]);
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

        label a = 7; label b = 12; label c = 4; label d = 13;

        Info << "ptsPrechamber block 8: slice " << slicei << endl;

        Info << "pa = " << ptsPrechamber[pointLabelsInSlices[slicei][a]] << endl;
        Info << "pb = " << ptsPrechamber[pointLabelsInSlices[slicei][b]] << endl;
        Info << "pc = " << ptsPrechamber[pointLabelsInSlices[slicei][c]] << endl;
        Info << "pd = " << ptsPrechamber[pointLabelsInSlices[slicei][d]] << endl;

        Info << "pa L = " << pointLabelsInSlices[slicei][a] << endl;
        Info << "pb L = " << pointLabelsInSlices[slicei][b] << endl;
        Info << "pc L = " << pointLabelsInSlices[slicei][c] << endl;
        Info << "pd L = " << pointLabelsInSlices[slicei][d] << endl;

        #include "addCylBlocksAndArcsLinerLast.H"

        sizes[curBlock].append(cylMeshResX[cylMeshRes::CX4]);
        sizes[curBlock].append(nResInSlice[slicei]);
        sizes[curBlock].append(nz[1]);

        //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

        blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
        blockString += " headCellZone ";
        blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

        prechamberBlockStrings.append(blockString);

    }

    actBlock  = actBlock + 1;

    Info << "Creating oriented block (9), slice: " << slicei << endl;
    curBlock = blocks.size();
    blocks.setSize(blocks.size()+1);
    sizes.setSize(sizes.size()+1);

    if(slicei < 7)
    {

        label a = 13; label b = 17; label c = 14; label d = 18;

        Info << "ptsPrechamber block 9: slice " << slicei << endl;

        Info << "pa = " << ptsPrechamber[pointLabelsInSlices[slicei][a]] << endl;
        Info << "pb = " << ptsPrechamber[pointLabelsInSlices[slicei][b]] << endl;
        Info << "pc = " << ptsPrechamber[pointLabelsInSlices[slicei][c]] << endl;
        Info << "pd = " << ptsPrechamber[pointLabelsInSlices[slicei][d]] << endl;

        #include "addCylBlocksAndArcsLiner.H"

        sizes[curBlock].append(cylMeshResX[cylMeshRes::CX5]);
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

        label a = 13; label b = 17; label c = 14; label d = 18;

        Info << "ptsPrechamber block 9: slice " << slicei << endl;

        Info << "pa = " << ptsPrechamber[pointLabelsInSlices[slicei][a]] << endl;
        Info << "pb = " << ptsPrechamber[pointLabelsInSlices[slicei][b]] << endl;
        Info << "pc = " << ptsPrechamber[pointLabelsInSlices[slicei][c]] << endl;
        Info << "pd = " << ptsPrechamber[pointLabelsInSlices[slicei][d]] << endl;

        #include "addCylBlocksAndArcsLinerLast.H"

        sizes[curBlock].append(cylMeshResX[cylMeshRes::CX5]);
        sizes[curBlock].append(nResInSlice[slicei]);
        sizes[curBlock].append(nz[2]);

        //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
        //prechamberBlockStrings.append(blockString);

        blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
        blockString += " pistonCellZone ";
        blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

        prechamberBlockStrings.append(blockString);

    }

    actBlock  = actBlock + 1;

    Info << "Creating oriented block (10), slice: " << slicei << endl;
    curBlock = blocks.size();
    blocks.setSize(blocks.size()+1);
    sizes.setSize(sizes.size()+1);

    if(slicei < 7)
    {

        label a = 12; label b = 16; label c = 13; label d = 17;

        #include "addCylBlocksAndArcsLiner.H"

        sizes[curBlock].append(cylMeshResX[cylMeshRes::CX5]);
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

        label a = 12; label b = 16; label c = 13; label d = 17;

        #include "addCylBlocksAndArcsLinerLast.H"

        sizes[curBlock].append(cylMeshResX[cylMeshRes::CX5]);
        sizes[curBlock].append(nResInSlice[slicei]);
        sizes[curBlock].append(nz[1]);

        //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

        blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
        blockString += " headCellZone ";
        blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

        prechamberBlockStrings.append(blockString);

    }

    actBlock  = actBlock + 1;

    Info << "Creating oriented block (11), slice: " << slicei << endl;
    curBlock = blocks.size();
    blocks.setSize(blocks.size()+1);
    sizes.setSize(sizes.size()+1);

    if(slicei < 7)
    {

        label a = 17; label b = 21; label c = 18; label d = 22;

        #include "addCylBlocksAndArcsLiner.H"

        sizes[curBlock].append(cylMeshResX[cylMeshRes::CX6]);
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

        label a = 17; label b = 21; label c = 18; label d = 22;

        #include "addCylBlocksAndArcsLinerLast.H"

        sizes[curBlock].append(cylMeshResX[cylMeshRes::CX6]);
        sizes[curBlock].append(nResInSlice[slicei]);
        sizes[curBlock].append(nz[2]);

        //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
        //prechamberBlockStrings.append(blockString);

        blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
        blockString += " pistonCellZone ";
        blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
        prechamberBlockStrings.append(blockString);

    }

    actBlock  = actBlock + 1;

    Info << "Creating oriented block (12), slice: " << slicei << endl;
    curBlock = blocks.size();
    blocks.setSize(blocks.size()+1);
    sizes.setSize(sizes.size()+1);

    if(slicei < 7)
    {

        label a = 16; label b = 20; label c = 17; label d = 21;

        #include "addCylBlocksAndArcsLiner.H"

        sizes[curBlock].append(cylMeshResX[cylMeshRes::CX6]);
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

        label a = 16; label b = 20; label c = 17; label d = 21;

        #include "addCylBlocksAndArcsLinerLast.H"

        sizes[curBlock].append(cylMeshResX[cylMeshRes::CX6]);
        sizes[curBlock].append(nResInSlice[slicei]);
        sizes[curBlock].append(nz[1]);

        //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

        blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
        blockString += " headCellZone ";
        blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

        prechamberBlockStrings.append(blockString);

    }

    actBlock  = actBlock + 1;

    Info << "Creating oriented block (13), slice: " << slicei << endl;
    curBlock = blocks.size();
    blocks.setSize(blocks.size()+1);
    sizes.setSize(sizes.size()+1);

    if(slicei < 7)
    {

        label a = 14; label b = 18; label c = 15; label d = 19;

        #include "addCylBlocksAndArcsLiner.H"

        sizes[curBlock].append(cylMeshResX[cylMeshRes::CX5]);
        sizes[curBlock].append(nResInSlice[slicei]);
        sizes[curBlock].append(zCellsInLiner);

        //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

        blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
        blockString += " pistonCellZone ";
        blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

        prechamberBlockStrings.append(blockString);

    }
    else
    {

        label a = 14; label b = 18; label c = 15; label d = 19;

        #include "addCylBlocksAndArcsLinerLast.H"

        sizes[curBlock].append(cylMeshResX[cylMeshRes::CX5]);
        sizes[curBlock].append(nResInSlice[slicei]);
        sizes[curBlock].append(zCellsInLiner);

        //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

        blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
        blockString += " pistonCellZone ";
        blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

        prechamberBlockStrings.append(blockString);

    }

    actBlock = actBlock + 1;
/*
*/
}
