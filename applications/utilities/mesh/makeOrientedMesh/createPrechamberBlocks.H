List<string> prechamberBlockStrings(0);

List<labelList> blocks(0);

List<labelList> sizes(0);

label curBlockHLevel = 0;
List<labelList> blockHLevels(0);
blockHLevels.append(labelList(0));

label deltaZBlock = (ptsPrechamber.size())/4;

label curBlockLayer = 0;

// BASE SET OF BLOCKS

// blocks inside

label curBlock = 0;
//blocks.append(new labelList(0, 2, 1, 8));
blocks.setSize(blocks.size()+1);
blocks[curBlock].append(0);
blocks[curBlock].append(2);
blocks[curBlock].append(1);
blocks[curBlock].append(8);
blocks[curBlock].append(blocks[curBlock][0]+deltaZBlock);
blocks[curBlock].append(blocks[curBlock][1]+deltaZBlock);
blocks[curBlock].append(blocks[curBlock][2]+deltaZBlock);
blocks[curBlock].append(blocks[curBlock][3]+deltaZBlock);
blockHLevels[curBlockHLevel].append(curBlock);


sizes.setSize(sizes.size()+1);

sizes[curBlock].append(n[0]);
sizes[curBlock].append(n[1]);
sizes[curBlock].append(nz[0]);



//string blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
string blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
blockString += " headCellZone ";
blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

prechamberBlockStrings.append(blockString);

Info << "prechamberBlockStrings = " << prechamberBlockStrings << endl;

curBlock = curBlock+1;

blocks.setSize(blocks.size()+1);
blocks[curBlock].append(0);
blocks[curBlock].append(4);
blocks[curBlock].append(3);
blocks[curBlock].append(2);
blocks[curBlock].append(blocks[curBlock][0]+deltaZBlock);
blocks[curBlock].append(blocks[curBlock][1]+deltaZBlock);
blocks[curBlock].append(blocks[curBlock][2]+deltaZBlock);
blocks[curBlock].append(blocks[curBlock][3]+deltaZBlock);
blockHLevels[curBlockHLevel].append(curBlock);
sizes.setSize(sizes.size()+1);
sizes[curBlock].append(n[2]);
sizes[curBlock].append(n[0]);
sizes[curBlock].append(nz[0]);


//blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
blockString += " headCellZone ";
blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

prechamberBlockStrings.append(blockString);

curBlock = curBlock+1;

blocks.setSize(blocks.size()+1);
sizes.setSize(sizes.size()+1);
blocks[curBlock].append(0);
blocks[curBlock].append(6);
blocks[curBlock].append(5);
blocks[curBlock].append(4);
blocks[curBlock].append(blocks[curBlock][0]+deltaZBlock);
blocks[curBlock].append(blocks[curBlock][1]+deltaZBlock);
blocks[curBlock].append(blocks[curBlock][2]+deltaZBlock);
blocks[curBlock].append(blocks[curBlock][3]+deltaZBlock);
blockHLevels[curBlockHLevel].append(curBlock);
sizes[curBlock].append(n[4]);
sizes[curBlock].append(n[2]);
sizes[curBlock].append(nz[0]);

//blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
blockString += " headCellZone ";
blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

prechamberBlockStrings.append(blockString);

curBlock = curBlock+1;

blocks.setSize(blocks.size()+1);
sizes.setSize(sizes.size()+1);

blocks[curBlock].append(7);
blocks[curBlock].append(6);
blocks[curBlock].append(0);
blocks[curBlock].append(8);
blocks[curBlock].append(blocks[curBlock][0]+deltaZBlock);
blocks[curBlock].append(blocks[curBlock][1]+deltaZBlock);
blocks[curBlock].append(blocks[curBlock][2]+deltaZBlock);
blocks[curBlock].append(blocks[curBlock][3]+deltaZBlock);
blockHLevels[curBlockHLevel].append(curBlock);
sizes[curBlock].append(n[1]);
sizes[curBlock].append(n[4]);
sizes[curBlock].append(nz[0]);

//blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
blockString += " headCellZone ";
blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

prechamberBlockStrings.append(blockString);

curBlock = curBlock+1;

// blocks outside
label nOutsideLayers = 2;
label deltaPoint = 8;

//mm = [m[0], m[1]]


for(label layeri = 0; layeri < nOutsideLayers; layeri++)
{
    blocks.setSize(blocks.size()+1);
    sizes.setSize(sizes.size()+1);

    blocks[curBlock].append(2+layeri*deltaPoint);
    blocks[curBlock].append(10+layeri*deltaPoint);
    blocks[curBlock].append(9+layeri*deltaPoint);
    blocks[curBlock].append(1+layeri*deltaPoint);
    blocks[curBlock].append(blocks[curBlock][0]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][1]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][2]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][3]+deltaZBlock);
    blockHLevels[curBlockHLevel].append(curBlock);

    //sizes.append([mm[layeri], n[1], nz[0]])

    sizes[curBlock].append(m[layeri]);
    sizes[curBlock].append(n[1]);
    sizes[curBlock].append(nz[0]);

    //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
    blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
    blockString += " headCellZone ";
    blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

    prechamberBlockStrings.append(blockString);
    curBlock = curBlock+1;

    blocks.setSize(blocks.size()+1);
    sizes.setSize(sizes.size()+1);

    //blocks.append([3+layeri*deltaPoint, 11+layeri*deltaPoint, 10+layeri*deltaPoint, 2+layeri*deltaPoint])
    blocks[curBlock].append(3+layeri*deltaPoint);
    blocks[curBlock].append(11+layeri*deltaPoint);
    blocks[curBlock].append(10+layeri*deltaPoint);
    blocks[curBlock].append(2+layeri*deltaPoint);
    blocks[curBlock].append(blocks[curBlock][0]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][1]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][2]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][3]+deltaZBlock);
    blockHLevels[curBlockHLevel].append(curBlock);

    //sizes.append([mm[layeri], n[2], nz[0]])

    sizes[curBlock].append(m[layeri]);
    sizes[curBlock].append(n[2]);
    sizes[curBlock].append(nz[0]);

    //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
    blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
    blockString += " headCellZone ";
    blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

    prechamberBlockStrings.append(blockString);
    curBlock = curBlock+1;

    blocks.setSize(blocks.size()+1);
    sizes.setSize(sizes.size()+1);

    //blocks.append([12+layeri*deltaPoint, 11+layeri*deltaPoint, 3+layeri*deltaPoint, 4+layeri*deltaPoint])
    blocks[curBlock].append(12+layeri*deltaPoint);
    blocks[curBlock].append(11+layeri*deltaPoint);
    blocks[curBlock].append(3+layeri*deltaPoint);
    blocks[curBlock].append(4+layeri*deltaPoint);
    blocks[curBlock].append(blocks[curBlock][0]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][1]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][2]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][3]+deltaZBlock);
    blockHLevels[curBlockHLevel].append(curBlock);

    //sizes.append([n[0], mm[layeri], nz[0]])
    sizes[curBlock].append(n[0]);
    sizes[curBlock].append(m[layeri]);
    sizes[curBlock].append(nz[0]);

    //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
    blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
    blockString += " headCellZone ";
    blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

    prechamberBlockStrings.append(blockString);
    curBlock = curBlock+1;

    blocks.setSize(blocks.size()+1);
    sizes.setSize(sizes.size()+1);

    //blocks.append([13+layeri*deltaPoint, 12+layeri*deltaPoint, 4+layeri*deltaPoint, 5+layeri*deltaPoint])
    blocks[curBlock].append(13+layeri*deltaPoint);
    blocks[curBlock].append(12+layeri*deltaPoint);
    blocks[curBlock].append(4+layeri*deltaPoint);
    blocks[curBlock].append(5+layeri*deltaPoint);
    blocks[curBlock].append(blocks[curBlock][0]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][1]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][2]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][3]+deltaZBlock);
    blockHLevels[curBlockHLevel].append(curBlock);

    //sizes.append([n[4], mm[layeri], nz[0]])
    sizes[curBlock].append(n[4]);
    sizes[curBlock].append(m[layeri]);
    sizes[curBlock].append(nz[0]);

    //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
    blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
    blockString += " headCellZone ";
    blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

    prechamberBlockStrings.append(blockString);
    curBlock = curBlock+1;

    blocks.setSize(blocks.size()+1);
    sizes.setSize(sizes.size()+1);


    //blocks.append([14+layeri*deltaPoint, 13+layeri*deltaPoint, 5+layeri*deltaPoint, 6+layeri*deltaPoint])
    blocks[curBlock].append(14+layeri*deltaPoint);
    blocks[curBlock].append(13+layeri*deltaPoint);
    blocks[curBlock].append(5+layeri*deltaPoint);
    blocks[curBlock].append(6+layeri*deltaPoint);
    blocks[curBlock].append(blocks[curBlock][0]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][1]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][2]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][3]+deltaZBlock);
    blockHLevels[curBlockHLevel].append(curBlock);

    //sizes.append([n[2], mm[layeri], nz[0]])
    sizes[curBlock].append(n[2]);
    sizes[curBlock].append(m[layeri]);
    sizes[curBlock].append(nz[0]);

    //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
    blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
    blockString += " headCellZone ";
    blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

    prechamberBlockStrings.append(blockString);
    curBlock = curBlock+1;

    blocks.setSize(blocks.size()+1);
    sizes.setSize(sizes.size()+1);

    //blocks.append([14+layeri*deltaPoint, 6+layeri*deltaPoint, 7+layeri*deltaPoint, 15+layeri*deltaPoint])
    blocks[curBlock].append(14+layeri*deltaPoint);
    blocks[curBlock].append(6+layeri*deltaPoint);
    blocks[curBlock].append(7+layeri*deltaPoint);
    blocks[curBlock].append(15+layeri*deltaPoint);
    blocks[curBlock].append(blocks[curBlock][0]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][1]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][2]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][3]+deltaZBlock);
    blockHLevels[curBlockHLevel].append(curBlock);

    //sizes.append([mm[layeri], n[1], nz[0]])
    sizes[curBlock].append(m[layeri]);
    sizes[curBlock].append(n[1]);
    sizes[curBlock].append(nz[0]);

    //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
    blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
    blockString += " headCellZone ";
    blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

    prechamberBlockStrings.append(blockString);
    curBlock = curBlock+1;

    blocks.setSize(blocks.size()+1);
    sizes.setSize(sizes.size()+1);

    //blocks.append([7+layeri*deltaPoint, 8+layeri*deltaPoint, 16+layeri*deltaPoint, 15+layeri*deltaPoint])
    blocks[curBlock].append(7+layeri*deltaPoint);
    blocks[curBlock].append(8+layeri*deltaPoint);
    blocks[curBlock].append(16+layeri*deltaPoint);
    blocks[curBlock].append(15+layeri*deltaPoint);
    blocks[curBlock].append(blocks[curBlock][0]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][1]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][2]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][3]+deltaZBlock);
    blockHLevels[curBlockHLevel].append(curBlock);

    //sizes.append([n[4], mm[layeri], nz[0]])
    sizes[curBlock].append(n[4]);
    sizes[curBlock].append(m[layeri]);
    sizes[curBlock].append(nz[0]);

    //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
    blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
    blockString += " headCellZone ";
    blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

    prechamberBlockStrings.append(blockString);
    curBlock = curBlock+1;

    blocks.setSize(blocks.size()+1);
    sizes.setSize(sizes.size()+1);

    //blocks.append([8+layeri*deltaPoint, 1+layeri*deltaPoint, 9+layeri*deltaPoint, 16+layeri*deltaPoint])
    blocks[curBlock].append(8+layeri*deltaPoint);
    blocks[curBlock].append(1+layeri*deltaPoint);
    blocks[curBlock].append(9+layeri*deltaPoint);
    blocks[curBlock].append(16+layeri*deltaPoint);
    blocks[curBlock].append(blocks[curBlock][0]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][1]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][2]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][3]+deltaZBlock);
    blockHLevels[curBlockHLevel].append(curBlock);

    //sizes.append([n[0], mm[layeri], nz[0]])
    sizes[curBlock].append(n[0]);
    sizes[curBlock].append(m[layeri]);
    sizes[curBlock].append(nz[0]);

    //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
    blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
    blockString += " headCellZone ";
    blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

    prechamberBlockStrings.append(blockString);
    curBlock = curBlock+1;

}

curBlockHLevel += 1;
blockHLevels.append(labelList(0));


// END BASE SET OF BLOCKS


// BLOCKS TO COVER THE PRECHAMBER


label deltaTop = 25;

blocks.setSize(blocks.size()+1);
sizes.setSize(sizes.size()+1);

//blocks.append([0+deltaTop, 2+deltaTop, 1+deltaTop, 8+deltaTop])
blocks[curBlock].append(0+deltaTop);
blocks[curBlock].append(2+deltaTop);
blocks[curBlock].append(1+deltaTop);
blocks[curBlock].append(8+deltaTop);

blocks[curBlock].append(blocks[curBlock][0]+deltaZBlock);
blocks[curBlock].append(blocks[curBlock][1]+deltaZBlock);
blocks[curBlock].append(blocks[curBlock][2]+deltaZBlock);
blocks[curBlock].append(blocks[curBlock][3]+deltaZBlock);
//sizes.append([n[0], n[1], nz[1]])
sizes[curBlock].append(n[0]);
sizes[curBlock].append(n[1]);
sizes[curBlock].append(nz[1]);
blockHLevels[curBlockHLevel].append(curBlock);



//blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
blockString += " headCellZone ";
blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

prechamberBlockStrings.append(blockString);

curBlock = curBlock+1;

blocks.setSize(blocks.size()+1);
sizes.setSize(sizes.size()+1);

//blocks.append([0+deltaTop, 4+deltaTop, 3+deltaTop, 2+deltaTop])
blocks[curBlock].append(0+deltaTop);
blocks[curBlock].append(4+deltaTop);
blocks[curBlock].append(3+deltaTop);
blocks[curBlock].append(2+deltaTop);

blocks[curBlock].append(blocks[curBlock][0]+deltaZBlock);
blocks[curBlock].append(blocks[curBlock][1]+deltaZBlock);
blocks[curBlock].append(blocks[curBlock][2]+deltaZBlock);
blocks[curBlock].append(blocks[curBlock][3]+deltaZBlock);
//sizes.append([n[2], n[0], nz[1]])
sizes[curBlock].append(n[2]);
sizes[curBlock].append(n[0]);
sizes[curBlock].append(nz[1]);
blockHLevels[curBlockHLevel].append(curBlock);

//blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
blockString += " headCellZone ";
blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

prechamberBlockStrings.append(blockString);


curBlock = curBlock+1;

blocks.setSize(blocks.size()+1);
sizes.setSize(sizes.size()+1);

//blocks.append([0+deltaTop, 6+deltaTop, 5+deltaTop, 4+deltaTop])
blocks[curBlock].append(0+deltaTop);
blocks[curBlock].append(6+deltaTop);
blocks[curBlock].append(5+deltaTop);
blocks[curBlock].append(4+deltaTop);
blocks[curBlock].append(blocks[curBlock][0]+deltaZBlock);
blocks[curBlock].append(blocks[curBlock][1]+deltaZBlock);
blocks[curBlock].append(blocks[curBlock][2]+deltaZBlock);
blocks[curBlock].append(blocks[curBlock][3]+deltaZBlock);
//sizes.append([n[4], n[2], nz[1]])
sizes[curBlock].append(n[4]);
sizes[curBlock].append(n[2]);
sizes[curBlock].append(nz[1]);
blockHLevels[curBlockHLevel].append(curBlock);

//blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
blockString += " headCellZone ";
blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

prechamberBlockStrings.append(blockString);

curBlock = curBlock+1;

blocks.setSize(blocks.size()+1);
sizes.setSize(sizes.size()+1);

//blocks.append([7+deltaTop, 6+deltaTop, 0+deltaTop, 8+deltaTop])
blocks[curBlock].append(7+deltaTop);
blocks[curBlock].append(6+deltaTop);
blocks[curBlock].append(0+deltaTop);
blocks[curBlock].append(8+deltaTop);

blocks[curBlock].append(blocks[curBlock][0]+deltaZBlock);
blocks[curBlock].append(blocks[curBlock][1]+deltaZBlock);
blocks[curBlock].append(blocks[curBlock][2]+deltaZBlock);
blocks[curBlock].append(blocks[curBlock][3]+deltaZBlock);
//sizes.append([n[1], n[4], nz[1]])
sizes[curBlock].append(n[1]);
sizes[curBlock].append(n[4]);
sizes[curBlock].append(nz[1]);
blockHLevels[curBlockHLevel].append(curBlock);

//blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
blockString += " headCellZone ";
blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

prechamberBlockStrings.append(blockString);

curBlock = curBlock+1;



for(label layeri = 0; layeri < nOutsideLayers; layeri++)
{

    blocks.setSize(blocks.size()+1);
    sizes.setSize(sizes.size()+1);

    //blocks.append([2+deltaTop+layeri*deltaPoint, 10+deltaTop+layeri*deltaPoint, 9+deltaTop+layeri*deltaPoint, 1+deltaTop+layeri*deltaPoint])

    blocks[curBlock].append(2+deltaTop+layeri*deltaPoint);
    blocks[curBlock].append(10+deltaTop+layeri*deltaPoint);
    blocks[curBlock].append(9+deltaTop+layeri*deltaPoint);
    blocks[curBlock].append(1+deltaTop+layeri*deltaPoint);

    blocks[curBlock].append(blocks[curBlock][0]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][1]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][2]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][3]+deltaZBlock);

    //sizes.append([mm[layeri], n[1], nz[1]])

    sizes[curBlock].append(m[layeri]);
    sizes[curBlock].append(n[1]);
    sizes[curBlock].append(nz[1]);
    blockHLevels[curBlockHLevel].append(curBlock);

    //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
    blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
    blockString += " headCellZone ";
    blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

    prechamberBlockStrings.append(blockString);
    curBlock = curBlock+1;

    blocks.setSize(blocks.size()+1);
    sizes.setSize(sizes.size()+1);

    //blocks.append([3+deltaTop+layeri*deltaPoint, 11+deltaTop+layeri*deltaPoint, 10+deltaTop+layeri*deltaPoint, 2+deltaTop+layeri*deltaPoint])

    blocks[curBlock].append(3+deltaTop+layeri*deltaPoint);
    blocks[curBlock].append(11+deltaTop+layeri*deltaPoint);
    blocks[curBlock].append(10+deltaTop+layeri*deltaPoint);
    blocks[curBlock].append(2+deltaTop+layeri*deltaPoint);

    blocks[curBlock].append(blocks[curBlock][0]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][1]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][2]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][3]+deltaZBlock);

    //sizes.append([mm[layeri], n[2], nz[1]])

    sizes[curBlock].append(m[layeri]);
    sizes[curBlock].append(n[2]);
    sizes[curBlock].append(nz[1]);
    blockHLevels[curBlockHLevel].append(curBlock);

    //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
    blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
    blockString += " headCellZone ";
    blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

    prechamberBlockStrings.append(blockString);
    curBlock = curBlock+1;

    blocks.setSize(blocks.size()+1);
    sizes.setSize(sizes.size()+1);

    //blocks.append([12+deltaTop+layeri*deltaPoint, 11+deltaTop+layeri*deltaPoint, 3+deltaTop+layeri*deltaPoint, 4+deltaTop+layeri*deltaPoint])

    blocks[curBlock].append(12+deltaTop+layeri*deltaPoint);
    blocks[curBlock].append(11+deltaTop+layeri*deltaPoint);
    blocks[curBlock].append(3+deltaTop+layeri*deltaPoint);
    blocks[curBlock].append(4+deltaTop+layeri*deltaPoint);

    blocks[curBlock].append(blocks[curBlock][0]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][1]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][2]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][3]+deltaZBlock);

    //sizes.append([n[0], mm[layeri], nz[1]])

    sizes[curBlock].append(n[0]);
    sizes[curBlock].append(m[layeri]);
    sizes[curBlock].append(nz[1]);
    blockHLevels[curBlockHLevel].append(curBlock);

    //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
    blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
    blockString += " headCellZone ";
    blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

    prechamberBlockStrings.append(blockString);
    curBlock = curBlock+1;

    blocks.setSize(blocks.size()+1);
    sizes.setSize(sizes.size()+1);

    //blocks.append([13+deltaTop+layeri*deltaPoint, 12+deltaTop+layeri*deltaPoint, 4+deltaTop+layeri*deltaPoint, 5+deltaTop+layeri*deltaPoint])

    blocks[curBlock].append(13+deltaTop+layeri*deltaPoint);
    blocks[curBlock].append(12+deltaTop+layeri*deltaPoint);
    blocks[curBlock].append(4+deltaTop+layeri*deltaPoint);
    blocks[curBlock].append(5+deltaTop+layeri*deltaPoint);

    blocks[curBlock].append(blocks[curBlock][0]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][1]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][2]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][3]+deltaZBlock);

    //sizes.append([n[4], mm[layeri], nz[1]])

    sizes[curBlock].append(n[4]);
    sizes[curBlock].append(m[layeri]);
    sizes[curBlock].append(nz[1]);
    blockHLevels[curBlockHLevel].append(curBlock);

    //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
    blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
    blockString += " headCellZone ";
    blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

    prechamberBlockStrings.append(blockString);
    curBlock = curBlock+1;

    blocks.setSize(blocks.size()+1);
    sizes.setSize(sizes.size()+1);

    //blocks.append([14+deltaTop+layeri*deltaPoint, 13+deltaTop+layeri*deltaPoint, 5+deltaTop+layeri*deltaPoint, 6+deltaTop+layeri*deltaPoint])

    blocks[curBlock].append(14+deltaTop+layeri*deltaPoint);
    blocks[curBlock].append(13+deltaTop+layeri*deltaPoint);
    blocks[curBlock].append(5+deltaTop+layeri*deltaPoint);
    blocks[curBlock].append(6+deltaTop+layeri*deltaPoint);

    blocks[curBlock].append(blocks[curBlock][0]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][1]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][2]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][3]+deltaZBlock);

    //sizes.append([n[2], mm[layeri], nz[1]])

    sizes[curBlock].append(n[2]);
    sizes[curBlock].append(m[layeri]);
    sizes[curBlock].append(nz[1]);
    blockHLevels[curBlockHLevel].append(curBlock);

    //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
    blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
    blockString += " headCellZone ";
    blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

    prechamberBlockStrings.append(blockString);
    curBlock = curBlock+1;

    blocks.setSize(blocks.size()+1);
    sizes.setSize(sizes.size()+1);

    //blocks.append([14+deltaTop+layeri*deltaPoint, 6+deltaTop+layeri*deltaPoint, 7+deltaTop+layeri*deltaPoint, 15+deltaTop+layeri*deltaPoint])

    blocks[curBlock].append(14+deltaTop+layeri*deltaPoint);
    blocks[curBlock].append(6+deltaTop+layeri*deltaPoint);
    blocks[curBlock].append(7+deltaTop+layeri*deltaPoint);
    blocks[curBlock].append(15+deltaTop+layeri*deltaPoint);

    blocks[curBlock].append(blocks[curBlock][0]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][1]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][2]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][3]+deltaZBlock);

    //sizes.append([mm[layeri], n[1], nz[1]])

    sizes[curBlock].append(m[layeri]);
    sizes[curBlock].append(n[1]);
    sizes[curBlock].append(nz[1]);
    blockHLevels[curBlockHLevel].append(curBlock);

    //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
    blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
    blockString += " headCellZone ";
    blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

    prechamberBlockStrings.append(blockString);
    curBlock = curBlock+1;

    blocks.setSize(blocks.size()+1);
    sizes.setSize(sizes.size()+1);

    //blocks.append([7+deltaTop+layeri*deltaPoint, 8+deltaTop+layeri*deltaPoint, 16+deltaTop+layeri*deltaPoint, 15+deltaTop+layeri*deltaPoint])

    blocks[curBlock].append(7+deltaTop+layeri*deltaPoint);
    blocks[curBlock].append(8+deltaTop+layeri*deltaPoint);
    blocks[curBlock].append(16+deltaTop+layeri*deltaPoint);
    blocks[curBlock].append(15+deltaTop+layeri*deltaPoint);

    blocks[curBlock].append(blocks[curBlock][0]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][1]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][2]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][3]+deltaZBlock);

    //sizes.append([n[4], mm[layeri], nz[1]])

    sizes[curBlock].append(n[4]);
    sizes[curBlock].append(m[layeri]);
    sizes[curBlock].append(nz[1]);
    blockHLevels[curBlockHLevel].append(curBlock);

    //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
    blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
    blockString += " headCellZone ";
    blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

    prechamberBlockStrings.append(blockString);
    curBlock = curBlock+1;

    blocks.setSize(blocks.size()+1);
    sizes.setSize(sizes.size()+1);

    //blocks.append([8+deltaTop+layeri*deltaPoint, 1+deltaTop+layeri*deltaPoint, 9+deltaTop+layeri*deltaPoint, 16+deltaTop+layeri*deltaPoint])

    blocks[curBlock].append(8+deltaTop+layeri*deltaPoint);
    blocks[curBlock].append(1+deltaTop+layeri*deltaPoint);
    blocks[curBlock].append(9+deltaTop+layeri*deltaPoint);
    blocks[curBlock].append(16+deltaTop+layeri*deltaPoint);

    blocks[curBlock].append(blocks[curBlock][0]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][1]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][2]+deltaZBlock);
    blocks[curBlock].append(blocks[curBlock][3]+deltaZBlock);

    //sizes.append([n[0], mm[layeri], nz[1]])

    sizes[curBlock].append(n[0]);
    sizes[curBlock].append(m[layeri]);
    sizes[curBlock].append(nz[1]);
    blockHLevels[curBlockHLevel].append(curBlock);

    //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
    blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
    blockString += " headCellZone ";
    blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

    prechamberBlockStrings.append(blockString);
    curBlock = curBlock+1;

}




// BOTTOM BLOCKS: FROM HOLES to PISTON


curBlockHLevel += 1;
blockHLevels.append(labelList(0));

label deltaPiston = 75;

blocks.setSize(blocks.size()+1);
sizes.setSize(sizes.size()+1);

//blocks.append([0+deltaPiston, 2+deltaPiston, 1+deltaPiston, 8+deltaPiston])
blocks[curBlock].append(0+deltaPiston);
blocks[curBlock].append(2+deltaPiston);
blocks[curBlock].append(1+deltaPiston);
blocks[curBlock].append(8+deltaPiston);
blocks[curBlock].append(blocks[curBlock][0]-deltaPiston);
blocks[curBlock].append(blocks[curBlock][1]-deltaPiston);
blocks[curBlock].append(blocks[curBlock][2]-deltaPiston);
blocks[curBlock].append(blocks[curBlock][3]-deltaPiston);
//sizes.append([n[0], n[1], nz[2]])
sizes[curBlock].append(n[0]);
sizes[curBlock].append(n[1]);
sizes[curBlock].append(nz[2]);
blockHLevels[curBlockHLevel].append(curBlock);

//blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
blockString += " pistonCellZone ";
blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

prechamberBlockStrings.append(blockString);

curBlock = curBlock+1;

blocks.setSize(blocks.size()+1);
sizes.setSize(sizes.size()+1);


//blocks.append([0+deltaPiston, 4+deltaPiston, 3+deltaPiston, 2+deltaPiston])
blocks[curBlock].append(0+deltaPiston);
blocks[curBlock].append(4+deltaPiston);
blocks[curBlock].append(3+deltaPiston);
blocks[curBlock].append(2+deltaPiston);
blocks[curBlock].append(blocks[curBlock][0]-deltaPiston);
blocks[curBlock].append(blocks[curBlock][1]-deltaPiston);
blocks[curBlock].append(blocks[curBlock][2]-deltaPiston);
blocks[curBlock].append(blocks[curBlock][3]-deltaPiston);
//sizes.append([n[2], n[0], nz[2]])
sizes[curBlock].append(n[2]);
sizes[curBlock].append(n[0]);
sizes[curBlock].append(nz[2]);
blockHLevels[curBlockHLevel].append(curBlock);

//blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
blockString += " pistonCellZone ";
blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

prechamberBlockStrings.append(blockString);


curBlock = curBlock+1;

blocks.setSize(blocks.size()+1);
sizes.setSize(sizes.size()+1);

//blocks.append([0+deltaPiston, 6+deltaPiston, 5+deltaPiston, 4+deltaPiston])
blocks[curBlock].append(0+deltaPiston);
blocks[curBlock].append(6+deltaPiston);
blocks[curBlock].append(5+deltaPiston);
blocks[curBlock].append(4+deltaPiston);
blocks[curBlock].append(blocks[curBlock][0]-deltaPiston);
blocks[curBlock].append(blocks[curBlock][1]-deltaPiston);
blocks[curBlock].append(blocks[curBlock][2]-deltaPiston);
blocks[curBlock].append(blocks[curBlock][3]-deltaPiston);
//sizes.append([n[4], n[2], nz[2]])
sizes[curBlock].append(n[4]);
sizes[curBlock].append(n[2]);
sizes[curBlock].append(nz[2]);
blockHLevels[curBlockHLevel].append(curBlock);

//blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
blockString += " pistonCellZone ";
blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

prechamberBlockStrings.append(blockString);

curBlock = curBlock+1;

blocks.setSize(blocks.size()+1);
sizes.setSize(sizes.size()+1);

//blocks.append([7+deltaPiston, 6+deltaPiston, 0+deltaPiston, 8+deltaPiston])
blocks[curBlock].append(7+deltaPiston);
blocks[curBlock].append(6+deltaPiston);
blocks[curBlock].append(0+deltaPiston);
blocks[curBlock].append(8+deltaPiston);
blocks[curBlock].append(blocks[curBlock][0]-deltaPiston);
blocks[curBlock].append(blocks[curBlock][1]-deltaPiston);
blocks[curBlock].append(blocks[curBlock][2]-deltaPiston);
blocks[curBlock].append(blocks[curBlock][3]-deltaPiston);
//sizes.append([n[1], n[4], nz[2]])
sizes[curBlock].append(n[1]);
sizes[curBlock].append(n[4]);
sizes[curBlock].append(nz[2]);
blockHLevels[curBlockHLevel].append(curBlock);

//blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
blockString += " pistonCellZone ";
blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

prechamberBlockStrings.append(blockString);

curBlock = curBlock+1;


for(label layeri = 0; layeri < nOutsideLayers; layeri++)
{
    blocks.setSize(blocks.size()+1);
    sizes.setSize(sizes.size()+1);

    //blocks.append([2+deltaPiston+layeri*deltaPoint, 10+deltaPiston+layeri*deltaPoint, 9+deltaPiston+layeri*deltaPoint, 1+deltaPiston+layeri*deltaPoint])
    blocks[curBlock].append(2+deltaPiston+layeri*deltaPoint);
    blocks[curBlock].append(10+deltaPiston+layeri*deltaPoint);
    blocks[curBlock].append(9+deltaPiston+layeri*deltaPoint);
    blocks[curBlock].append(1+deltaPiston+layeri*deltaPoint);
    blocks[curBlock].append(blocks[curBlock][0]-deltaPiston);
    blocks[curBlock].append(blocks[curBlock][1]-deltaPiston);
    blocks[curBlock].append(blocks[curBlock][2]-deltaPiston);
    blocks[curBlock].append(blocks[curBlock][3]-deltaPiston);

    //sizes.append([mm[layeri], n[1], nz[2]])
    sizes[curBlock].append(m[layeri]);
    sizes[curBlock].append(n[1]);
    sizes[curBlock].append(nz[2]);
    blockHLevels[curBlockHLevel].append(curBlock);

    //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
    blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
    blockString += " pistonCellZone ";
    blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

    prechamberBlockStrings.append(blockString);
    curBlock = curBlock+1;

    blocks.setSize(blocks.size()+1);
    sizes.setSize(sizes.size()+1);

    //blocks.append([3+deltaPiston+layeri*deltaPoint, 11+deltaPiston+layeri*deltaPoint, 10+deltaPiston+layeri*deltaPoint, 2+deltaPiston+layeri*deltaPoint])
    blocks[curBlock].append(3+deltaPiston+layeri*deltaPoint);
    blocks[curBlock].append(11+deltaPiston+layeri*deltaPoint);
    blocks[curBlock].append(10+deltaPiston+layeri*deltaPoint);
    blocks[curBlock].append(2+deltaPiston+layeri*deltaPoint);
    blocks[curBlock].append(blocks[curBlock][0]-deltaPiston);
    blocks[curBlock].append(blocks[curBlock][1]-deltaPiston);
    blocks[curBlock].append(blocks[curBlock][2]-deltaPiston);
    blocks[curBlock].append(blocks[curBlock][3]-deltaPiston);

    //sizes.append([mm[layeri], n[2], nz[2]])
    sizes[curBlock].append(m[layeri]);
    sizes[curBlock].append(n[2]);
    sizes[curBlock].append(nz[2]);
    blockHLevels[curBlockHLevel].append(curBlock);

    //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
    blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
    blockString += " pistonCellZone ";
    blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

    prechamberBlockStrings.append(blockString);
    curBlock = curBlock+1;

    blocks.setSize(blocks.size()+1);
    sizes.setSize(sizes.size()+1);

    //blocks.append([12+deltaPiston+layeri*deltaPoint, 11+deltaPiston+layeri*deltaPoint, 3+deltaPiston+layeri*deltaPoint, 4+deltaPiston+layeri*deltaPoint])
    blocks[curBlock].append(12+deltaPiston+layeri*deltaPoint);
    blocks[curBlock].append(11+deltaPiston+layeri*deltaPoint);
    blocks[curBlock].append(3+deltaPiston+layeri*deltaPoint);
    blocks[curBlock].append(4+deltaPiston+layeri*deltaPoint);
    blocks[curBlock].append(blocks[curBlock][0]-deltaPiston);
    blocks[curBlock].append(blocks[curBlock][1]-deltaPiston);
    blocks[curBlock].append(blocks[curBlock][2]-deltaPiston);
    blocks[curBlock].append(blocks[curBlock][3]-deltaPiston);

    //sizes.append([n[0], mm[layeri], nz[2]])
    sizes[curBlock].append(n[0]);
    sizes[curBlock].append(m[layeri]);
    sizes[curBlock].append(nz[2]);
    blockHLevels[curBlockHLevel].append(curBlock);

    //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
    blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
    blockString += " pistonCellZone ";
    blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

    prechamberBlockStrings.append(blockString);
    curBlock = curBlock+1;

    blocks.setSize(blocks.size()+1);
    sizes.setSize(sizes.size()+1);

    //blocks.append([13+deltaPiston+layeri*deltaPoint, 12+deltaPiston+layeri*deltaPoint, 4+deltaPiston+layeri*deltaPoint, 5+deltaPiston+layeri*deltaPoint])
    blocks[curBlock].append(13+deltaPiston+layeri*deltaPoint);
    blocks[curBlock].append(12+deltaPiston+layeri*deltaPoint);
    blocks[curBlock].append(4+deltaPiston+layeri*deltaPoint);
    blocks[curBlock].append(5+deltaPiston+layeri*deltaPoint);
    blocks[curBlock].append(blocks[curBlock][0]-deltaPiston);
    blocks[curBlock].append(blocks[curBlock][1]-deltaPiston);
    blocks[curBlock].append(blocks[curBlock][2]-deltaPiston);
    blocks[curBlock].append(blocks[curBlock][3]-deltaPiston);

    //sizes.append([n[4], mm[layeri], nz[2]])
    sizes[curBlock].append(n[4]);
    sizes[curBlock].append(m[layeri]);
    sizes[curBlock].append(nz[2]);
    blockHLevels[curBlockHLevel].append(curBlock);

    //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
    blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
    blockString += " pistonCellZone ";
    blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

    prechamberBlockStrings.append(blockString);
    curBlock = curBlock+1;

    blocks.setSize(blocks.size()+1);
    sizes.setSize(sizes.size()+1);

    //blocks.append([14+deltaPiston+layeri*deltaPoint, 13+deltaPiston+layeri*deltaPoint, 5+deltaPiston+layeri*deltaPoint, 6+deltaPiston+layeri*deltaPoint])
    blocks[curBlock].append(14+deltaPiston+layeri*deltaPoint);
    blocks[curBlock].append(13+deltaPiston+layeri*deltaPoint);
    blocks[curBlock].append(5+deltaPiston+layeri*deltaPoint);
    blocks[curBlock].append(6+deltaPiston+layeri*deltaPoint);
    blocks[curBlock].append(blocks[curBlock][0]-deltaPiston);
    blocks[curBlock].append(blocks[curBlock][1]-deltaPiston);
    blocks[curBlock].append(blocks[curBlock][2]-deltaPiston);
    blocks[curBlock].append(blocks[curBlock][3]-deltaPiston);

    //sizes.append([n[2], mm[layeri], nz[2]])
    sizes[curBlock].append(n[2]);
    sizes[curBlock].append(m[layeri]);
    sizes[curBlock].append(nz[2]);
    blockHLevels[curBlockHLevel].append(curBlock);

    //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
    blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
    blockString += " pistonCellZone ";
    blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

    prechamberBlockStrings.append(blockString);
    curBlock = curBlock+1;

    blocks.setSize(blocks.size()+1);
    sizes.setSize(sizes.size()+1);

    //blocks.append([14+deltaPiston+layeri*deltaPoint, 6+deltaPiston+layeri*deltaPoint, 7+deltaPiston+layeri*deltaPoint, 15+deltaPiston+layeri*deltaPoint])
    blocks[curBlock].append(14+deltaPiston+layeri*deltaPoint);
    blocks[curBlock].append(6+deltaPiston+layeri*deltaPoint);
    blocks[curBlock].append(7+deltaPiston+layeri*deltaPoint);
    blocks[curBlock].append(15+deltaPiston+layeri*deltaPoint);
    blocks[curBlock].append(blocks[curBlock][0]-deltaPiston);
    blocks[curBlock].append(blocks[curBlock][1]-deltaPiston);
    blocks[curBlock].append(blocks[curBlock][2]-deltaPiston);
    blocks[curBlock].append(blocks[curBlock][3]-deltaPiston);

    //sizes.append([mm[layeri], n[1], nz[2]])
    sizes[curBlock].append(m[layeri]);
    sizes[curBlock].append(n[1]);
    sizes[curBlock].append(nz[2]);
    blockHLevels[curBlockHLevel].append(curBlock);

    //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
    blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
    blockString += " pistonCellZone ";
    blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

    prechamberBlockStrings.append(blockString);
    curBlock = curBlock+1;

    blocks.setSize(blocks.size()+1);
    sizes.setSize(sizes.size()+1);

    //blocks.append([7+deltaPiston+layeri*deltaPoint, 8+deltaPiston+layeri*deltaPoint, 16+deltaPiston+layeri*deltaPoint, 15+deltaPiston+layeri*deltaPoint])
    blocks[curBlock].append(7+deltaPiston+layeri*deltaPoint);
    blocks[curBlock].append(8+deltaPiston+layeri*deltaPoint);
    blocks[curBlock].append(16+deltaPiston+layeri*deltaPoint);
    blocks[curBlock].append(15+deltaPiston+layeri*deltaPoint);
    blocks[curBlock].append(blocks[curBlock][0]-deltaPiston);
    blocks[curBlock].append(blocks[curBlock][1]-deltaPiston);
    blocks[curBlock].append(blocks[curBlock][2]-deltaPiston);
    blocks[curBlock].append(blocks[curBlock][3]-deltaPiston);

    //sizes.append([n[4], mm[layeri], nz[2]])
    sizes[curBlock].append(n[4]);
    sizes[curBlock].append(m[layeri]);
    sizes[curBlock].append(nz[2]);
    blockHLevels[curBlockHLevel].append(curBlock);

    //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
    blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
    blockString += " pistonCellZone ";
    blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

    prechamberBlockStrings.append(blockString);
    curBlock = curBlock+1;

    blocks.setSize(blocks.size()+1);
    sizes.setSize(sizes.size()+1);

    //blocks.append([8+deltaPiston+layeri*deltaPoint, 1+deltaPiston+layeri*deltaPoint, 9+deltaPiston+layeri*deltaPoint, 16+deltaPiston+layeri*deltaPoint])
    blocks[curBlock].append(8+deltaPiston+layeri*deltaPoint);
    blocks[curBlock].append(1+deltaPiston+layeri*deltaPoint);
    blocks[curBlock].append(9+deltaPiston+layeri*deltaPoint);
    blocks[curBlock].append(16+deltaPiston+layeri*deltaPoint);
    blocks[curBlock].append(blocks[curBlock][0]-deltaPiston);
    blocks[curBlock].append(blocks[curBlock][1]-deltaPiston);
    blocks[curBlock].append(blocks[curBlock][2]-deltaPiston);
    blocks[curBlock].append(blocks[curBlock][3]-deltaPiston);

    //sizes.append([n[0], mm[layeri], nz[2]])
    sizes[curBlock].append(n[0]);
    sizes[curBlock].append(m[layeri]);
    sizes[curBlock].append(nz[2]);
    blockHLevels[curBlockHLevel].append(curBlock);

    //blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ") (" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";
    blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
    blockString += " pistonCellZone ";
    blockString += "(" + Foam::name(sizes[curBlock][0]) + " " + Foam::name(sizes[curBlock][1]) + " " + Foam::name(sizes[curBlock][2]) + ") simpleGrading (1 1 1)";

    prechamberBlockStrings.append(blockString);
    curBlock = curBlock+1;
}

