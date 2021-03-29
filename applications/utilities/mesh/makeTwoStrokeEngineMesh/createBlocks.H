List<string> prechamberBlockStrings(0);
string blockString;

label deltaBlock = 16;

label nBlockLevels = nLevels - 1;

List<labelList> blocks(0);

label curBlock = 0;

for(label i = 0; i < nBlockLevels; i++)
{

    blocks.append(labelList(0));
    blocks[curBlock].append(0 + i*deltaBlock);
    blocks[curBlock].append(1 + i*deltaBlock);
    blocks[curBlock].append(2 + i*deltaBlock);
    blocks[curBlock].append(3 + i*deltaBlock);
    blocks[curBlock].append(0 + (i+1)*deltaBlock);
    blocks[curBlock].append(1 + (i+1)*deltaBlock);
    blocks[curBlock].append(2 + (i+1)*deltaBlock);
    blocks[curBlock].append(3 + (i+1)*deltaBlock);

    blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
    blockString += " headCellZone ";
    blockString += "(" + Foam::name(deltax) + " " + Foam::name(deltax) + " " + Foam::name(deltaZ[i]) + ") simpleGrading (1 1 1)";

    prechamberBlockStrings.append(blockString);

    curBlock++;

    label nLayers = 3;

    label deltaLayer = 4;

    for(label j = 0; j < nLayers; j++)
    {

        bool addBlock = true;

        if(i > 2 && j > 0)
        {
            //addBlock = false;
        }

        if(addBlock)
        {

            blocks.append(labelList(0));
            blocks[curBlock].append(4+j*deltaLayer + i*deltaBlock);
            blocks[curBlock].append(5+j*deltaLayer + i*deltaBlock);
            blocks[curBlock].append(1+j*deltaLayer + i*deltaBlock);
            blocks[curBlock].append(0+j*deltaLayer + i*deltaBlock);
            blocks[curBlock].append(4+j*deltaLayer + (i+1)*deltaBlock);
            blocks[curBlock].append(5+j*deltaLayer + (i+1)*deltaBlock);
            blocks[curBlock].append(1+j*deltaLayer + (i+1)*deltaBlock);
            blocks[curBlock].append(0+j*deltaLayer + (i+1)*deltaBlock);

            blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
            blockString += " headCellZone ";
            blockString += "(" + Foam::name(deltax) + " " + Foam::name(deltaxr[j]) + " " + Foam::name(deltaZ[i]) + ") simpleGrading (1 1 1)";

            prechamberBlockStrings.append(blockString);

            curBlock++;

            blocks.append(labelList(0));
            blocks[curBlock].append(1+j*deltaLayer + i*deltaBlock);
            blocks[curBlock].append(5+j*deltaLayer + i*deltaBlock);
            blocks[curBlock].append(6+j*deltaLayer + i*deltaBlock);
            blocks[curBlock].append(2+j*deltaLayer + i*deltaBlock);
            blocks[curBlock].append(1+j*deltaLayer + (i+1)*deltaBlock);
            blocks[curBlock].append(5+j*deltaLayer + (i+1)*deltaBlock);
            blocks[curBlock].append(6+j*deltaLayer + (i+1)*deltaBlock);
            blocks[curBlock].append(2+j*deltaLayer + (i+1)*deltaBlock);

            blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
            blockString += " headCellZone ";
            blockString += "(" + Foam::name(deltaxr[j]) + " " + Foam::name(deltax) + " " + Foam::name(deltaZ[i]) + ") simpleGrading (1 1 1)";

            prechamberBlockStrings.append(blockString);

            curBlock++;


            blocks.append(labelList(0));
            blocks[curBlock].append(3+j*deltaLayer + i*deltaBlock);
            blocks[curBlock].append(2+j*deltaLayer + i*deltaBlock);
            blocks[curBlock].append(6+j*deltaLayer + i*deltaBlock);
            blocks[curBlock].append(7+j*deltaLayer + i*deltaBlock);
            blocks[curBlock].append(3+j*deltaLayer + (i+1)*deltaBlock);
            blocks[curBlock].append(2+j*deltaLayer + (i+1)*deltaBlock);
            blocks[curBlock].append(6+j*deltaLayer + (i+1)*deltaBlock);
            blocks[curBlock].append(7+j*deltaLayer + (i+1)*deltaBlock);

            blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
            blockString += " headCellZone ";
            blockString += "(" + Foam::name(deltax) + " " + Foam::name(deltaxr[j]) + " " + Foam::name(deltaZ[i]) + ") simpleGrading (1 1 1)";

            prechamberBlockStrings.append(blockString);

            curBlock++;

            blocks.append(labelList(0));
            blocks[curBlock].append(4+j*deltaLayer + i*deltaBlock);
            blocks[curBlock].append(0+j*deltaLayer + i*deltaBlock);
            blocks[curBlock].append(3+j*deltaLayer + i*deltaBlock);
            blocks[curBlock].append(7+j*deltaLayer + i*deltaBlock);
            blocks[curBlock].append(4+j*deltaLayer + (i+1)*deltaBlock);
            blocks[curBlock].append(0+j*deltaLayer + (i+1)*deltaBlock);
            blocks[curBlock].append(3+j*deltaLayer + (i+1)*deltaBlock);
            blocks[curBlock].append(7+j*deltaLayer + (i+1)*deltaBlock);

            blockString = "hex (" + Foam::name(blocks[curBlock][0]) + " " + Foam::name(blocks[curBlock][1]) + " " + Foam::name(blocks[curBlock][2]) + " " + Foam::name(blocks[curBlock][3]) + " " + Foam::name(blocks[curBlock][4]) + " " + Foam::name(blocks[curBlock][5]) + " "+  Foam::name(blocks[curBlock][6]) + " " + Foam::name(blocks[curBlock][7]) + ")" ;
            blockString += " headCellZone ";
            blockString += "(" + Foam::name(deltaxr[j]) + " " + Foam::name(deltax) + " " + Foam::name(deltaZ[i]) + ") simpleGrading (1 1 1)";

            prechamberBlockStrings.append(blockString);

            curBlock++;

        }

    }

}

forAll(blocks, blocki)
{
    Info << "blocks: " << blocki << " = " << blocks[blocki] << endl;
}
