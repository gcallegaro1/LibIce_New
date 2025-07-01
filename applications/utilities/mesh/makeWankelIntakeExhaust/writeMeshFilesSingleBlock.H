label npOffset = 0;

fileName path = args.rootPath()+"/"+args.globalCaseName();

Info << "path is: " << path << endl;

OFstream meshPointsFile(path/"constant"/"wankelPointsSingleBlock");

forAll(singleBlockPoints, levi)
{
    forAll(singleBlockPoints[levi], pointi)
    {
        meshPointsFile << "("
            << singleBlockPoints[levi][pointi].x() << token::SPACE
            << singleBlockPoints[levi][pointi].y() << token::SPACE
            << singleBlockPoints[levi][pointi].z() << token::SPACE
            << ")" << endl;
    }

}


OFstream wankelBlocksFile(path/"constant"/"wankelBlocksSingleBlock");

PtrList<labelList> blocks(3);


forAll(blocks, blocki)
{
    blocks.set
    (
        blocki,
        new labelList(8,-1)
    );

}

blocks[0][0] = 1;
blocks[0][1] = 2;
blocks[0][2] = 5;
blocks[0][3] = 6;
blocks[0][4] = blocks[0][0]+8;
blocks[0][5] = blocks[0][1]+8;
blocks[0][6] = blocks[0][2]+8;
blocks[0][7] = blocks[0][3]+8;

blocks[1][0] = 0;
blocks[1][1] = 1;
blocks[1][2] = 6;
blocks[1][3] = 7;
blocks[1][4] = blocks[1][0]+8;
blocks[1][5] = blocks[1][1]+8;
blocks[1][6] = blocks[1][2]+8;
blocks[1][7] = blocks[1][3]+8;

blocks[2][0] = 2;
blocks[2][1] = 3;
blocks[2][2] = 4;
blocks[2][3] = 5;
blocks[2][4] = blocks[2][0]+8;
blocks[2][5] = blocks[2][1]+8;
blocks[2][6] = blocks[2][2]+8;
blocks[2][7] = blocks[2][3]+8;

if(includeSparks)
{

    blocks.setSize(4);

    for(label blocki = 3; blocki < 4; blocki++)
    {
        blocks.set
        (
            blocki,
            new labelList(8,-1)
        );
    }
            
    blocks[3][0] = 16;
    blocks[3][1] = 17;
    blocks[3][2] = 18;
    blocks[3][3] = 19;
    blocks[3][4] = blocks[3][0]+4;
    blocks[3][5] = blocks[3][1]+4;
    blocks[3][6] = blocks[3][2]+4;
    blocks[3][7] = blocks[3][3]+4;    
    
}

forAll(blocks, blocki)
{
    
    label nx = 0; 
    label ny = 0; 
    label nz = 0; 
    
    if(blocki == 0)
    {
        nx = nxSingleBlock;
        ny = nySingleBlock;
        nz = nzSingleBlock;
    }
    else if(blocki == 1)
    {
        nx = nxExtrudedExhaust;
        ny = nySingleBlock;
        nz = nzSingleBlock;
    }
    else if(blocki == 2)
    {
        nx = nxExtrudedIntake;
        ny = nySingleBlock;
        nz = nzSingleBlock;
    }
    else if(blocki == 3)
    {
        nx = nxSparkBlock;
        ny = nySparkBlock;
        nz = nzSparkBlock;
    }
    
    wankelBlocksFile << "hex (";
    forAll(blocks[blocki], idi)
    {
        wankelBlocksFile <<  blocks[blocki][idi] << token::SPACE;
    }
    wankelBlocksFile << ")" << token::SPACE

    //<< token::SPACE << "intakeExhaustCells" << token::SPACE
    << token::SPACE 

    << "(" << Foam::name(nx) << token::SPACE
    << Foam::name(ny) << token::SPACE
    << Foam::name(nz) << token::SPACE
    << ") simpleGrading (1 1 1)" << endl;

}

OFstream wankelPLineFile(path/"constant"/"wankelPolyLinesSingleBlock");

#include "createPLinesSingleBlock.H"



