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

PtrList<labelList> blocks(1);


forAll(blocks, blocki)
{
    blocks.set
    (
        blocki,
        new labelList(8,-1)
    );

}


if(includeSparks)
{

            
    blocks[0][0] = 0;
    blocks[0][1] = 1;
    blocks[0][2] = 2;
    blocks[0][3] = 3;
    blocks[0][4] = blocks[0][0]+4;
    blocks[0][5] = blocks[0][1]+4;
    blocks[0][6] = blocks[0][2]+4;
    blocks[0][7] = blocks[0][3]+4;    
    
}

forAll(blocks, blocki)
{
    
    label nx = 0; 
    label ny = 0; 
    label nz = 0; 

    nx = nxSparkBlock;
    ny = nySparkBlock;
    nz = nzSparkBlock;
    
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



