label npOffset = 0;

fileName path = args.rootPath()+"/"+args.globalCaseName();

Info << "path is: " << path << endl;

OFstream meshPointsFile(path/"constant"/"wankelPoints");

forAll(intakeDuctPoints, levi)
{
    forAll(intakeDuctPoints[levi], pointi)
    {
        meshPointsFile << "("
            << intakeDuctPoints[levi][pointi].x() << token::SPACE
            << intakeDuctPoints[levi][pointi].y() << token::SPACE
            << intakeDuctPoints[levi][pointi].z() << token::SPACE
            << ")" << endl;

    }

}


forAll(exhaustDuctPoints, levi)
{
    forAll(exhaustDuctPoints[levi], pointi)
    {
        meshPointsFile << "("
            << exhaustDuctPoints[levi][pointi].x() << token::SPACE
            << exhaustDuctPoints[levi][pointi].y() << token::SPACE
            << exhaustDuctPoints[levi][pointi].z() << token::SPACE
            << ")" << endl;

    }

}


forAll(sparkChamberPoints, ns)
{
    forAll(sparkChamberPoints[ns], levi)
    {
        forAll(sparkChamberPoints[ns][levi], pointi)
        {

            meshPointsFile << "("
                << sparkChamberPoints[ns][levi][pointi].x() << token::SPACE
                << sparkChamberPoints[ns][levi][pointi].y() << token::SPACE
                << sparkChamberPoints[ns][levi][pointi].z() << token::SPACE
                << ")" << endl;
        }
    }

}


labelList wankelPipeIndex(15);

forAll(wankelPipeIndex, wi)
{
    wankelPipeIndex[wi] = wi;
}

OFstream wankelBlocksFile(path/"constant"/"wankelBlocks");

PtrList<labelList> blocks(5);

forAll(blocks, blocki)
{
    blocks.set
    (
        blocki,
        new labelList(8,-1)
    );

}

blocks[0][0] = 0;
blocks[0][1] = 1;
blocks[0][2] = 3;
blocks[0][3] = 2;
blocks[0][4] = blocks[0][0]+8;
blocks[0][5] = blocks[0][1]+8;
blocks[0][6] = blocks[0][2]+8;
blocks[0][7] = blocks[0][3]+8;

blocks[1][0] = 3;
blocks[1][1] = 1;
blocks[1][2] = 7;
blocks[1][3] = 5;
blocks[1][4] = blocks[1][0]+8;
blocks[1][5] = blocks[1][1]+8;
blocks[1][6] = blocks[1][2]+8;
blocks[1][7] = blocks[1][3]+8;

blocks[2][0] = 5;
blocks[2][1] = 7;
blocks[2][2] = 6;
blocks[2][3] = 4;
blocks[2][4] = blocks[2][0]+8;
blocks[2][5] = blocks[2][1]+8;
blocks[2][6] = blocks[2][2]+8;
blocks[2][7] = blocks[2][3]+8;

blocks[3][0] = 0;
blocks[3][1] = 2;
blocks[3][2] = 4;
blocks[3][3] = 6;
blocks[3][4] = blocks[3][0]+8;
blocks[3][5] = blocks[3][1]+8;
blocks[3][6] = blocks[3][2]+8;
blocks[3][7] = blocks[3][3]+8;

blocks[4][0] = 2;
blocks[4][1] = 3;
blocks[4][2] = 5;
blocks[4][3] = 4;
blocks[4][4] = blocks[4][0]+8;
blocks[4][5] = blocks[4][1]+8;
blocks[4][6] = blocks[4][2]+8;
blocks[4][7] = blocks[4][3]+8;


// intake blocks

forAll(blocks, blocki)
{

    wankelBlocksFile << "hex (";
    forAll(blocks[blocki], idi)
    {
        wankelBlocksFile <<  blocks[blocki][idi] << token::SPACE;
    }
    wankelBlocksFile << ")" << token::SPACE

    << token::SPACE << "intakeCells" << token::SPACE  

    << "(" << Foam::name(nxyIntake) << token::SPACE
    << Foam::name(nxyIntake) << token::SPACE
    << Foam::name(nzIntake) << token::SPACE
    << ") simpleGrading (1 1 1)" << endl;

}

npOffset += 16;

forAll(blocks, blocki)
{

    wankelBlocksFile << "hex (";
    forAll(blocks[blocki], idi)
    {
        wankelBlocksFile <<  blocks[blocki][idi] + npOffset << token::SPACE;
    }
    wankelBlocksFile << ")" << token::SPACE

    << token::SPACE << "exhaustCells" << token::SPACE  

    << "(" << Foam::name(nxyIntake) << token::SPACE
    << Foam::name(nxyIntake) << token::SPACE
    << Foam::name(nzIntake) << token::SPACE
    << ") simpleGrading (1 1 1)" << endl;

}

for(label ns = 0; ns < nSparks; ns++)
{
    npOffset += 16;

    forAll(blocks, blocki)
    {

        wankelBlocksFile << "hex (";
        //forAll(blocks[blocki], idi)
        for(label idi = 4; idi < 8; idi++)
        {
            wankelBlocksFile <<  blocks[blocki][idi] + npOffset << token::SPACE;
        }
        for(label idi = 0; idi < 4; idi++)
        {
            wankelBlocksFile <<  blocks[blocki][idi] + npOffset << token::SPACE;
        }
        wankelBlocksFile << ")" << token::SPACE

        << token::SPACE << "sparkCells"  << token::SPACE  
    
        << "(" << Foam::name(nxySparks) << token::SPACE
        << Foam::name(nxySparks) << token::SPACE
        << Foam::name(nzSparks) << token::SPACE
        << ") simpleGrading (1 1 1)" << endl;

    }
}


OFstream wankelPLineFile(path/"constant"/"wankelPolyLines");

npOffset = 0;

#include "createPLinesIntake.H"
#include "createPLinesExhaust.H"
#include "createPLinesSparks.H"

#include "createBoundaryIntake.H"
#include "createBoundaryExhaust.H"
#include "createBoundarySpark.H"
