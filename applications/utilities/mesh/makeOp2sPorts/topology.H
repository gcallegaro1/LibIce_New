
PtrList<labelList> pointsToProject(6);

forAll(pointsToProject, pointi)
{
    pointsToProject.set
    (
        pointi,
        new labelList(2,-1)
    );
}

pointsToProject[0][0] = 25;
pointsToProject[1][0] = 21;
pointsToProject[2][0] = 10;
pointsToProject[3][0] = 16;
pointsToProject[4][0] = 5;
pointsToProject[5][0] = 1;

pointsToProject[0][1] = 26;
pointsToProject[1][1] = 22;
pointsToProject[2][1] = 11;
pointsToProject[3][1] = 17;
pointsToProject[4][1] = 6;
pointsToProject[5][1] = 2;

const label nBlocks = 21;
const label nWallSides = 12;

PtrList<labelList> inletFaces(nBlocks);
PtrList<labelList> inletWallFaces(nWallSides);
PtrList<labelList> inletPortFaces(nBlocks);

forAll(inletFaces, facei)
{
    inletFaces.set
    (
        facei,
        new labelList(4,-1)
    );
}

forAll(inletWallFaces, facei)
{
    inletWallFaces.set
    (
        facei,
        new labelList(4,-1)
    );
}

forAll(inletPortFaces, facei)
{
    inletPortFaces.set
    (
        facei,
        new labelList(4,-1)
    );
}

inletFaces[0][0]=28;    inletFaces[0][1]=32;    inletFaces[0][2]=33;    inletFaces[0][3]=29;
inletFaces[1][0]=29;    inletFaces[1][1]=33;    inletFaces[1][2]=34;    inletFaces[1][3]=30;
inletFaces[2][0]=30;    inletFaces[2][1]=34;    inletFaces[2][2]=35;    inletFaces[2][3]=31;
inletFaces[3][0]=28;    inletFaces[3][1]=32;    inletFaces[3][2]=37;    inletFaces[3][3]=36;
inletFaces[4][0]=32;    inletFaces[4][1]=37;    inletFaces[4][2]=38;    inletFaces[4][3]=33;
inletFaces[5][0]=33;    inletFaces[5][1]=38;    inletFaces[5][2]=39;    inletFaces[5][3]=34;
inletFaces[6][0]=34;    inletFaces[6][1]=39;    inletFaces[6][2]=40;    inletFaces[6][3]=35;
inletFaces[7][0]=35;    inletFaces[7][1]=40;    inletFaces[7][2]=41;    inletFaces[7][3]=31;
inletFaces[8][0]=36;    inletFaces[8][1]=42;    inletFaces[8][2]=43;    inletFaces[8][3]=37;
inletFaces[9][0]=37;    inletFaces[9][1]=43;    inletFaces[9][2]=44;    inletFaces[9][3]=38;
inletFaces[10][0]=38;   inletFaces[10][1]=44;   inletFaces[10][2]=45;   inletFaces[10][3]=39;
inletFaces[11][0]=39;   inletFaces[11][1]=45;   inletFaces[11][2]=46;   inletFaces[11][3]=40;
inletFaces[12][0]=40;   inletFaces[12][1]=46;   inletFaces[12][2]=47;   inletFaces[12][3]=41;
inletFaces[13][0]=42;   inletFaces[13][1]=43;   inletFaces[13][2]=48;   inletFaces[13][3]=52;
inletFaces[14][0]=43;   inletFaces[14][1]=48;   inletFaces[14][2]=49;   inletFaces[14][3]=44;
inletFaces[15][0]=44;   inletFaces[15][1]=49;   inletFaces[15][2]=50;   inletFaces[15][3]=45;
inletFaces[16][0]=45;   inletFaces[16][1]=50;   inletFaces[16][2]=51;   inletFaces[16][3]=46;
inletFaces[17][0]=46;   inletFaces[17][1]=51;   inletFaces[17][2]=55;   inletFaces[17][3]=47;
inletFaces[18][0]=52;   inletFaces[18][1]=48;   inletFaces[18][2]=49;   inletFaces[18][3]=53;
inletFaces[19][0]=49;   inletFaces[19][1]=53;   inletFaces[19][2]=54;   inletFaces[19][3]=50;
inletFaces[20][0]=50;   inletFaces[20][1]=54;   inletFaces[20][2]=55;   inletFaces[20][3]=51;

inletWallFaces[0][0]=0; inletWallFaces[0][1]=1; inletWallFaces[0][2]=29;    inletWallFaces[0][3]=28;
inletWallFaces[1][0]=1; inletWallFaces[1][1]=2; inletWallFaces[1][2]=30;    inletWallFaces[1][3]=29;
inletWallFaces[2][0]=2; inletWallFaces[2][1]=3; inletWallFaces[2][2]=31;    inletWallFaces[2][3]=30;
inletWallFaces[3][0]=3; inletWallFaces[3][1]=13;    inletWallFaces[3][2]=41;    inletWallFaces[3][3]=31;
inletWallFaces[4][0]=13;    inletWallFaces[4][1]=19;    inletWallFaces[4][2]=47;    inletWallFaces[4][3]=41;
inletWallFaces[5][0]=19;    inletWallFaces[5][1]=27;    inletWallFaces[5][2]=55;    inletWallFaces[5][3]=47;
inletWallFaces[6][0]=27;    inletWallFaces[6][1]=26;    inletWallFaces[6][2]=54;    inletWallFaces[6][3]=55;
inletWallFaces[7][0]=26;    inletWallFaces[7][1]=25;    inletWallFaces[7][2]=53;    inletWallFaces[7][3]=54;
inletWallFaces[8][0]=25;    inletWallFaces[8][1]=24;    inletWallFaces[8][2]=52;    inletWallFaces[8][3]=53;
inletWallFaces[9][0]=24;    inletWallFaces[9][1]=14;    inletWallFaces[9][2]=42;    inletWallFaces[9][3]=52;
inletWallFaces[10][0]=14;   inletWallFaces[10][1]=8;    inletWallFaces[10][2]=36;   inletWallFaces[10][3]=42;
inletWallFaces[11][0]=8;    inletWallFaces[11][1]=0;    inletWallFaces[11][2]=28;   inletWallFaces[11][3]=36;

inletPortFaces[0][0]=0; inletPortFaces[0][1]=4; inletPortFaces[0][2]=5; inletPortFaces[0][3]=1;
inletPortFaces[1][0]=1; inletPortFaces[1][1]=5; inletPortFaces[1][2]=6; inletPortFaces[1][3]=2;
inletPortFaces[2][0]=2; inletPortFaces[2][1]=6; inletPortFaces[2][2]=7; inletPortFaces[2][3]=3;
inletPortFaces[3][0]=0; inletPortFaces[3][1]=4; inletPortFaces[3][2]=9; inletPortFaces[3][3]=8;
inletPortFaces[4][0]=4; inletPortFaces[4][1]=9; inletPortFaces[4][2]=10;    inletPortFaces[4][3]=5;
inletPortFaces[5][0]=5; inletPortFaces[5][1]=10;    inletPortFaces[5][2]=11;    inletPortFaces[5][3]=6;
inletPortFaces[6][0]=6; inletPortFaces[6][1]=11;    inletPortFaces[6][2]=12;    inletPortFaces[6][3]=7;
inletPortFaces[7][0]=7; inletPortFaces[7][1]=12;    inletPortFaces[7][2]=13;    inletPortFaces[7][3]=3;
inletPortFaces[8][0]=8; inletPortFaces[8][1]=14;    inletPortFaces[8][2]=15;    inletPortFaces[8][3]=9;
inletPortFaces[9][0]=9; inletPortFaces[9][1]=15;    inletPortFaces[9][2]=16;    inletPortFaces[9][3]=10;
inletPortFaces[10][0]=10;   inletPortFaces[10][1]=16;   inletPortFaces[10][2]=17;   inletPortFaces[10][3]=11;
inletPortFaces[11][0]=11;   inletPortFaces[11][1]=17;   inletPortFaces[11][2]=18;   inletPortFaces[11][3]=12;
inletPortFaces[12][0]=12;   inletPortFaces[12][1]=18;   inletPortFaces[12][2]=19;   inletPortFaces[12][3]=13;
inletPortFaces[13][0]=14;   inletPortFaces[13][1]=15;   inletPortFaces[13][2]=20;   inletPortFaces[13][3]=24;
inletPortFaces[14][0]=15;   inletPortFaces[14][1]=20;   inletPortFaces[14][2]=21;   inletPortFaces[14][3]=16;
inletPortFaces[15][0]=16;   inletPortFaces[15][1]=21;   inletPortFaces[15][2]=22;   inletPortFaces[15][3]=17;
inletPortFaces[16][0]=17;   inletPortFaces[16][1]=22;   inletPortFaces[16][2]=23;   inletPortFaces[16][3]=18;
inletPortFaces[17][0]=18;   inletPortFaces[17][1]=23;   inletPortFaces[17][2]=27;   inletPortFaces[17][3]=19;
inletPortFaces[18][0]=24;   inletPortFaces[18][1]=20;   inletPortFaces[18][2]=21;   inletPortFaces[18][3]=25;
inletPortFaces[19][0]=21;   inletPortFaces[19][1]=25;   inletPortFaces[19][2]=26;   inletPortFaces[19][3]=22;
inletPortFaces[20][0]=22;   inletPortFaces[20][1]=26;   inletPortFaces[20][2]=27;   inletPortFaces[20][3]=23;


const label nNozzBlocks = 5;

