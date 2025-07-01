PtrList<vectorField> singleBlockPoints(2);
forAll(singleBlockPoints, ipi)
{
    singleBlockPoints.set
    (
        ipi,
        new vectorField(8, vector::zero)
    );
}

singleBlockPoints[0][0].x() = xExhaust - deltaXExtrudedExhaust;
singleBlockPoints[0][1].x() = xExhaust;
singleBlockPoints[0][2].x() = xIntake;
singleBlockPoints[0][3].x() = xIntake + deltaXExtrudedIntake;
singleBlockPoints[0][4].x() = xIntake + deltaXExtrudedIntake;
singleBlockPoints[0][5].x() = xIntake;
singleBlockPoints[0][6].x() = xExhaust;
singleBlockPoints[0][7].x() = xExhaust - deltaXExtrudedExhaust;

singleBlockPoints[0][0].y() = yMin;
singleBlockPoints[0][1].y() = yMin;
singleBlockPoints[0][2].y() = yMin;
singleBlockPoints[0][3].y() = yMin;
singleBlockPoints[0][4].y() = yMax;
singleBlockPoints[0][5].y() = yMax;
singleBlockPoints[0][6].y() = yMax;
singleBlockPoints[0][7].y() = yMax;

singleBlockPoints[0][1].z() = interpolateXY(singleBlockPoints[0][1].x(), xStator, zStator);
singleBlockPoints[0][2].z() = interpolateXY(singleBlockPoints[0][2].x(), xStator, zStator);
singleBlockPoints[0][5].z() = interpolateXY(singleBlockPoints[0][5].x(), xStator, zStator);
singleBlockPoints[0][6].z() = interpolateXY(singleBlockPoints[0][6].x(), xStator, zStator);

singleBlockPoints[0][0].z() = singleBlockPoints[0][1].z();
singleBlockPoints[0][7].z() = singleBlockPoints[0][6].z();
singleBlockPoints[0][3].z() = singleBlockPoints[0][2].z();
singleBlockPoints[0][4].z() = singleBlockPoints[0][5].z();


singleBlockPoints[1][0].x() = xExhaust - deltaXExtrudedExhaust;
singleBlockPoints[1][1].x() = xExhaust;
singleBlockPoints[1][2].x() = xIntake;
singleBlockPoints[1][3].x() = xIntake + deltaXExtrudedIntake;

singleBlockPoints[1][4].x() = xIntake + deltaXExtrudedIntake;
singleBlockPoints[1][5].x() = xIntake;
singleBlockPoints[1][6].x() = xExhaust;
singleBlockPoints[1][7].x() = xExhaust - deltaXExtrudedExhaust;

singleBlockPoints[1][0].y() = yMin;
singleBlockPoints[1][1].y() = yMin;
singleBlockPoints[1][2].y() = yMin;
singleBlockPoints[1][3].y() = yMin;
singleBlockPoints[1][4].y() = yMax;
singleBlockPoints[1][5].y() = yMax;
singleBlockPoints[1][6].y() = yMax;
singleBlockPoints[1][7].y() = yMax;


singleBlockPoints[1][0].z() = zMax;
singleBlockPoints[1][1].z() = zMax;
singleBlockPoints[1][2].z() = zMax;
singleBlockPoints[1][3].z() = zMax;
singleBlockPoints[1][4].z() = zMax;
singleBlockPoints[1][5].z() = zMax;
singleBlockPoints[1][6].z() = zMax;
singleBlockPoints[1][7].z() = zMax;


forAll(singleBlockPoints, idpi)
{
    forAll(singleBlockPoints[idpi], pointi)
    {
        Info    << "x" << token::TAB << singleBlockPoints[idpi][pointi].x() << token::TAB
                << "y" << token::TAB << singleBlockPoints[idpi][pointi].y() << token::TAB
                << "z" << token::TAB << singleBlockPoints[idpi][pointi].z() << endl;
    }
}


if(includeSparks)
{

    singleBlockPoints.setSize(4);
    
    for(label ipi = 2; ipi < 4; ipi++)
    {
        singleBlockPoints.set
        (
            ipi,
            new vectorField(4, vector::zero)
        );
    }
    
    singleBlockPoints[2][0].x() = xInitSpark;
    singleBlockPoints[2][1].x() = xEndSpark;
    singleBlockPoints[2][2].x() = xEndSpark;
    singleBlockPoints[2][3].x() = xInitSpark;

    singleBlockPoints[2][0].z() = zMinSpark;
    singleBlockPoints[2][1].z() = zMinSpark;
    singleBlockPoints[2][2].z() = zMinSpark;
    singleBlockPoints[2][3].z() = zMinSpark;

    singleBlockPoints[2][0].y() = yMinSpark;
    singleBlockPoints[2][1].y() = yMinSpark;
    singleBlockPoints[2][2].y() = yMaxSpark;
    singleBlockPoints[2][3].y() = yMaxSpark;

    singleBlockPoints[3][0].x() = xInitSpark;
    singleBlockPoints[3][1].x() = xEndSpark;
    singleBlockPoints[3][2].x() = xEndSpark;
    singleBlockPoints[3][3].x() = xInitSpark;

    singleBlockPoints[3][0].z() = -interpolateXY(singleBlockPoints[2][0].x(), xStator, zStator);
    singleBlockPoints[3][1].z() = -interpolateXY(singleBlockPoints[2][1].x(), xStator, zStator);
    singleBlockPoints[3][2].z() = -interpolateXY(singleBlockPoints[2][2].x(), xStator, zStator);
    singleBlockPoints[3][3].z() = -interpolateXY(singleBlockPoints[2][3].x(), xStator, zStator);

    singleBlockPoints[3][0].y() = yMinSpark;
    singleBlockPoints[3][1].y() = yMinSpark;
    singleBlockPoints[3][2].y() = yMaxSpark;
    singleBlockPoints[3][3].y() = yMaxSpark;
    
}
