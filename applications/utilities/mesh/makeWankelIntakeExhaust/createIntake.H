PtrList<vectorField> intakeDuctPoints(2);
forAll(intakeDuctPoints, ipi)
{
    intakeDuctPoints.set
    (
        ipi,
        new vectorField(8, vector::zero)
    );
}

scalar dxIntake = ::sqrt(2.0)/4.0 * dIntake;
scalar dyIntake = dxIntake;

scalar dxSquareIntake = sqRatioIntake*dxIntake;
scalar dySquareIntake = dxSquareIntake;

//scalar xIntake = interpolateXY(thetaIntake, gammaStator, xStator);
//scalar zIntake = interpolateXY(thetaIntake, gammaStator, zStator);

intakeDuctPoints[0][0].x() = xIntake-dxIntake;
intakeDuctPoints[0][1].x() = xIntake+dxIntake;
intakeDuctPoints[0][2].x() = xIntake-dxSquareIntake;
intakeDuctPoints[0][3].x() = xIntake+dxSquareIntake;
intakeDuctPoints[0][4].x() = xIntake-dxSquareIntake;
intakeDuctPoints[0][5].x() = xIntake+dxSquareIntake;
intakeDuctPoints[0][6].x() = xIntake-dxIntake;
intakeDuctPoints[0][7].x() = xIntake+dxIntake;

intakeDuctPoints[0][0].y() = -dyIntake;
intakeDuctPoints[0][1].y() = -dyIntake;
intakeDuctPoints[0][2].y() = -dySquareIntake;
intakeDuctPoints[0][3].y() = -dySquareIntake;
intakeDuctPoints[0][4].y() = dySquareIntake;
intakeDuctPoints[0][5].y() = dySquareIntake;
intakeDuctPoints[0][6].y() = dyIntake;
intakeDuctPoints[0][7].y() = dyIntake;

forAll(intakeDuctPoints[0], izi)
{
    intakeDuctPoints[0][izi].z() = interpolateXY(intakeDuctPoints[0][izi].x(), xStator, zStator);
}

intakeDuctPoints[1][0].x() = xIntake-dxIntake;
intakeDuctPoints[1][1].x() = xIntake+dxIntake;
intakeDuctPoints[1][2].x() = xIntake-dxSquareIntake;
intakeDuctPoints[1][3].x() = xIntake+dxSquareIntake;
intakeDuctPoints[1][4].x() = xIntake-dxSquareIntake;
intakeDuctPoints[1][5].x() = xIntake+dxSquareIntake;
intakeDuctPoints[1][6].x() = xIntake-dxIntake;
intakeDuctPoints[1][7].x() = xIntake+dxIntake;

intakeDuctPoints[1][0].y() = -dyIntake;
intakeDuctPoints[1][1].y() = -dyIntake;
intakeDuctPoints[1][2].y() = -dySquareIntake;
intakeDuctPoints[1][3].y() = -dySquareIntake;
intakeDuctPoints[1][4].y() = dySquareIntake;
intakeDuctPoints[1][5].y() = dySquareIntake;
intakeDuctPoints[1][6].y() = dyIntake;
intakeDuctPoints[1][7].y() = dyIntake;

intakeDuctPoints[1][0].z() = zIntake+lIntake;
intakeDuctPoints[1][1].z() = zIntake+lIntake;
intakeDuctPoints[1][2].z() = zIntake+lIntake;
intakeDuctPoints[1][3].z() = zIntake+lIntake;
intakeDuctPoints[1][4].z() = zIntake+lIntake;
intakeDuctPoints[1][5].z() = zIntake+lIntake;
intakeDuctPoints[1][6].z() = zIntake+lIntake;
intakeDuctPoints[1][7].z() = zIntake+lIntake;


forAll(intakeDuctPoints, idpi)
{
    forAll(intakeDuctPoints[idpi], pointi)
    {
        Info    << "x" << token::TAB << intakeDuctPoints[idpi][pointi].x() << token::TAB
                << "y" << token::TAB << intakeDuctPoints[idpi][pointi].y() << token::TAB
                << "z" << token::TAB << intakeDuctPoints[idpi][pointi].z() << endl;
    }
}
