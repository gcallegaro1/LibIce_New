PtrList<vectorField> exhaustDuctPoints(2);
forAll(exhaustDuctPoints, ipi)
{
    exhaustDuctPoints.set
    (
        ipi,
        new vectorField(8, vector::zero)
    );
}

scalar dxExhaust = ::sqrt(2.0)/4.0 * dExhaust;
scalar dyExhaust = dxExhaust;

scalar dxSquareExhaust = sqRatioExhaust*dxExhaust;
scalar dySquareExhaust = dxSquareExhaust;

//scalar xExhaust = interpolateXY(thetaExhaust, gammaStator, xStator);
//scalar zExhaust = interpolateXY(thetaExhaust, gammaStator, zStator);

exhaustDuctPoints[0][0].x() = xExhaust-dxExhaust;
exhaustDuctPoints[0][1].x() = xExhaust+dxExhaust;
exhaustDuctPoints[0][2].x() = xExhaust-dxSquareExhaust;
exhaustDuctPoints[0][3].x() = xExhaust+dxSquareExhaust;
exhaustDuctPoints[0][4].x() = xExhaust-dxSquareExhaust;
exhaustDuctPoints[0][5].x() = xExhaust+dxSquareExhaust;
exhaustDuctPoints[0][6].x() = xExhaust-dxExhaust;
exhaustDuctPoints[0][7].x() = xExhaust+dxExhaust;

exhaustDuctPoints[0][0].y() = -dyExhaust;
exhaustDuctPoints[0][1].y() = -dyExhaust;
exhaustDuctPoints[0][2].y() = -dySquareExhaust;
exhaustDuctPoints[0][3].y() = -dySquareExhaust;
exhaustDuctPoints[0][4].y() = dySquareExhaust;
exhaustDuctPoints[0][5].y() = dySquareExhaust;
exhaustDuctPoints[0][6].y() = dyExhaust;
exhaustDuctPoints[0][7].y() = dyExhaust;

forAll(exhaustDuctPoints[0], izi)
{
    exhaustDuctPoints[0][izi].z() = interpolateXY(exhaustDuctPoints[0][izi].x(), xStator, zStator);
}

exhaustDuctPoints[1][0].x() = xExhaust-dxExhaust;
exhaustDuctPoints[1][1].x() = xExhaust+dxExhaust;
exhaustDuctPoints[1][2].x() = xExhaust-dxSquareExhaust;
exhaustDuctPoints[1][3].x() = xExhaust+dxSquareExhaust;
exhaustDuctPoints[1][4].x() = xExhaust-dxSquareExhaust;
exhaustDuctPoints[1][5].x() = xExhaust+dxSquareExhaust;
exhaustDuctPoints[1][6].x() = xExhaust-dxExhaust;
exhaustDuctPoints[1][7].x() = xExhaust+dxExhaust;

exhaustDuctPoints[1][0].y() = -dyExhaust;
exhaustDuctPoints[1][1].y() = -dyExhaust;
exhaustDuctPoints[1][2].y() = -dySquareExhaust;
exhaustDuctPoints[1][3].y() = -dySquareExhaust;
exhaustDuctPoints[1][4].y() = dySquareExhaust;
exhaustDuctPoints[1][5].y() = dySquareExhaust;
exhaustDuctPoints[1][6].y() = dyExhaust;
exhaustDuctPoints[1][7].y() = dyExhaust;

exhaustDuctPoints[1][0].z() = zExhaust+lExhaust;
exhaustDuctPoints[1][1].z() = zExhaust+lExhaust;
exhaustDuctPoints[1][2].z() = zExhaust+lExhaust;
exhaustDuctPoints[1][3].z() = zExhaust+lExhaust;
exhaustDuctPoints[1][4].z() = zExhaust+lExhaust;
exhaustDuctPoints[1][5].z() = zExhaust+lExhaust;
exhaustDuctPoints[1][6].z() = zExhaust+lExhaust;
exhaustDuctPoints[1][7].z() = zExhaust+lExhaust;


forAll(exhaustDuctPoints, idpi)
{
    forAll(exhaustDuctPoints[idpi], pointi)
    {
        Info    << "x" << token::TAB << exhaustDuctPoints[idpi][pointi].x() << token::TAB
                << "y" << token::TAB << exhaustDuctPoints[idpi][pointi].y() << token::TAB
                << "z" << token::TAB << exhaustDuctPoints[idpi][pointi].z() << endl;
    }
}
