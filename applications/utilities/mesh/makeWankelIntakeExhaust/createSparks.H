PtrList<PtrList<vectorField>> sparkChamberPoints(nSparks);

forAll(sparkChamberPoints, sci)
{

    sparkChamberPoints.set
    (
        sci,
        new PtrList<vectorField>(2)
    );

    forAll(sparkChamberPoints[sci], ipi)
    {
        sparkChamberPoints[sci].set
        (
            ipi,
            new vectorField(8, vector::zero)
        );
    }

}


for(label ns = 0; ns < nSparks; ns++)
{

    Info << "x = " << xSparks[ns] << ", z = " << zSparks[ns] << endl;

    scalar dxSpark = ::sqrt(2.0)/4.0 * dSparks[ns];
    scalar dySpark = dxSpark;

    scalar dxSquareSpark = sqRatioSparks*dxSpark;
    Info << "dxSquareSpark = " << dxSquareSpark << endl;
    scalar dySquareSpark = dxSquareSpark;

    sparkChamberPoints[ns][0][0].x() = xSparks[ns]-dxSpark;
    sparkChamberPoints[ns][0][1].x() = xSparks[ns]+dxSpark;
    sparkChamberPoints[ns][0][2].x() = xSparks[ns]-dxSquareSpark;
    sparkChamberPoints[ns][0][3].x() = xSparks[ns]+dxSquareSpark;
    sparkChamberPoints[ns][0][4].x() = xSparks[ns]-dxSquareSpark;
    sparkChamberPoints[ns][0][5].x() = xSparks[ns]+dxSquareSpark;
    sparkChamberPoints[ns][0][6].x() = xSparks[ns]-dxSpark;
    sparkChamberPoints[ns][0][7].x() = xSparks[ns]+dxSpark;

    sparkChamberPoints[ns][0][0].y() = -dySpark;
    sparkChamberPoints[ns][0][1].y() = -dySpark;
    sparkChamberPoints[ns][0][2].y() = -dySquareSpark;
    sparkChamberPoints[ns][0][3].y() = -dySquareSpark;
    sparkChamberPoints[ns][0][4].y() = dySquareSpark;
    sparkChamberPoints[ns][0][5].y() = dySquareSpark;
    sparkChamberPoints[ns][0][6].y() = dySpark;
    sparkChamberPoints[ns][0][7].y() = dySpark;

    forAll(sparkChamberPoints[ns][0], izi)
    {
        sparkChamberPoints[ns][0][izi].z() = interpolateXY(sparkChamberPoints[ns][0][izi].x(), xStatorSpark, zStatorSpark);
        Info << "point0 = " << sparkChamberPoints[ns][0][izi] << ", x = " << sparkChamberPoints[ns][0][izi].x() << ", min = " << min(xStatorSpark) << ", max = " << max(xStatorSpark) << endl;
    }

    sparkChamberPoints[ns][1][0].x() = xSparks[ns]-dxSpark;
    sparkChamberPoints[ns][1][1].x() = xSparks[ns]+dxSpark;
    sparkChamberPoints[ns][1][2].x() = xSparks[ns]-dxSquareSpark;
    sparkChamberPoints[ns][1][3].x() = xSparks[ns]+dxSquareSpark;
    sparkChamberPoints[ns][1][4].x() = xSparks[ns]-dxSquareSpark;
    sparkChamberPoints[ns][1][5].x() = xSparks[ns]+dxSquareSpark;
    sparkChamberPoints[ns][1][6].x() = xSparks[ns]-dxSpark;
    sparkChamberPoints[ns][1][7].x() = xSparks[ns]+dxSpark;

    sparkChamberPoints[ns][1][0].y() = -dySpark;
    sparkChamberPoints[ns][1][1].y() = -dySpark;
    sparkChamberPoints[ns][1][2].y() = -dySquareSpark;
    sparkChamberPoints[ns][1][3].y() = -dySquareSpark;
    sparkChamberPoints[ns][1][4].y() = dySquareSpark;
    sparkChamberPoints[ns][1][5].y() = dySquareSpark;
    sparkChamberPoints[ns][1][6].y() = dySpark;
    sparkChamberPoints[ns][1][7].y() = dySpark;

    sparkChamberPoints[ns][1][0].z() = zSparks[ns]-hSparks[ns];
    sparkChamberPoints[ns][1][1].z() = zSparks[ns]-hSparks[ns];
    sparkChamberPoints[ns][1][2].z() = zSparks[ns]-hSparks[ns];
    sparkChamberPoints[ns][1][3].z() = zSparks[ns]-hSparks[ns];
    sparkChamberPoints[ns][1][4].z() = zSparks[ns]-hSparks[ns];
    sparkChamberPoints[ns][1][5].z() = zSparks[ns]-hSparks[ns];
    sparkChamberPoints[ns][1][6].z() = zSparks[ns]-hSparks[ns];
    sparkChamberPoints[ns][1][7].z() = zSparks[ns]-hSparks[ns];

    forAll(sparkChamberPoints[ns][1], izi)
    {
        Info << "point1 = " << sparkChamberPoints[ns][1][izi] << endl;
    }

    // rotate the points around the y axis passing through xSpark, ySpark, zSpark

    scalarField R(8);

    forAll(R, iri)
    {

        scalar curx = sparkChamberPoints[ns][1][iri].x();
        scalar curz = sparkChamberPoints[ns][1][iri].z();

        //R[iri] = ::sqrt(sqr(sparkChamberPoints[ns][1][iri].x()-xSparks[ns]) + sqr(sparkChamberPoints[ns][1][iri].z()-zSparks[ns]));
        R[iri] = ::sqrt(sqr(curx) + sqr(curz));

        scalar thetaOrg = ::atan(mag(curz)/mag(curx));

        if(curz > 0 && curx > 0)
        {
            // do nothing
        }
        else if(curz < 0 && curx > 0)
        {
            thetaOrg *= -1;
        }
        else if(curz > 0 && curx < 0)
        {
            thetaOrg = constant::mathematical::pi - thetaOrg;
        }
        else
        {
            thetaOrg = constant::mathematical::pi + thetaOrg;
        }

        scalar thetaRotor = interpolateXY(curx, xStatorSpark, gammaStatorSpark);

        scalar dTheta = thetaRotor - thetaOrg;

        Info << "R = " << R[iri] << endl;
        scalar dxr = R[iri]*::cos(dTheta);
        scalar dzr = R[iri]*::sin(dTheta);
        Info << "dxr = " << dxr << ", dzr = " << dzr << endl;
        //sparkChamberPoints[ns][1][iri].x() -= dxr;
        //sparkChamberPoints[ns][1][iri].z() -= dzr;
    }

    forAll(sparkChamberPoints[ns], idpi)
    {
        forAll(sparkChamberPoints[ns][idpi], pointi)
        {
            Info    << "x" << token::TAB << sparkChamberPoints[ns][idpi][pointi].x() << token::TAB
                    << "y" << token::TAB << sparkChamberPoints[ns][idpi][pointi].y() << token::TAB
                    << "z" << token::TAB << sparkChamberPoints[ns][idpi][pointi].z() << endl;
        }
    }

}

