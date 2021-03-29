List<vectorField> cylinderSlices(8, vectorField(0));

List<labelList> pointLabelsInSlices(8, labelList(0));

label pointToAdd = 0;

forAll(pointLevels, leveli)
{

    if(leveli < 4)
    {

        //Info << "leveli = " << leveli << endl;

        for(label i = 17; i < 25; i++)
        {

            label curSlice = i-17;

//            scalar p1x = ptsPrechamber[pointLevels[leveli][i]][0];
//            scalar p1y = ptsPrechamber[pointLevels[leveli][i]][1];
//            scalar p2x = ptsPrechamber[pointLevels[leveli][i-8]][0];
//            scalar p2y = ptsPrechamber[pointLevels[leveli][i-8]][1];

            scalar p1x = ptsPrechamber[pointLevels[0][i]][0];
            scalar p1y = ptsPrechamber[pointLevels[0][i]][1];
            scalar p2x = ptsPrechamber[pointLevels[0][i-8]][0];
            scalar p2y = ptsPrechamber[pointLevels[0][i-8]][1];

            pointLabelsInSlices[curSlice].append(pointLevels[leveli][i]);

            scalar dir = (p2y - p1y)/(p2x - p1x);

            //Info << "dir = " << dir << endl;

            //Info << "For: " << p1x << "\t" << p1y << endl;

            if(leveli == 1)
            {
                forAll(A, ai)
                {
                    scalarField v(A[ai]);
                    scalar r0 = v[0];

                    v *= rMul[curSlice];
                    r0 *= rMul[curSlice];

                    #include "computeInsideCylPoints.H"
                    #include "addPointToSlice.H"
                }
            }

            if(leveli == 0)
            {
                forAll(B, bi)
                {
                    scalarField v(B[bi]);
                    scalar r0 = v[0];

                    v *= rMul[curSlice];
                    r0 *= rMul[curSlice];

                    #include "computeInsideCylPoints.H"
                    #include "addPointToSlice.H"
                }
            }

            if(leveli == 3)
            {
                forAll(C, ci)
                {
                    scalarField v(C[ci]);
                    scalar r0 = v[0];

                    v *= rMul[curSlice];
                    r0 *= rMul[curSlice];

                    #include "computeInsideCylPoints.H"
                    #include "addPointToSlice.H"
                }
            }

            if(leveli == 2)
            {
                forAll(D, di)
                {
                    scalarField v(D[di]);
                    scalar r0 = v[0];

                    v *= rMul[curSlice];
                    r0 *= rMul[curSlice];

                    #include "computeInsideCylPoints.H"
                    #include "addPointToSlice.H"
                }
            }
        }

    }

}