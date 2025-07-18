PtrList<vectorField> singleBlockPoints(0);

if(includeSparks)
{

    singleBlockPoints.setSize(2);
    
    for(label ipi = 0; ipi < 2; ipi++)
    {
        singleBlockPoints.set
        (
            ipi,
            new vectorField(4, vector::zero)
        );
    }
    
    singleBlockPoints[0][0].x() = xInitSpark;
    singleBlockPoints[0][1].x() = xEndSpark;
    singleBlockPoints[0][2].x() = xEndSpark;
    singleBlockPoints[0][3].x() = xInitSpark;

    singleBlockPoints[0][0].z() = zMinSpark;
    singleBlockPoints[0][1].z() = zMinSpark;
    singleBlockPoints[0][2].z() = zMinSpark;
    singleBlockPoints[0][3].z() = zMinSpark;

    singleBlockPoints[0][0].y() = yMinSpark;
    singleBlockPoints[0][1].y() = yMinSpark;
    singleBlockPoints[0][2].y() = yMaxSpark;
    singleBlockPoints[0][3].y() = yMaxSpark;

    singleBlockPoints[1][0].x() = xInitSpark;
    singleBlockPoints[1][1].x() = xEndSpark;
    singleBlockPoints[1][2].x() = xEndSpark;
    singleBlockPoints[1][3].x() = xInitSpark;

    singleBlockPoints[1][0].z() = -interpolateXY(singleBlockPoints[0][0].x(), xStator, zStator);
    singleBlockPoints[1][1].z() = -interpolateXY(singleBlockPoints[0][1].x(), xStator, zStator);
    singleBlockPoints[1][2].z() = -interpolateXY(singleBlockPoints[0][2].x(), xStator, zStator);
    singleBlockPoints[1][3].z() = -interpolateXY(singleBlockPoints[0][3].x(), xStator, zStator);

    singleBlockPoints[1][0].y() = yMinSpark;
    singleBlockPoints[1][1].y() = yMinSpark;
    singleBlockPoints[1][2].y() = yMaxSpark;
    singleBlockPoints[1][3].y() = yMaxSpark;
    
}
