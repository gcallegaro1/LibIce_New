        blocks[curBlock].append(pointLabelsInSlices[slicei][a]);
        blocks[curBlock].append(pointLabelsInSlices[slicei][b]);
        blocks[curBlock].append(pointLabelsInSlices[0][b]);
        blocks[curBlock].append(pointLabelsInSlices[0][a]);
        blocks[curBlock].append(pointLabelsInSlices[slicei][c]);
        blocks[curBlock].append(pointLabelsInSlices[slicei][d]);
        blocks[curBlock].append(pointLabelsInSlices[0][d]);
        blocks[curBlock].append(pointLabelsInSlices[0][c]);


        if(newArc(pointLabelsInSlices[slicei][a], pointLabelsInSlices[0][a], arcPoints))
        {

            if
            (
                addCylArcs
                ||
                (
                    !addCylArcs
                    &&
                    (a != 4)
                    &&
                    (a != 7)
                    && (a != 11)
                )
            )
            {

                label curSize = arcPoints.size();
                arcPoints.setSize(arcPoints.size()+1);
                arcPoints[curSize].append(pointLabelsInSlices[slicei][a]);
                arcPoints[curSize].append(pointLabelsInSlices[0][a]);

                //scalar r0 = mag(ptsPrechamber[pointLabelsInSlices[slicei][b]]);
                //vector meanPoint = 0.5 * (ptsPrechamber[pointLabelsInSlices[slicei][b]] +  ptsPrechamber[pointLabelsInSlices[0][b]]);
                //arcR.append(vector(r0/mag(meanPoint)*meanPoint.x(), r0/mag(meanPoint)*meanPoint.y(), meanPoint.z()));

                scalar r0 = ::sqrt(::sqr(ptsPrechamber[pointLabelsInSlices[slicei][a]].x()) + ::sqr(ptsPrechamber[pointLabelsInSlices[slicei][a]].y()));
                vector meanPoint = 0.5 * (ptsPrechamber[pointLabelsInSlices[slicei][a]] +  ptsPrechamber[pointLabelsInSlices[0][a]]);
                arcR.append(
                    vector
                    (
                        r0
                        /
                        mag
                        (
                            vector
                            (
                                meanPoint.x(),
                                meanPoint.y(),
                                0.0
                            )
                        )
                        *meanPoint.x()
                        ,
                        r0/mag(vector(meanPoint.x(), meanPoint.y(), 0.0))*meanPoint.y()
                        ,
                        meanPoint.z()
                    )
                );
            }
        }

        if(newArc(pointLabelsInSlices[slicei][b], pointLabelsInSlices[0][b], arcPoints))
        {

            if
            (
                addCylArcs
                ||
                (
                    !addCylArcs
                    &&
                    (b != 4)
                    &&
                    (b != 7)
                    && (b != 11)
                )
            )
            {
                label curSize = arcPoints.size();
                arcPoints.setSize(arcPoints.size()+1);
                arcPoints[curSize].append(pointLabelsInSlices[slicei][b]);
                arcPoints[curSize].append(pointLabelsInSlices[0][b]);

                //scalar r0 = mag(ptsPrechamber[pointLabelsInSlices[slicei][b]]);
                //vector meanPoint = 0.5 * (ptsPrechamber[pointLabelsInSlices[slicei][b]] +  ptsPrechamber[pointLabelsInSlices[0][b]]);
                //arcR.append(vector(r0/mag(meanPoint)*meanPoint.x(), r0/mag(meanPoint)*meanPoint.y(), meanPoint.z()));

                scalar r0 = ::sqrt(::sqr(ptsPrechamber[pointLabelsInSlices[slicei][b]].x()) + ::sqr(ptsPrechamber[pointLabelsInSlices[slicei][b]].y()));
                vector meanPoint = 0.5 * (ptsPrechamber[pointLabelsInSlices[slicei][b]] +  ptsPrechamber[pointLabelsInSlices[0][b]]);
                arcR.append(vector(r0/mag(vector(meanPoint.x(), meanPoint.y(), 0.0))*meanPoint.x(), r0/mag(vector(meanPoint.x(), meanPoint.y(), 0.0))*meanPoint.y(), meanPoint.z()));
            }
        }

        if(newArc(pointLabelsInSlices[slicei][c], pointLabelsInSlices[0][c], arcPoints))
        {

            if
            (
                addCylArcs
                ||
                (
                    !addCylArcs
                    &&
                    (c != 4)
                    &&
                    (c != 7)
                    && (c != 11)
                )
            )
            {
                label curSize = arcPoints.size();
                arcPoints.setSize(arcPoints.size()+1);
                arcPoints[curSize].append(pointLabelsInSlices[slicei][c]);
                arcPoints[curSize].append(pointLabelsInSlices[0][c]);

                //scalar r0 = mag(ptsPrechamber[pointLabelsInSlices[slicei][b]]);
                //vector meanPoint = 0.5 * (ptsPrechamber[pointLabelsInSlices[slicei][b]] +  ptsPrechamber[pointLabelsInSlices[0][b]]);
                //arcR.append(vector(r0/mag(meanPoint)*meanPoint.x(), r0/mag(meanPoint)*meanPoint.y(), meanPoint.z()));

                scalar r0 = ::sqrt(::sqr(ptsPrechamber[pointLabelsInSlices[slicei][c]].x()) + ::sqr(ptsPrechamber[pointLabelsInSlices[slicei][c]].y()));
                vector meanPoint = 0.5 * (ptsPrechamber[pointLabelsInSlices[slicei][c]] +  ptsPrechamber[pointLabelsInSlices[0][c]]);
                arcR.append(vector(r0/mag(vector(meanPoint.x(), meanPoint.y(), 0.0))*meanPoint.x(), r0/mag(vector(meanPoint.x(), meanPoint.y(), 0.0))*meanPoint.y(), meanPoint.z()));
            }
        }



        if(newArc(pointLabelsInSlices[slicei][d], pointLabelsInSlices[0][d], arcPoints))
        {

            if
            (
                addCylArcs
                ||
                (
                    !addCylArcs
                    &&
                    (d != 4)
                    &&
                    (d != 7)
                    && (d != 11)
                )
            )
            {

                label curSize = arcPoints.size();
                arcPoints.setSize(arcPoints.size()+1);
                arcPoints[curSize].append(pointLabelsInSlices[slicei][d]);
                arcPoints[curSize].append(pointLabelsInSlices[0][d]);

                //scalar r0 = mag(ptsPrechamber[pointLabelsInSlices[slicei][b]]);
                //vector meanPoint = 0.5 * (ptsPrechamber[pointLabelsInSlices[slicei][b]] +  ptsPrechamber[pointLabelsInSlices[0][b]]);
                //arcR.append(vector(r0/mag(meanPoint)*meanPoint.x(), r0/mag(meanPoint)*meanPoint.y(), meanPoint.z()));

                scalar r0 = ::sqrt(::sqr(ptsPrechamber[pointLabelsInSlices[slicei][d]].x()) + ::sqr(ptsPrechamber[pointLabelsInSlices[slicei][d]].y()));
                vector meanPoint = 0.5 * (ptsPrechamber[pointLabelsInSlices[slicei][d]] +  ptsPrechamber[pointLabelsInSlices[0][d]]);
                arcR.append(vector(r0/mag(vector(meanPoint.x(), meanPoint.y(), 0.0))*meanPoint.x(), r0/mag(vector(meanPoint.x(), meanPoint.y(), 0.0))*meanPoint.y(), meanPoint.z()));
            }
        }
