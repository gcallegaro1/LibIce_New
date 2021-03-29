        blocks[curBlock].append(pointLabelsInSlices[slicei][a]);
        blocks[curBlock].append(pointLabelsInSlices[slicei][b]);
        blocks[curBlock].append(pointLabelsInSlices[slicei+1][b]);
        blocks[curBlock].append(pointLabelsInSlices[slicei+1][a]);
        blocks[curBlock].append(pointLabelsInSlices[slicei][c]);
        blocks[curBlock].append(pointLabelsInSlices[slicei][d]);
        blocks[curBlock].append(pointLabelsInSlices[slicei+1][d]);
        blocks[curBlock].append(pointLabelsInSlices[slicei+1][c]);

        if(addCylArcs && newArc(pointLabelsInSlices[slicei][a], pointLabelsInSlices[slicei+1][a], arcPoints))
        {
            label curSize = arcPoints.size();
            arcPoints.setSize(arcPoints.size()+1);
            arcPoints[curSize].append(pointLabelsInSlices[slicei][a]);
            arcPoints[curSize].append(pointLabelsInSlices[slicei+1][a]);

            //scalar r0 = mag(ptsPrechamber[pointLabelsInSlices[slicei][a]]);
            //vector meanPoint = 0.5 * (ptsPrechamber[pointLabelsInSlices[slicei][a]] +  ptsPrechamber[pointLabelsInSlices[slicei+1][a]]);
            //arcR.append(vector(r0/mag(meanPoint)*meanPoint.x(), r0/mag(meanPoint)*meanPoint.y(), meanPoint.z()));

            scalar r0 = ::sqrt(::sqr(ptsPrechamber[pointLabelsInSlices[slicei][a]].x()) + ::sqr(ptsPrechamber[pointLabelsInSlices[slicei][a]].y()));
            vector meanPoint = 0.5 * (ptsPrechamber[pointLabelsInSlices[slicei][a]] +  ptsPrechamber[pointLabelsInSlices[slicei+1][a]]);
            arcR.append(vector(r0/mag(vector(meanPoint.x(), meanPoint.y(), 0.0))*meanPoint.x(), r0/mag(vector(meanPoint.x(), meanPoint.y(), 0.0))*meanPoint.y(), meanPoint.z()));
        }


        if(addCylArcs && newArc(pointLabelsInSlices[slicei][b], pointLabelsInSlices[slicei+1][b], arcPoints))
        {

            label curSize = arcPoints.size();
            arcPoints.setSize(arcPoints.size()+1);
            arcPoints[curSize].append(pointLabelsInSlices[slicei][b]);
            arcPoints[curSize].append(pointLabelsInSlices[slicei+1][b]);

            //scalar r0 = mag(ptsPrechamber[pointLabelsInSlices[slicei][b]]);
            //vector meanPoint = 0.5 * (ptsPrechamber[pointLabelsInSlices[slicei][b]] +  ptsPrechamber[pointLabelsInSlices[slicei+1][b]]);
            //arcR.append(vector(r0/mag(meanPoint)*meanPoint.x(), r0/mag(meanPoint)*meanPoint.y(), meanPoint.z()));

            scalar r0 = ::sqrt(::sqr(ptsPrechamber[pointLabelsInSlices[slicei][b]].x()) + ::sqr(ptsPrechamber[pointLabelsInSlices[slicei][b]].y()));
            vector meanPoint = 0.5 * (ptsPrechamber[pointLabelsInSlices[slicei][b]] +  ptsPrechamber[pointLabelsInSlices[slicei+1][b]]);
            arcR.append(vector(r0/mag(vector(meanPoint.x(), meanPoint.y(), 0.0))*meanPoint.x(), r0/mag(vector(meanPoint.x(), meanPoint.y(), 0.0))*meanPoint.y(), meanPoint.z()));

        }

        if(addCylArcs && newArc(pointLabelsInSlices[slicei][c], pointLabelsInSlices[slicei+1][c], arcPoints))
        {

            label curSize = arcPoints.size();
            arcPoints.setSize(arcPoints.size()+1);
            arcPoints[curSize].append(pointLabelsInSlices[slicei][c]);
            arcPoints[curSize].append(pointLabelsInSlices[slicei+1][c]);

            //scalar r0 = mag(ptsPrechamber[pointLabelsInSlices[slicei][c]]);
            //vector meanPoint = 0.5 * (ptsPrechamber[pointLabelsInSlices[slicei][c]] +  ptsPrechamber[pointLabelsInSlices[slicei+1][c]]);
            //arcR.append(vector(r0/mag(meanPoint)*meanPoint.x(), r0/mag(meanPoint)*meanPoint.y(), meanPoint.z()));

            scalar r0 = ::sqrt(::sqr(ptsPrechamber[pointLabelsInSlices[slicei][c]].x()) + ::sqr(ptsPrechamber[pointLabelsInSlices[slicei][c]].y()));
            vector meanPoint = 0.5 * (ptsPrechamber[pointLabelsInSlices[slicei][c]] +  ptsPrechamber[pointLabelsInSlices[slicei+1][c]]);
            arcR.append(vector(r0/mag(vector(meanPoint.x(), meanPoint.y(), 0.0))*meanPoint.x(), r0/mag(vector(meanPoint.x(), meanPoint.y(), 0.0))*meanPoint.y(), meanPoint.z()));

        }

        if(addCylArcs && newArc(pointLabelsInSlices[slicei][d], pointLabelsInSlices[slicei+1][d], arcPoints))
        {

            label curSize = arcPoints.size();
            arcPoints.setSize(arcPoints.size()+1);
            arcPoints[curSize].append(pointLabelsInSlices[slicei][d]);
            arcPoints[curSize].append(pointLabelsInSlices[slicei+1][d]);

            //scalar r0 = mag(ptsPrechamber[pointLabelsInSlices[slicei][d]]);
            //vector meanPoint = 0.5 * (ptsPrechamber[pointLabelsInSlices[slicei][d]] +  ptsPrechamber[pointLabelsInSlices[slicei+1][d]]);
            //arcR.append(vector(r0/mag(meanPoint)*meanPoint.x(), r0/mag(meanPoint)*meanPoint.y(), meanPoint.z()));

            scalar r0 = ::sqrt(::sqr(ptsPrechamber[pointLabelsInSlices[slicei][d]].x()) + ::sqr(ptsPrechamber[pointLabelsInSlices[slicei][d]].y()));
            vector meanPoint = 0.5 * (ptsPrechamber[pointLabelsInSlices[slicei][d]] +  ptsPrechamber[pointLabelsInSlices[slicei+1][d]]);
            arcR.append(vector(r0/mag(vector(meanPoint.x(), meanPoint.y(), 0.0))*meanPoint.x(), r0/mag(vector(meanPoint.x(), meanPoint.y(), 0.0))*meanPoint.y(), meanPoint.z()));

        }
