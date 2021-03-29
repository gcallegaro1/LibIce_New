vectorField points(0);

scalarField angCorners(4);
angCorners[0] = -3.0/4.0 * constant::mathematical::pi;
angCorners[1] = -1.0/4.0 * constant::mathematical::pi;
angCorners[2] = 1.0/4.0 * constant::mathematical::pi;
angCorners[3] = 3.0/4.0 * constant::mathematical::pi;

scalarField angArcs(4);
angArcs[0] = -1.0/2.0 * constant::mathematical::pi;
angArcs[1] = 0 * constant::mathematical::pi;
angArcs[2] = 1.0/2.0 * constant::mathematical::pi;
angArcs[3] = 1.0 * constant::mathematical::pi;

List<labelList> arcPoints(0);
vectorField arcR(0);

label curPointIndex = 0;
scalar hTot = z0;
for(label i = 0; i < nLevels; i++)
{
    hTot += hCyls[i];
    for(label j = 0 ; j < rCylsAll.size(); j++)
    {
        forAll(angCorners, angi)
        {
            vector newPoint(vector::zero);
            newPoint.x() = rCylsAll[j]*Cdiams[i][j]*::cos(angCorners[angi]);
            newPoint.y() = rCylsAll[j]*Cdiams[i][j]*::sin(angCorners[angi]);
            //newPoint.z() = z0+hCyls[i];
            newPoint.z() = hTot;
            points.append(newPoint);

            if(j > 0)
            {
                if(angi < 3)
                {
                    label curSize = arcPoints.size();
                    arcPoints.setSize(arcPoints.size()+1);
                    arcPoints[curSize].append(curPointIndex);
                    arcPoints[curSize].append(curPointIndex+1);

                    arcR.setSize(arcPoints.size()+1);

                    vector r(vector::zero);
                    r.x() = rCylsAll[j]*Cdiams[i][j]*::cos(angArcs[angi]);
                    r.y() = rCylsAll[j]*Cdiams[i][j]*::sin(angArcs[angi]);
                    //r.z() = z0+hCyls[i];
                    r.z() = hTot;


                    arcR[curSize] = r;
                }
                else
                {
                    label curSize = arcPoints.size();
                    arcPoints.setSize(arcPoints.size()+1);
                    arcPoints[curSize].append(curPointIndex);
                    arcPoints[curSize].append(curPointIndex-3);

                    arcR.setSize(arcPoints.size()+1);

                    vector r(vector::zero);
                    r.x() = rCylsAll[j]*Cdiams[i][j]*::cos(angArcs[angi]);
                    r.y() = rCylsAll[j]*Cdiams[i][j]*::sin(angArcs[angi]);
                    //r.z() = z0+hCyls[i];
                    r.z() = hTot;

                    arcR[curSize] = r;

                }
            }
            curPointIndex++;

        }
    }
}

forAll(points, pointi)
{
    Info << "pointi: " << pointi
        << ", x = " << points[pointi].x()
        << ", y = " << points[pointi].y()
        << ", z = " << points[pointi].z() << endl;
}

