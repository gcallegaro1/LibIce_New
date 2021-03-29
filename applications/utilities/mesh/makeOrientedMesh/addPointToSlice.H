

                label curSize = cylinderSlices[curSlice].size();
                cylinderSlices[curSlice].setSize(curSize+1);

                if(p1x >= 0 && p1y >= 0)
                {

                    cylinderSlices[curSlice][curSize] = vector
                    (
                        max
                        (
                            p1x,
                            max(xpos, xneg)
                        ),
                        max
                        (
                            p1y,
                            max(ypos, yneg)
                        ),
                        v[1]
                    );

                }
                else if(p1x < 0 && p1y < 0)
                {

                    cylinderSlices[curSlice][curSize] = vector
                    (
                        min
                        (
                            p1x,
                            min(xpos, xneg)
                        ),
                        min
                        (
                            p1y,
                            min(ypos, yneg)
                        ),
                        v[1]
                    );

                }
                else if(p1x > 0 && p1y < 0)
                {

                    cylinderSlices[curSlice][curSize] = vector
                    (
                        max
                        (
                            p1x,
                            max(xpos, xneg)
                        ),
                        min
                        (
                            p1y,
                            min(ypos, yneg)
                        ),
                        v[1]
                    );

                }
                else //if(p1x < 0 && p1y > 0)
                {

                    cylinderSlices[curSlice][curSize] = vector
                    (
                        min
                        (
                            p1x,
                            min(xpos, xneg)
                        ),
                        max
                        (
                            p1y,
                            max(ypos, yneg)
                        ),
                        v[1]
                    );

                }

                ptsPrechamber.append(cylinderSlices[curSlice][curSize]);

                //Info << "point is: " << cylinderSlices[curSlice][curSize] << endl;

                pointLabelsInSlices[curSlice].append(ptsPrechamber.size() - 1);

                pointToAdd = pointToAdd+1;

                //Info << "pointToAdd = " << pointToAdd << endl;
