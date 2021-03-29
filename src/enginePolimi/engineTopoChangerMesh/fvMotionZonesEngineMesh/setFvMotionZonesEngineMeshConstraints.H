{
    boolList isConstrained(cells().size(), false);

    const cellZoneMesh& cZones = cellZones();

    label constraintSize = 0;

    forAll(valves_, valveI)
    {
        vector valveVel =
            valves_[valveI].curVelocity()*valves_[valveI].cs().R().e3();

        {

            word movingCellZoneName = valves_[valveI].movingCellsName();

            label movingCellsIndex =
                cZones.findZoneID(movingCellZoneName);
            
            if(movingCellsIndex > -1)
            {
                const labelList& movingCellsV = cZones[movingCellsIndex];

                forAll(movingCellsV, mpI)
                {
                    if(!isConstrained[movingCellsV[mpI]])
                    {
                        constrainedCells.append(movingCellsV[mpI]);
                        constrainedVelocity.append(valveVel);

                        constraintSize++;
                        isConstrained[movingCellsV[mpI]] = true;
                    }
                }
            }
        }

        {
            
            word staticCellName = valves_[valveI].staticCellsName();

            label staticCellsIndex =
                cZones.findZoneID(staticCellName);

            
            if(staticCellsIndex > -1)
            {

                const labelList& staticCellsV = cZones[staticCellsIndex];

                forAll(staticCellsV, spI)
                {
                    if(!isConstrained[staticCellsV[spI]])
                    {
                        constrainedCells.append(staticCellsV[spI]);
                        constrainedVelocity.append(vector::zero);
                        constraintSize++;
                        isConstrained[staticCellsV[spI]] = true;
                    }
                }

            }

        }

        if (piston().patchID().active())
        {
            vector pistonVel =
                piston().cs().R().e3()*engineTime_.pistonSpeed().value();
            word pistonZoneName = piston().pistonCellSetName();
            label pistonCellsIndex = cZones.findZoneID(pistonZoneName);

            if(pistonCellsIndex > -1)
            {

                const labelList& movingCellsP = cZones[pistonCellsIndex];

                forAll(movingCellsP, mpI)
                {
                    if(!isConstrained[movingCellsP[mpI]])
                    {
                        constrainedCells.append(movingCellsP[mpI]);
                        constrainedVelocity.append(pistonVel);
                        constraintSize++;
                        isConstrained[movingCellsP[mpI]] = true;
                    }

                }

            }
        }

        {

            label headCellsIndex = cZones.findZoneID(headCellSetName_);

            if(headCellsIndex > -1)
            {
                const labelList& fixedCellsH = cZones[headCellsIndex];

                forAll(fixedCellsH, fpI)
                {
                    if(!isConstrained[fixedCellsH[fpI]])
                    {
                        constrainedCells.append(fixedCellsH[fpI]);
                        constrainedVelocity.append(vector::zero);
                        constraintSize++;
                        isConstrained[fixedCellsH[fpI]] = true;
                    }

                }
            }
        }

    }

    label linerIndex = boundaryMesh().findPatchID(linerName_);

    scalarField linerPoints =
        boundary()[linerIndex].patch().
        localPoints().component(vector::Z);

    scalar maxLiner = max(linerPoints);
    scalar minLiner = min(linerPoints);

    reduce(maxLiner, maxOp<scalar>());
    reduce(minLiner, minOp<scalar>());

    vector pistonVel =
        piston().cs().R().e3()*engineTime_.pistonSpeed().value();

    Pout << "constraintSize pre = " << constraintSize << endl;

    if(constrainCylinderDeformation_)
    {
        forAll(C(), celli)
        {
            if
            (
                C()[celli].z() <= maxLiner - deltaHead_
                &&
                C()[celli].z() > minLiner
            )
            {
                if(!isConstrained[celli])
                {

                    constrainedCells.append(celli);

                        vector curDefVel =
                    pistonVel * (C()[celli].z() - (maxLiner - deltaHead_))/(minLiner - (maxLiner - deltaHead_));

                    constrainedVelocity.append(curDefVel);
                    constraintSize++;
                    isConstrained[celli] = true;
                }
            }
            else if(C()[celli].z() <= minLiner)
            {

                if(!isConstrained[celli])
                {
                    constrainedCells.append(celli);

                    constrainedVelocity.append(pistonVel);
                    constraintSize++;
                    isConstrained[celli] = true;
                }
            }
        }
        Pout << "constraintSize post = " << constraintSize << endl;
    }
}
