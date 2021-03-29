{
    boolList isConstrained(cells().size(), false);

    const cellZoneMesh& cZones = cellZones();

    label constraintSize = 0;

    forAll(valves_, valveI)
    {
        vector valveVel =
            valves_[valveI].curVelocity()*valves_[valveI].cs().axis();

        {
            label movingCellsIndex =
                cZones.findZoneID("movingCellsV"+Foam::name(valveI + 1));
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

        {

            label staticCellsIndex =
                cZones.findZoneID("staticCellsV" + Foam::name(valveI + 1));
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

        if (piston().patchID().active())
        {
            vector pistonVel =
                piston().cs().axis()*engineTime_.pistonSpeed().value();

            label pistonCellsIndex = cZones.findZoneID("movingPistonCells");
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

        {

            label headCellsIndex = cZones.findZoneID("headCells");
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

    Info << "constraintSize = " << constraintSize << endl;
}
