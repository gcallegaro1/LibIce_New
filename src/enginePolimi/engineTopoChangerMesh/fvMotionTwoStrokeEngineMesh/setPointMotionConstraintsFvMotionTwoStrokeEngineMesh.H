{
    boolList isConstrained(cells().size(), false);

    pointVectorField& pointMotionU = motionSolver_.pointMotionU();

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
                    constraintSize++;

                    forAll(cellPoints()[movingCellsV[mpI]], pi)
                    {
                        const label pindex = cellPoints()[movingCellsV[mpI]][pi];
                        pointMotionU[pindex] = valveVel;
                    }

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
                    constraintSize++;

                    forAll(cellPoints()[staticCellsV[spI]], pi)
                    {
                        const label pindex = cellPoints()[staticCellsV[spI]][pi];
                        pointMotionU[pindex] = vector::zero;
                    }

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
                    constraintSize++;

                    forAll(cellPoints()[movingCellsP[mpI]], pi)
                    {
                        const label pindex = cellPoints()[movingCellsP[mpI]][pi];
                        pointMotionU[pindex] = pistonVel;
                    }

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
                    constraintSize++;

                    forAll(cellPoints()[fixedCellsH[fpI]], pi)
                    {
                        const label pindex = cellPoints()[fixedCellsH[fpI]][pi];
                        pointMotionU[pindex] = vector::zero;
                    }

                }

            }
        }

    }

}
