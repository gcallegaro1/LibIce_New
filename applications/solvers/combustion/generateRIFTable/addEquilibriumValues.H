Info << "adding the equilibrium values" << endl;


//if(Pstream::master() || !Pstream::parRun())
{
    forAll(outputData, odi)
    {
        forAll(outputData[odi], zi)
        {
            forAll(outputData[odi][zi], z2i)
            {
                outputData[odi][zi][z2i].setSize(timeIndex+1);
            }
        }
    }
}

forAll(zInterval, zi)
{

    Z = zInterval[zi];
    Z.correctBoundaryConditions();

    scalar maxZ2 = zInterval[zi]*(1.0 - zInterval[zi]);

    forAll(z2Interval, z2i)
    {

        Z2 = z2Interval[z2i]*maxZ2;
        Z2.correctBoundaryConditions();

        if(Pstream::master() || !Pstream::parRun())
        {

            if(equilibriumC[zi][z2i] > maxC0[zi][z2i])
            {
                maxC0[zi][z2i] = equilibriumC[zi][z2i];
            }

            outputData[PSRtableTimeOrder::time][zi][z2i][timeIndex] = GREAT;

            outputData[PSRtableTimeOrder::p][zi][z2i][timeIndex] = thermo.p()[0];
            outputData[PSRtableTimeOrder::T][zi][z2i][timeIndex] = thermo.T()[0];

            outputData[PSRtableTimeOrder::Z][zi][z2i][timeIndex] = Z[0];
            outputData[PSRtableTimeOrder::c][zi][z2i][timeIndex] = equilibriumC[zi][z2i] - c0[zi][z2i];
            outputData[PSRtableTimeOrder::cDot][zi][z2i][timeIndex] = 0;
            outputData[PSRtableTimeOrder::fuel][zi][z2i][timeIndex] = virtualYAtEquilibrium[virtualIndexing::fuel][zi][z2i];
            outputData[PSRtableTimeOrder::CO2][zi][z2i][timeIndex] = virtualYAtEquilibrium[virtualIndexing::CO2][zi][z2i];
            outputData[PSRtableTimeOrder::H2O][zi][z2i][timeIndex] = virtualYAtEquilibrium[virtualIndexing::H2O][zi][z2i];
            outputData[PSRtableTimeOrder::O2][zi][z2i][timeIndex] = virtualYAtEquilibrium[virtualIndexing::O2][zi][z2i];
            outputData[PSRtableTimeOrder::N2][zi][z2i][timeIndex] = virtualYAtEquilibrium[virtualIndexing::N2][zi][z2i];
            outputData[PSRtableTimeOrder::CO][zi][z2i][timeIndex] = virtualYAtEquilibrium[virtualIndexing::CO][zi][z2i];
            outputData[PSRtableTimeOrder::H2][zi][z2i][timeIndex] = virtualYAtEquilibrium[virtualIndexing::H2][zi][z2i];

            volScalarField Tfl = flamelets[0]->thermo().T();

            forAll(Youtput, kk)
            {
                outputData[PSRtableTimeOrder::END_ + kk][zi][z2i][timeIndex] = YOutputAtEquilibrium[kk][zi][z2i];
            }

            outputData[outputData.size()-1][zi][z2i][timeIndex] = 0;
        }
    }
}
timeIndex++;

forAll(zInterval, zi)
{

    forAll(z2Interval, z2i)
    {

        Info << "c for Z = " << zInterval[zi] << ", Z2 = " << z2Interval[z2i] << endl;
        Info << outputData[PSRtableTimeOrder::c][zi][z2i] << endl;

        Info << "time for Z = " << zInterval[zi] << ", Z2 = " << z2Interval[z2i] << endl;
        Info << outputData[PSRtableTimeOrder::time][zi][z2i] << endl;

    }
}
