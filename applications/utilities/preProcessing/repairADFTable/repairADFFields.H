    label curTableInterval = 0;

    forAll(pValues, ip)
    {

        forAll(tValues, it)
        {

            forAll(ChiInterval, ichi)
            {

                forAll(zValues, iz)
                {

                    forAll(z2Values, iz2)
                    {

                       // bool homogeneous(ChiInterval[ichi] < SMALL || z2Values[iz2] < SMALL);
                        
                        bool homogeneous(ChiInterval[ichi] < SMALL);

                        if(tValues[it] < THomogeneous)
                        {
                            homogeneous = true;
                            Info << "Assuming homogeneous mixture for "
                                << " p = " << pValues[ip]
                                << ", T = " << tValues[it]
                                << ", Chi = " << ChiInterval[ichi]
                                << ", Z = " << zValues[iz]
                                << ", Z2 = " << z2Values[iz2] << endl;

                        }

                        if(homogeneous)
                        {
                            Info << "repairing table at"
                            << " p = " << pValues[ip]
                            << ", T = " << tValues[it]
                            << ", Chi = " << ChiInterval[ichi]
                            << ", Z = " << zValues[iz]
                            << ", Z2 = " << z2Values[iz2] << endl;
                        }

                        forAll(cValues, ic)
                        {

                            label PSRIndex =  ip * (tValuesPSR.size()) * (zValuesPSR.size()) * (cValuesPSR.size()) +
                                                it * (zValuesPSR.size()) * (cValuesPSR.size())  +
                                                iz * (cValuesPSR.size()) +
                                                ic;

                            if(homogeneous)
                            {

                                forAll(repairedADFFields, i)
                                {
                                    repairedADFFields[i][curTableInterval] = PSRFields[i][PSRIndex];
                                }
                            }


                            curTableInterval++;

                        }
                    }
                }
            }
        }
    }

    Info << "writing repaired ADF Fields" << endl;
    forAll(repairedADFFields, i)
    {
        Info << "Writing " << repairedADFFields[i].name() << endl;
        repairedADFFields[i].write();
        Info << repairedADFFields[i].name() << " written" << endl;
    }
    Info << "repaired ADF Fields written" << endl;
