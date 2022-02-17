
    label totExtendedSize = cValuesPSR.size() * zValuesPSR.size() * tValuesPSR.size() * pValuesPSR.size() * ChiInterval.size() * z2Values.size();

    forAll(repairedADFFields, i)
    {
    
        Info << "resizing " << repairedADFFields[i].name() 
            << ", old size = " << repairedADFFields[i].size() 
            << ", new size = " << totExtendedSize 
            << ", PSR size = " << PSRFields[0].size()
            << ", PSR size * Z2 * Chi = " << PSRFields[0].size() * ChiInterval.size() * z2Values.size() << endl;

        repairedADFFields[i].setSize(totExtendedSize, -1);
    }

    scalar minTValue = min(tValues);
    Info << "min temperature value for ADF is " << minTValue << endl;

    label curTableInterval = 0;
    label curADFTableInterval = 0;

    boolList updated(totExtendedSize, false);

    forAll(pValues, ip)
    {

        forAll(tValuesPSR, it)
        {

            forAll(ChiInterval, ichi)
            {

                forAll(zValues, iz)
                {

                    forAll(z2Values, iz2)
                    {

                        //bool homogeneous(ChiInterval[ichi] < SMALL || z2Values[iz2] < SMALL);
                        
                        bool homogeneous(ChiInterval[ichi] < SMALL);
                        if(tValuesPSR[it] < minTValue)
                        {
                            homogeneous = true;
                            Info << "Assuming homogeneous mixture for "
                                << " p = " << pValues[ip]
                                << ", T = " << tValuesPSR[it]
                                << ", Chi = " << ChiInterval[ichi]
                                << ", Z = " << zValues[iz]
                                << ", Z2 = " << z2Values[iz2] << endl;
                        }

                        if(homogeneous)
                        {
                            Info << "repairing table at"
                            << " p = " << pValues[ip]
                            << ", T = " << tValuesPSR[it]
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
                                    updated[curTableInterval] = true;
                                }
                            }
                            else
                            {
                                if(tValuesPSR[it] > minTValue - 0.1)
                                {                            
                                    forAll(repairedADFFields,i)
                                    {
                                        repairedADFFields[i][curTableInterval] = ADFFields[i][curADFTableInterval];
                                        updated[curTableInterval] = true;
                                    }
                                }                               
                            }

                            curTableInterval++;

                            if(tValuesPSR[it] > minTValue - 0.1)
                            {
                                curADFTableInterval++;
                            }

                        }
                    }
                }
            }
        }
    }
    
    forAll(updated, ui)
    {
        if(!updated[ui])
        {
            FatalErrorIn(args.executable()) << "extended fields not updated at " << ui << abort(FatalError);            
        }
    }

    Info << "ADF size = " << ADFFields[0].size() << ", index ADF fields = " << curADFTableInterval << endl;

    Info << "writing repaired ADF Fields" << endl;
    forAll(repairedADFFields, i)
    {
        Info << "Writing " << repairedADFFields[i].name() << endl;
        repairedADFFields[i].write();
        Info << repairedADFFields[i].name() << " written" << endl;
    }
    Info << "repaired ADF Fields written" << endl;

//  rewrite the tableProperties dictionary

    {

        Info << "Writing tableProperties dictionary" << endl;

        IFstream controlFileADF(runTime.path()/"tableProperties");
        dictionary tablePropertiesADF(controlFileADF);

        tableProperties.remove("tValues");
        tableProperties.add("tValues", tValuesPSR);

        OFstream dataStream(tablePath/"tableProperties");
        tableProperties.write(dataStream);

    }

