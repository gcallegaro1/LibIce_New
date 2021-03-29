
                label lastLabel = -1;
                label closestLabel = Zsort.size()/2;
                label back = 0;
                label front = Zsort.size();

                do
                {
                    if(Zi > Zsort[closestLabel])
                    {
                        back = closestLabel;
                        lastLabel = closestLabel;
                        closestLabel = 0.5 * (back + front);
                    }
                    else
                    {
                        front = closestLabel;
                        lastLabel = closestLabel;
                        closestLabel = 0.5 * (back + front);
                    }
                }while(closestLabel != lastLabel);

                bool finishIntegration = false;
                scalar oldPdfIntegral = pdfIntegral;

                label counter = 0;
                label startIndex = closestLabel;

                label zsize = Zsort.size();

                do
                {

                    oldPdfIntegral = pdfIntegral;

                    if((closestLabel+counter) > zsize)
                    {
                        break;
                    }

                    label RIFcelli = Zsort.indices()[closestLabel+counter];

                    scalar zi = Zsort[RIFcelli];
                    scalar pdfValue = pdf(alpha, beta, zi);

                    scalar dZ = pdfValue * volPar[RIFcelli];

                    pdfIntegral += dZ;

                    estZ += zi *  dZ;

                    forAll(Ypar, ns)
                    {
                        if (ns != inertIndex )//&& integrateSpecies_[ns])
                        {
                                YCFD[ns][CFDcelli] += Ypar[ns][RIFcelli] * dZ;
                        }
                        else
                        {
                            YCFD[ns][CFDcelli] += Ypar[ns][RIFcelli] * dZ;
                        }
                    }

                    sootCFD[CFDcelli] += sootPar[RIFcelli] *  dZ;
		    nsootCFD[CFDcelli] += nsootPar[RIFcelli] *  dZ;
		    fvCFD[CFDcelli] += fvPar[RIFcelli] *  dZ;

                    scalar err = mag(oldPdfIntegral-pdfIntegral)/pdfIntegral;

                    counter++;

                    if(counter > minPdfPoints_ && err < minPdfErr_)
                    {
                        finishIntegration = true;
                    }

                }while(!finishIntegration);

                finishIntegration = false;

                counter = 1;
                startIndex = closestLabel;

                do
                {

                    oldPdfIntegral = pdfIntegral;

                    if((closestLabel-counter) < 0)
                    {
                        break;
                    }

                    label RIFcelli = Zsort.indices()[closestLabel-counter];

                    scalar zi = Zsort[RIFcelli];
                    scalar pdfValue = pdf(alpha, beta, zi);

                    scalar dZ = pdfValue * volPar[RIFcelli];

                    pdfIntegral += dZ;

                    estZ += zi *  dZ;

                    forAll(Ypar, ns)
                    {
                        if (ns != inertIndex )//&& integrateSpecies_[ns])
                        {
                                YCFD[ns][CFDcelli] += Ypar[ns][RIFcelli] * dZ;
                        }
                        else
                        {
                            YCFD[ns][CFDcelli] += Ypar[ns][RIFcelli] * dZ;
                        }
                    }

                    sootCFD[CFDcelli] += sootPar[RIFcelli] *  dZ;
		    nsootCFD[CFDcelli] += nsootPar[RIFcelli] *  dZ;
		    fvCFD[CFDcelli] += fvPar[RIFcelli] *  dZ;

                    scalar err = mag(oldPdfIntegral-pdfIntegral)/pdfIntegral;

                    counter++;

                    if(counter > minPdfPoints_ && err < minPdfErr_)
                    {
                        finishIntegration = true;
                    }

                }while(!finishIntegration);