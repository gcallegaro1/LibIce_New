
                                scalar alphaC = Beta1(curC, curC2+SMALL);
                                scalar betaC = Beta2(curC, curC2+SMALL);

                                scalar estC = 0.0;

                                scalar fMaxC = 1.0 / (1.0 + (betaC - 1.0)/(alphaC - 1.0));

                                {
                                    if(alphaC > 500.0)
                                    {
                                        alphaC = 500;
                                        betaC = ((alphaC - 1.0) - fMaxC * (alphaC - 2.0))/fMaxC;
                                    }

                                    if(betaC > 500.0)
                                    {
                                        betaC = 500;
                                        alphaC = (1.0 + fMaxC * (betaC - 2.0))/(1.0 - fMaxC);
                                    }
                                }
