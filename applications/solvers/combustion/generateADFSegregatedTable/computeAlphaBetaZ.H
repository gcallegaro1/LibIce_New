
                                scalar alphaZ = Beta1(curZ, curZ2+SMALL);
                                scalar betaZ = Beta2(curZ, curZ2+SMALL);

/* */
                                scalar estZ = 0.0;

                                scalar fMaxZ = 1.0 / (1.0 + (betaZ - 1.0)/(alphaZ - 1.0));

/*

                                {
                                    if(alphaZ > 500.0)
                                    {
										Info << "alphaZ > 500" << endl;
//                                        alphaZ = 500;
//                                        betaZ = ((alphaZ - 1.0) - fMaxZ * (alphaZ - 2.0))/fMaxZ;
                                    }

                                    if(betaZ > 500.0)
                                    {
										Info << "betaZ > 500" << endl;
//                                        betaZ = 500;
//                                        alphaZ = (1.0 + fMaxZ * (betaZ - 2.0))/(1.0 - fMaxZ);
                                    }
                                }
 */
