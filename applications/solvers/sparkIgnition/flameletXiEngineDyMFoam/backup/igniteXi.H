
    DynamicList<label> ignCellsForXi;
    scalarField xiInIgnCells;

    forAll (ign.sites(), i)
    {

        const ignitionSite& ignSite = ign.sites()[i];

        if (ignSite.igniting())
        {

            forAll(ignSite.cells(), icelli)
            {
                label celli = ignSite.cells()[icelli];
                if(celli > -1)
                {
                    ignCellsForXi.append(celli);
                    xiInIgnCells.append(XiEq[celli]);
                }                    
            }            
        }
    }
    
    labelList cellsToSet = ignCellsForXi.shrink();
    scalarField xiToSet(cellsToSet.size());

    forAll(xiToSet, i)
    {
        xiToSet[i]  = xiInIgnCells[i];
    }
    
    Pout << "cellsToSet.size() = " << cellsToSet.size() << endl;
    Pout << "xiToSet.size() = " << xiToSet.size() << endl;

    XiEqn.setValues(cellsToSet, xiToSet);

/*
    {
        
        Pout << "Lists" << endl;
        
        const cellList& cells = mesh.cells();
        const labelUList& own = mesh.owner();
        const labelUList& nei = mesh.neighbour();

        Pout << "Diag/psi" << endl;

        scalarField& Diag = XiEqn.diag();
        scalarField& psi = Xi.internalField();

        Pout << "cellsToSet" << endl;
        Pout << "max cellsToSet = " << max(cellsToSet) << ", min cellsToSet = " << min(cellsToSet) << endl;
        Pout << "Xi.internalField().size() = " << Xi.internalField().size() << endl;

        forAll(cellsToSet, i)
        {
            const label celli = cellsToSet[i];
            const scalar& value = xiToSet[i];

            psi[celli] = value;
            XiEqn.source()[celli] = value*Diag[celli];

            if (XiEqn.symmetric() || XiEqn.asymmetric())
            {
                const cell& c = cells[celli];

                forAll(c, j)
                {
                    const label facei = c[j];

                    if (mesh.isInternalFace(facei))
                    {
                        if (XiEqn.symmetric())
                        {
                            if (celli == own[facei])
                            {
                                XiEqn.source()[nei[facei]] -= XiEqn.upper()[facei]*value;
                            }
                            else
                            {
                                XiEqn.source()[own[facei]] -= XiEqn.upper()[facei]*value;
                            }

                            XiEqn.upper()[facei] = 0.0;
                        }
                        else
                        {
                            if (celli == own[facei])
                            {
                                XiEqn.source()[nei[facei]] -= XiEqn.lower()[facei]*value;
                            }
                            else
                            {
                                XiEqn.source()[own[facei]] -= XiEqn.upper()[facei]*value;
                            }

                            XiEqn.upper()[facei] = 0.0;
                            XiEqn.lower()[facei] = 0.0;
                        }
                    }
                    else
                    {
                        label patchi = mesh.boundaryMesh().whichPatch(facei);

                        if (XiEqn.internalCoeffs()[patchi].size())
                        {
                            label patchFacei =
                                mesh.boundaryMesh()[patchi].whichFace(facei);

                            XiEqn.internalCoeffs()[patchi][patchFacei] =
                                pTraits<scalar>::zero;

                            XiEqn.boundaryCoeffs()[patchi][patchFacei] =
                                pTraits<scalar>::zero;
                        }
                    }
                }
            }
        }                                           
    }
*/    
