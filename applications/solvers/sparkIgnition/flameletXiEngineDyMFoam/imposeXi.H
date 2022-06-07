
    DynamicList<label> imposeCellsForXi;
    scalarField xiImposedCells;

    if(imposeXiInSphere)
    {

        Info << "Imposing Xi in a sphere with r = " << sphereXiEqRadius << " m" << endl;


        forAll (ign.sites(), i)
        {

            const ignitionSite& ignSite = ign.sites()[i];

            const vector& position  = ignSite.location();

            forAll(mesh.cellCentres(), celli)
            {
                const vector& centre = mesh.cellCentres()[celli];
                if(mag(position - centre) < sphereXiEqRadius)
                {
                    imposeCellsForXi.append(celli);
                    xiImposedCells.append(XiEq[celli]);
                }
            }
        }


    }
    
    forAll(Xi, celli)
    {
        if(Damkohler[celli] > DaTrans)
        {
            imposeCellsForXi.append(celli);
            xiImposedCells.append(XiEq[celli]);
        }
    }    
        
    labelList cellsToSet = imposeCellsForXi.shrink();
    scalarField xiToSet(xiImposedCells.size());
 
    forAll(xiToSet, i)
    {
        xiToSet[i]  = xiImposedCells[i];
    }
    
    XiEqn.setValues(cellsToSet, xiToSet);

    Pout << "cellsToSet.size() = " << cellsToSet.size() << endl;
    Pout << "xiToSet.size() = " << xiToSet.size() << endl;

