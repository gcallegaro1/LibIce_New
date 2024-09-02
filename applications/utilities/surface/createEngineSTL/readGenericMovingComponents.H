// * * * Read generic moving components (e.g. injectors)

//- Lists of 
DynamicList<word> componentsToMoveNameList(0);              //- User-defined name of components to move
DynamicList<dictionary> componentsToMoveDicts(0);           //- Dictionaries
DynamicList<word> componentsPatchNameForNormal(0);          //- Patch name to calculate the moving axis, as normal direction
DynamicList<wordList> componentsPatchesToMove(0);           //- Patches to move
DynamicList<vector> componentsUserDefAxis(0);               //- Moving axis manually defined by the user


//- Read from dictionary
if (createEngineSTLDict.found("componentsToMove"))
{
    List<word> readListOfComponents(createEngineSTLDict.lookup< List<word> >("componentsToMove"));
    componentsToMoveNameList.append(readListOfComponents);
    
    forAll(componentsToMoveNameList, itemI)
    {
        word itemIDictName = componentsToMoveNameList[itemI]+"Dict";
        
        if (createEngineSTLDict.found(itemIDictName))
        {
            const dictionary& itemIDict = createEngineSTLDict.subDict(itemIDictName);
            componentsToMoveDicts.append(itemIDict);
            
            //- Read itemI stuff...
            
            //- Read lift profile and store into "componentsLifts" list, where first 2 elements are: 0=intake valve; 1=exhaustValve.
            word itemILiftFile = itemIDict.lookup("liftProfileFile");
            fileName itemILiftFileName(runTime.constant()/itemILiftFile);
            IFstream itemILifts(itemILiftFileName);
            
            if (!itemILifts.good())
            {
                FatalErrorIn("createEngineSTL/readGenericMovingComponents.H")
                << "cannot read from file: " << itemILiftFileName << endl
                    << exit(FatalError);
            }
            
            componentsLifts.append
            (
                autoPtr<IFstream>
                (   
                    new IFstream
                    (
                        itemILiftFileName
                    )
                )
            );
            
            
            
            //- Read minimum lift and store into "componentsMinLifts" list, where first 2 elements are: 0=intake valve; 1=exhaustValve.
            scalar intakeMinLiftI = readScalar(itemIDict.lookup("minLift"));
            
            componentsMinLifts.append(intakeMinLiftI);
            
            
            
            //- Read patch name to calculate the moving axis of the itemI, as normal direction
            word patchNameForNormalI = itemIDict.lookup("patchNameForNormalAxis");
            
            componentsPatchNameForNormal.append(patchNameForNormalI);
            
            
            
            //- Read list of patches to move of the itemI
            wordList patchesToMoveI = itemIDict.lookup("patchesToMove");
            
            componentsPatchesToMove.append(patchesToMoveI);
            
            
            
            //- Read user defined moving axis of the itemI, if present
            vector axisForMotionI = itemIDict.lookupOrDefault<vector>("userDefinedAxis",vector::zero);
            
            componentsUserDefAxis.append(axisForMotionI);
            
            
        }
        else
        {            
            FatalErrorIn
            (
                "createEngineSTL.C"
            )   << "    --> " << itemIDictName << " not found in " << createEngineSTLDict.name() << " dictionary. " << nl
                << "        Please add the '" << itemIDictName << "' in " << createEngineSTLDict.name() << " dictionary" << nl
                << "            or " << nl 
                << "        remove the field " <<  componentsToMoveNameList[itemI] << " from 'componentsToMove' list in " << createEngineSTLDict.name() << " dictionary."
                << abort(FatalError);
        }
    }
}
