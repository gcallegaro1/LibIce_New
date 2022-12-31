Switch fixMeshFlux(false);
wordList patchesToFix(0);
labelList phiFixPatchIDs(0);

if(runTime.engineDict().found("fixMeshFlux"))
{
    fixMeshFlux = Switch(runTime.engineDict().lookup("fixMeshFlux"));
    patchesToFix = wordList(runTime.engineDict().lookup("patchesToFix"));
    phiFixPatchIDs.setSize(patchesToFix.size());
    
    forAll(phiFixPatchIDs, patchi)
    {
        label patchID = mesh.boundaryMesh().findPatchID(patchesToFix[patchi]);
        if(patchID < 0)
        {
            FatalErrorIn("Cannot find patch named ") << patchesToFix[patchi] << abort(FatalError) << endl;
        }
        else
        {
            phiFixPatchIDs[patchi] = patchID;
        }
    }     
}
