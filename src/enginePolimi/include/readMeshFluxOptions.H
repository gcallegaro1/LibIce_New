Switch fixMeshFlux(false);
wordList patchesToFix(0);
labelList phiFixPatchIDs(0);

if
(
    #ifdef _isEngineSolver
        runTime.engineDict().found("fixMeshFlux")
    #else
        combustionProperties.found("fixMeshFlux")
    #endif
)
{
    #ifdef _isEngineSolver
        fixMeshFlux = Switch(runTime.engineDict().lookup("fixMeshFlux"));
        patchesToFix = wordList(runTime.engineDict().lookup("patchesToFix"));
    #else
        fixMeshFlux = Switch(combustionProperties.lookup("fixMeshFlux"));
        patchesToFix = wordList(combustionProperties.lookup("patchesToFix"));
    #endif
    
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
