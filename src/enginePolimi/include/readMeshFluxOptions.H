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
    
    //- Store only existing patches
    DynamicList<label> actualPhiFixPatchIDs(0);
    
    forAll(patchesToFix, patchi)
    {
        label patchID = mesh.boundaryMesh().findPatchID(patchesToFix[patchi]);
        if(patchID < 0)
        {
            Info << nl << tab << tab << "WARNING in readMeshFluxOptions.H:" << nl
             << tab << tab << "Patch named '" << patchesToFix[patchi] << "' is NOT FOUND --> SKIP IT!" << nl << endl;
        }
        else
        {
            actualPhiFixPatchIDs.append(patchID);
        }
    }
    
    
    //- Set list of patches to fix
    phiFixPatchIDs.setSize(actualPhiFixPatchIDs.size());
    
    forAll(phiFixPatchIDs, patchi)
    {
        phiFixPatchIDs[patchi] = actualPhiFixPatchIDs[patchi];
    }     
}
