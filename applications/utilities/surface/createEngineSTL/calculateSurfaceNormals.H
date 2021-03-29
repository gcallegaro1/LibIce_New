List<vector> valveAxis
(
    patchNameForNormal.size(),
    vector::zero
);

Info << "Calculate normals to moving patches ... " << endl;

const word cylCrossSect(patchNameForNormal[patchNameForNormal.size()-1]);

vector cylinderAxis =
    (cylCrossSect!="none")?
    calcPatchNormal(combinedSurf,cylCrossSect):
    createEngineSTLDict.lookup("cylinderAxis");
    
if (!valveNormalFromUser)
{
    for(label k=0; k<patchNameForNormal.size()-1; k++)
    {
        valveAxis[k]=calcPatchNormal(combinedSurf,patchNameForNormal[k]);

        //monto: valve axis must point downwards (so lift can be applied without
        //changing sign!)
        if ((valveAxis[k] & cylinderAxis)>0)
        {
            Info << "valveAxis[k] " << valveAxis[k] << endl;
            valveAxis[k] *= -1.0;
        }
    }
}
else 
{
    PtrList< const vector> userValveNormal(2);

    // list of patches: 0=intake valve; 1=exhaustValve; 

    // intake valve
    userValveNormal.set
    (
        0,
        new vector
        (
            createEngineSTLDict.subDict("intakeValves").
                lookup("userValveNormal")
        )
    );

    // ----------------

    //exhaust valves
    userValveNormal.set
    (
        1,
        new vector
        (
            createEngineSTLDict.subDict("exhaustValves")
                .lookup("userValveNormal")
        )
    );

    for(label k=0; k<userValveNormal.size(); k++)
    {
        valveAxis[k]=userValveNormal[k];

        //monto: valve axis must point downwards (so lift can be applied without
        //changing sign!)
        if ((valveAxis[k] & cylinderAxis)>0)
        {
            Info << "valveAxis[k] " << valveAxis[k] << endl;
            valveAxis[k] *= -1.0;
        }
    }
}

Info << endl;
