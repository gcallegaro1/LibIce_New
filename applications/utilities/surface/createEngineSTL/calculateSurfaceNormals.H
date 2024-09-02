List<vector> valveAxis
(
    patchNameForNormal.size(),
    vector::zero
);

Info << "Calculate normals to moving patches ... " << endl;

const word cylCrossSect(patchNameForNormal[2]); //- Get piston patchNameForNormal

vector cylinderAxis =
    (cylCrossSect!="none")?
    calcPatchNormal(combinedSurf,cylCrossSect):
    createEngineSTLDict.lookup("cylinderAxis");
    
Info << "cylinderAxis " << cylinderAxis << endl;

    
if (!valveNormalFromUser)
{
    forAll(valveAxis, itemI)
    {
        if(itemI == 2)
        {
            //- Piston
            //- Do nothing
            Info << "valveAxis[" << itemI << "] " << valveAxis[itemI] << " --> No calc for '" << patchNameForNormal[itemI] << "' patch" << endl;
        }
        else
        {
            //- Intake/exhaust valves 
            //  and all other itmes to move
            
            valveAxis[itemI] = calcPatchNormal(combinedSurf,patchNameForNormal[itemI]);

            //monto: valve axis must point downwards (so lift can be applied without
            //changing sign!)
            if ((valveAxis[itemI] & cylinderAxis)>0)
            {
                Info << "valveAxis[" << itemI << "] " << valveAxis[itemI] << " of patch '" << patchNameForNormal[itemI] << "'" << endl;
                valveAxis[itemI] *= -1.0;
            }
        }
    }
}
else 
{
    forAll(valveAxis, itemI)
    {
        if(itemI == 2)
        {
            //- Piston
            //- Do nothing
            Info << "valveAxis[" << itemI << "] " << valveAxis[itemI] << " --> No calc for '" << patchNameForNormal[itemI] << "' patch" << endl;
        }
        else
        {
            //- Intake/exhaust valves 
            //  and all other itmes to move
            
            //- Modify label to jump piston position
            label userVNLabel = itemI;
            
            if(itemI > 2)
            {
                userVNLabel -= 1;
            }
            
            valveAxis[itemI] = userValveNormal[userVNLabel];

            //monto: valve axis must point downwards (so lift can be applied without
            //changing sign!)
            if ((valveAxis[itemI] & cylinderAxis)>0)
            {
                Info << "valveAxis[" << itemI << "] " << valveAxis[itemI] << " of patch '" << patchNameForNormal[itemI] << "'" << endl;
                valveAxis[itemI] *= -1.0;
            }
        }
    }
}

Info << endl;
