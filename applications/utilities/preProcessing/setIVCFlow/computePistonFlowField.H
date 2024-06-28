{
    Info << "Setting axial velocity due to piston motion" << endl << endl;

    vector swirlCenter = geometryDict.lookup("center");
    vector swirlAxis = geometryDict.subDict("axes").lookup("swirl");
    vector tumbleAxis = geometryDict.subDict("axes").lookup("tumble");

    // Swirl axes
    vector zT = swirlAxis;
    vector xT = tumbleAxis;
    vector yT = (zT ^ xT);

    xT /= mag(xT);
    yT /= mag(yT);
    zT /= mag(zT);

    // Creating transformed meshes in swirl reference frame
    Pair<vector> xySwirl(xT,yT);                    //Swirl reference frame
    Pair<vector> XY(vector(1,0,0), vector(0,1,0));  //Global reference frame

    Foam::fvMesh meshForSwirl
    (
        Foam::IOobject
        (
            Foam::fvMesh::defaultRegion,
            runTime.timeName(),
            runTime,
            Foam::IOobject::MUST_READ
        )
    );

    globToLoc(meshForSwirl, XY, xySwirl, swirlCenter);

    // =================================================================== //
    Info << "Computing min/max z of chamber (local reference frame)" << endl;

    List<scalar> chamberRange{GREAT, -GREAT};

    // Computing piston reference z coordinate
    {
        scalar pistonReference = geometryDict.lookup<scalar>("pistonReference");
        List<word> pistonPatches = geometryDict.lookup("pistonPatches");

        Foam::List<scalar> pistonRange{GREAT, -GREAT};
        forAll(pistonPatches, patchi)
        {
            word patchName = pistonPatches[patchi];
            label patchID = meshForSwirl.boundaryMesh().findPatchID(patchName);
            
            pistonRange[0] = min(pistonRange[0], min(meshForSwirl.boundary()[patchID].Cf().component(vector::Z)));
            pistonRange[1] = max(pistonRange[1], max(meshForSwirl.boundary()[patchID].Cf().component(vector::Z)));
        }
        chamberRange[0] = pistonRange[0] + pistonReference*(pistonRange[1] - pistonRange[0]);

        Info << "piston z range: ("<< pistonRange[0] << ", " << pistonRange[1] << ")" << endl;
        Info << "piston relative reference: " << pistonReference << endl;
        Info << "piston reference z: " << chamberRange[0] << endl;
    }

    // Chamber z reference coordinate
    chamberRange[1] = geometryDict.lookup<scalar>("maxZHead");
    Info << "head reference z: " << chamberRange[1] << endl;
    Info << endl;

    // =================================================================== //
    scalar pistonVel = runTime.pistonSpeed().value();
    
    Info << "Piston velocity: " << pistonVel << " [m/s]" << endl;
    
    forAll(meshForSwirl.C(), celli)
    {
        scalar Uz = 0.0;
        
        scalar curZ = meshForSwirl.C()[celli].z();
        
        Uz = (1.0-(curZ - chamberRange[0])/(chamberRange[1] - chamberRange[0])) * pistonVel;
        
        if(curZ <= chamberRange[0])
        {
            Uz = pistonVel;
        }
        else if (curZ > chamberRange[1])
        {
            Uz = 0.0;
        }
        
        //Consider local orientation of piston
        U_piston[celli] = globToLoc(vector(0, 0, Uz), xySwirl, XY);
    }
}