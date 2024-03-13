if(layering && writeChargeMotionsData)
{
    label pistonPatchID = -1;
    
    if(!opposedPiston)
    {
        pistonPatchID = mesh.boundaryMesh().findPatchID("piston");
    }
    else
    {
        pistonPatchID = mesh.boundaryMesh().findPatchID("piston1");
    }
    
    label linerPatchID = -1;
    linerPatchID = mesh.boundaryMesh().findPatchID(linerNameForChargeMotions);

    scalarField pistonProjectedArea(mesh.boundary()[pistonPatchID].size(), 0);
    vectorField pistonProjectedAreaCoords(mesh.boundary()[pistonPatchID].size(), vector::zero);

    forAll(pistonProjectedArea, facei)
    {
        pistonProjectedArea[facei] = mesh.boundaryMesh()[pistonPatchID].faceAreas()[facei] & vector(0,0,-1);
        pistonProjectedAreaCoords[facei] = mesh.boundaryMesh()[pistonPatchID].faceCentres()[facei] * pistonProjectedArea[facei];
    }

    scalar totPistonProjectedArea = sum(pistonProjectedArea);
    vector totPistonProjectedAreaCoords = sum(pistonProjectedAreaCoords);

    reduce(totPistonProjectedArea, sumOp<scalar>());
    reduce(totPistonProjectedAreaCoords, sumOp<vector>());

    vector pistonCenter = totPistonProjectedAreaCoords/totPistonProjectedArea;

    Info << "piston center is : " << pistonCenter << endl;

    scalarField linerArea(mesh.boundary()[linerPatchID].size(), 0);
    vectorField linerAreaCoords(mesh.boundary()[linerPatchID].size(), vector::zero);

    forAll(linerArea, facei)
    {
        linerArea[facei] = mag(mesh.boundaryMesh()[linerPatchID].faceAreas()[facei] & vector(1,0,0));
        linerAreaCoords[facei] = mesh.boundaryMesh()[linerPatchID].faceCentres()[facei] * linerArea[facei];
    }

    scalar totLinerArea = sum(linerArea);
    vector totLinerAreaCoords = sum(linerAreaCoords);

    reduce(totLinerArea, sumOp<scalar>());
    reduce(totLinerAreaCoords, sumOp<vector>());

    vector linerCenter = totLinerAreaCoords/totLinerArea;

    Info << "liner center is : " << linerCenter << endl;

    vector tumbleCenter(pistonCenter.x(), pistonCenter.y(), linerCenter.z());
    
    if(usePistonCenter)
    {
        tumbleCenter = vector(pistonCMCx, pistonCMCy, linerCenter.z());
    }
    Info << "tumble center is : " << tumbleCenter << endl;

    vector chargeMotionComponents(vector::zero);
    
    scalar engineRadPerSec = 0.0;

    if(isA<crankConRod>(runTime))
    {
        engineRadPerSec = 2.0 * constant::mathematical::pi * rpm.value() / 60.0;
    }
    else
    {
        engineRadPerSec = 2.0 * constant::mathematical::pi * noConRodRPM / 60.0;
    }

    vector angMomentum(vector::zero);
    scalar engineMomentum(0); 

    forAll(mesh.C(), curCell)
    {
        vector centre = mesh.C()[curCell];
        scalar xDist = mag(centre.x() - pistonCenter.x());
        scalar yDist = mag(centre.y() - pistonCenter.y());
        scalar rCalc = Foam::sqrt(sqr(xDist) + sqr(yDist));
        
        if(rCalc <= refRadius)
        {        
            angMomentum += rho[curCell] * (mesh.cellCentres()[curCell] - tumbleCenter) ^ U[curCell] * mesh.V()[curCell];
            engineMomentum += rho[curCell] * magSqr(mesh.cellCentres()[curCell] - tumbleCenter) * engineRadPerSec * mesh.V()[curCell];
        }
    }

    reduce(angMomentum, sumOp<vector>());
    reduce(engineMomentum, sumOp<scalar>());

    chargeMotionComponents = (angMomentum / (engineMomentum+SMALL));
    
    if(Pstream::master())
    {
        chargeMotionsZone << runTime.timeName() << "\t" << chargeMotionComponents[0] << "\t" << chargeMotionComponents[1] << "\t" << chargeMotionComponents[2] << endl;
    }
}
else if(outputZoneIndex > -1 && writeChargeMotionsData)
{
    label pistonPatchID = -1;
    pistonPatchID = mesh.boundaryMesh().findPatchID("piston");

    label linerPatchID = -1;
    linerPatchID = mesh.boundaryMesh().findPatchID(linerNameForChargeMotions);

    scalarField pistonProjectedArea(mesh.boundary()[pistonPatchID].size(), 0);
    vectorField pistonProjectedAreaCoords(mesh.boundary()[pistonPatchID].size(), vector::zero);

    forAll(pistonProjectedArea, facei)
    {
        pistonProjectedArea[facei] = mesh.boundaryMesh()[pistonPatchID].faceAreas()[facei] & vector(0,0,-1);
        pistonProjectedAreaCoords[facei] = mesh.boundaryMesh()[pistonPatchID].faceCentres()[facei] * pistonProjectedArea[facei];
    }

    scalar totPistonProjectedArea = sum(pistonProjectedArea);
    vector totPistonProjectedAreaCoords = sum(pistonProjectedAreaCoords);

    reduce(totPistonProjectedArea, sumOp<scalar>());
    reduce(totPistonProjectedAreaCoords, sumOp<vector>());

    vector pistonCenter = totPistonProjectedAreaCoords/totPistonProjectedArea;

    Info << "piston center is : " << pistonCenter << endl;

    scalarField linerArea(mesh.boundary()[linerPatchID].size(), 0);
    vectorField linerAreaCoords(mesh.boundary()[linerPatchID].size(), vector::zero);

    forAll(linerArea, facei)
    {
        linerArea[facei] = mag(mesh.boundaryMesh()[linerPatchID].faceAreas()[facei] & vector(1,0,0));
        linerAreaCoords[facei] = mesh.boundaryMesh()[linerPatchID].faceCentres()[facei] * linerArea[facei];
    }

    scalar totLinerArea = sum(linerArea);
    vector totLinerAreaCoords = sum(linerAreaCoords);

    reduce(totLinerArea, sumOp<scalar>());
    reduce(totLinerAreaCoords, sumOp<vector>());

    vector linerCenter = totLinerAreaCoords/totLinerArea;

    Info << "liner center is : " << linerCenter << endl;

    vector tumbleCenter(pistonCenter.x(), pistonCenter.x(), linerCenter.z());

    Info << "tumble center is : " << tumbleCenter << endl;

    vector chargeMotionComponents(vector::zero);

    scalar engineRadPerSec = 0.0;

    if(isA<crankConRod>(runTime))
    {
        engineRadPerSec = 2.0 * constant::mathematical::pi * rpm.value() / 60.0;
    }
    else
    {
        engineRadPerSec = 2.0 * constant::mathematical::pi * noConRodRPM / 60.0;
    }

    vector angMomentum(vector::zero);
    scalar engineMomentum(0);

    const cellZone& cz = mesh.cellZones()[outputZoneIndex];    

    forAll(cz, i)
    {
        label curCell = cz[i];
        
        angMomentum += rho[curCell] * (mesh.cellCentres()[curCell] - tumbleCenter) ^ U[curCell] * mesh.V()[curCell];
        engineMomentum += rho[curCell] * magSqr(mesh.cellCentres()[curCell] - tumbleCenter) * engineRadPerSec * mesh.V()[curCell];

    }

    reduce(angMomentum, sumOp<vector>());
    reduce(engineMomentum, sumOp<scalar>());

    chargeMotionComponents = (angMomentum / (engineMomentum+SMALL));
    
    if(Pstream::master())
    {
        chargeMotionsZone << runTime.timeName() << "\t" << chargeMotionComponents[0] << "\t" << chargeMotionComponents[1] << "\t" << chargeMotionComponents[2] << endl;
    }
}
