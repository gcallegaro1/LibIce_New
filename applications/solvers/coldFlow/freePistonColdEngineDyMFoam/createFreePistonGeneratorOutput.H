OFstream freePistonOut(path/"freePKin"+extension);

OFstream cycleOut(path/"cycleOutput"+extension);

OFstream QCombOut(path/"QCombOutput"+extension);

/*
scalar angleOfSector = 0;
scalar nSectors = 1;

bool foundCyclics = false;

forAll(mesh.boundary(), patchi)
{
    if(!foundCyclics && isA<cyclicFvPatch>(mesh.boundary()[patchi]) && (mesh.boundary()[patchi].size() > 0) )
    {
        foundCyclics = true;
        if(mesh.boundary()[patchi].size() > 0)
        {
            vector n = mesh.boundary()[patchi].Sf()[0];
            n /= mag(n);
            angleOfSector = 2.0 * ::acos(mag(n.y()));
        }
    }
}

forAll(mesh.boundary(), patchi)
{
    if(!foundCyclics && isA<wedgeFvPatch>(mesh.boundary()[patchi]))
    {
        foundCyclics = true;
        if(mesh.boundary()[patchi].size() > 0)
        {
            vector n = mesh.boundary()[patchi].Sf()[0];
            n /= mag(n);
            angleOfSector = 2.0 * ::acos(mag(n.y()));
        }
    }
}


reduce(foundCyclics, orOp<bool>());

if(!foundCyclics)
{
    angleOfSector = 2.0*constant::mathematical::pi;
}
*/
            
scalar volFrac = angleOfSector /  (2.0*constant::mathematical::pi);

Info << "Mesh is 1/" << 1.0/volFrac << " of the combustion chamber" << endl;
    
scalar cycleWork = 0;
scalar cycleRoHR = 0;

OFstream cylWorkOut(path/"cycleWork"+extension);
OFstream cyclePhasing(path/"cyclePhasing"+extension);

scalar trapAirMass = 0.0;
scalar pumpAirMass = 0.0;
scalar theoAirMass = 0.0;

scalar trapFuelMass = 0.0;

scalar airIndex = -1;

forAll(gasProperties, i)
{
    if(gasProperties[i].name() == "air")
    {
        airIndex = i;
    }
}

OFstream gasExchangeOut(path/"gasExchange"+extension);

