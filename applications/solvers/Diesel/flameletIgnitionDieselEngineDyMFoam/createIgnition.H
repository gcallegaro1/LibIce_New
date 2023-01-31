ignition ign(combustionProperties, runTime, mesh);

Switch useCellZoneForIgnition(false);
word ignitionCellZoneName("noCells");

if(combustionProperties.found("useCellZoneForIgnition"))
{
    useCellZoneForIgnition = Switch(combustionProperties.lookup("useCellZoneForIgnition"));
    ignitionCellZoneName = word(combustionProperties.lookup("ignitionCellZoneName"));
}

dictionary interpolationSchemes(combustionProperties.subDict("interpolationSchemes"));

autoPtr<interpolation<vector> > UInterpolator(NULL);

Switch movingKernel(false);
if(combustionProperties.found("movingKernel"))
{
    movingKernel = Switch(combustionProperties.lookup("movingKernel"));
}

vector flameKernelPosition = ign.sites()[0].location();
vector flameKernelVelocity = vector::zero;
label flameKernelCell = -1;
scalar ZAtFlameKernelCell = 0;

