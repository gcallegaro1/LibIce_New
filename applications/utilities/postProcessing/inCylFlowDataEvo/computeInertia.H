//- Compute center of mass and inertia radii (swirl and tumble)

vector meanPos = totPos/cylMassSet; // Center of mass

scalar inertiaRadiusSwirlN = 0;
scalar inertiaRadiusSwirlD = 0;

scalar inertiaRadiusTumbleXN = 0;
scalar inertiaRadiusTumbleXD = 0;

scalar inertiaRadiusTumbleYN = 0;
scalar inertiaRadiusTumbleYD = 0;

forAll(cylinderOutputAddressing, i)
{
    label curCell = cylinderOutputAddressing[i];
    
    vector centre = mesh.C()[curCell];
    scalar vol = mesh.V()[curCell];
    scalar density = rho()[curCell];
    
    inertiaRadiusSwirlN += density*vol*(::sqr(centre.x() - meanPos.x()) + ::sqr(centre.y() - meanPos.y()));
    inertiaRadiusSwirlD += density*vol*::sqrt((::sqr(centre.x() - meanPos.x()) + ::sqr(centre.y() - meanPos.y())));
    
    inertiaRadiusTumbleXN += density*vol*(::sqr(centre.z() - meanPos.z()) + ::sqr(centre.y() - meanPos.y()));
    inertiaRadiusTumbleXD += density*vol*::sqrt((::sqr(centre.z() - meanPos.z()) + ::sqr(centre.y() - meanPos.y())));
    
    inertiaRadiusTumbleYN += density*vol*(::sqr(centre.x() - meanPos.x()) + ::sqr(centre.z() - meanPos.z()));
    inertiaRadiusTumbleYD += density*vol*::sqrt((::sqr(centre.x() - meanPos.x()) + ::sqr(centre.z() - meanPos.z())));
}

reduce(inertiaRadiusSwirlN, sumOp<scalar>());
reduce(inertiaRadiusSwirlD, sumOp<scalar>());

reduce(inertiaRadiusTumbleXN, sumOp<scalar>());
reduce(inertiaRadiusTumbleXD, sumOp<scalar>());

reduce(inertiaRadiusTumbleYN, sumOp<scalar>());
reduce(inertiaRadiusTumbleYD, sumOp<scalar>());
        
scalar inertiaRadiusSwirl = inertiaRadiusSwirlN/inertiaRadiusSwirlD;
scalar inertiaRadiusTumbleX = inertiaRadiusTumbleXN/inertiaRadiusTumbleXD;
scalar inertiaRadiusTumbleY = inertiaRadiusTumbleYN/inertiaRadiusTumbleYD;

if(Pstream::master())
{
    baricenterInerRadii << runTime.timeName() << "\t" << meanPos.x() << "\t" << meanPos.y() << "\t" << meanPos.z() << "\t" 
                            << inertiaRadiusSwirl << "\t" << inertiaRadiusTumbleX << "\t" << inertiaRadiusTumbleY << endl;
}    