//- Compute average values of in-cylinder fields
            
scalar vSet = 0.0;
scalar cylMassSet = 0.0;

scalar kAv = 0.0;
scalar epsAv = 0.0;
scalar KAv = 0.0;
scalar magUAv = 0.0;
scalar uPAv = 0.0;             

vector totPos = vector::zero;


forAll(cylinderOutputAddressing, i)
{
    label curCell = cylinderOutputAddressing[i];

    vSet += mesh.V()[curCell];

    scalar dm = rho()[curCell] * mesh.V()[curCell];
    cylMassSet += dm;

    kAv += k[curCell] * dm;
    epsAv += epsilon[curCell] * dm;
    KAv += K[curCell] * dm;
    magUAv += magU[curCell] * dm;
    uPAv += uprime[curCell] * dm;
    
    totPos += rho()[curCell] * mesh.C()[curCell] * mesh.V()[curCell];
}

reduce(vSet, sumOp<scalar>());
reduce(cylMassSet, sumOp<scalar>());

reduce(kAv, sumOp<scalar>());
reduce(epsAv, sumOp<scalar>());
reduce(KAv, sumOp<scalar>());
reduce(magUAv, sumOp<scalar>());
reduce(uPAv, sumOp<scalar>());            

reduce(totPos, sumOp<vector>());

scalar kAvCyl = kAv/cylMassSet;
scalar epsAvCyl = epsAv/cylMassSet;
scalar KAvCyl = KAv/cylMassSet;
scalar magUAvCyl = magUAv/cylMassSet;
scalar uPAvCyl = uPAv/cylMassSet;

if(Pstream::master())
{
    kEpsKUuPCyl << runTime.timeName() << "\t" << kAvCyl << "\t" << epsAvCyl << "\t" << KAvCyl << "\t" << magUAvCyl << "\t" << uPAvCyl << endl;

    //kEpsKUuPCyl << runTime.timeName() << "\t" << k.weightedAverage(mesh.V()).value() << "\t" << epsilon.weightedAverage(mesh.V()).value() << "\t" 
    //            << K.weightedAverage(mesh.V()).value() << "\t" << magU.weightedAverage(mesh.V()).value() << "\t" << uprime.weightedAverage(mesh.V()).value() << endl;
}