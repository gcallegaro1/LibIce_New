//- Compute cylinder charge motions

label linerIndex = mesh.boundaryMesh().findPatchID(linerName);

scalar minZLiner = min(mesh.boundary()[linerIndex].patch().localPoints()).z();
scalar maxZLiner = max(mesh.boundary()[linerIndex].patch().localPoints()).z();

reduce(minZLiner, minOp<scalar>());
reduce(maxZLiner, maxOp<scalar>());

scalar meanZLiner = 0.5 * (minZLiner + maxZLiner);

vector tumbleCentre(userTumbleCentre.x(), userTumbleCentre.y(), meanZLiner);

Info << "tumbleCentre = " << tumbleCentre << endl;

vector swirlCentre(userSwirlCentre.x(), userSwirlCentre.y(), meanZLiner);

Info << "swirlCentre = " << swirlCentre << endl;

plane tumblePlane
(
    tumbleCentre,
    tumbleAxis
);

plane crossTumblePlane
(
    tumbleCentre,
    crossTumbleAxis
);

plane swirlPlane
(
    tumbleCentre,
    swirlAxis
);

boolList tumbleCells(cylinderOutputAddressing.size(), false);
boolList crossTumbleCells(cylinderOutputAddressing.size(), false);
boolList swirlCells(cylinderOutputAddressing.size(), false);

label nTumbleCells = 0;
label nCrossTumbleCells = 0;
label nSwirlCells = 0;

forAll(tumbleCells, i)
{
    vector centre = mesh.C()[cylinderOutputAddressing[i]];

    scalar tumbleDistance(tumblePlane.distance(centre));
    scalar crossTumbleDistance(crossTumblePlane.distance(centre));
    scalar swirlDistance(swirlPlane.distance(centre));

    if(tumbleDistance < tumbleTol)
    {
        tumbleCells[i] = true;
        nTumbleCells++;
    }
    
    if(crossTumbleDistance < crossTumbleTol)
    {
        crossTumbleCells[i] = true;
        nCrossTumbleCells++;
    }

    if(swirlDistance < swirlTol)
    {
        swirlCells[i] = true;
        nSwirlCells++;
    }

}

reduce(nTumbleCells, sumOp<label>());
reduce(nCrossTumbleCells, sumOp<label>());
reduce(nSwirlCells, sumOp<label>());

Info << "Tumble cells = " << nTumbleCells << endl;
Info << "Cross tumble cells = " << nCrossTumbleCells << endl;
Info << "Swirl cells = " << nSwirlCells << endl;
Info << "Output cells = " << tumbleCells.size() << endl;

scalar denTumble = 0.0;
vector numTumble = vector::zero;
scalar denCrossTumble = 0.0;
vector numCrossTumble = vector::zero;
scalar denSwirl = 0.0;
vector numSwirl = vector::zero;

scalar denTumbleMassWeighted = 0.0;
vector numTumbleMassWeighted = vector::zero;
scalar denCrossTumbleMassWeighted = 0.0;
vector numCrossTumbleMassWeighted = vector::zero;
scalar denSwirlMassWeighted = 0.0;
vector numSwirlMassWeighted = vector::zero;

scalar engineRadPerSec = ((2.0 * constant::mathematical::pi * rpmValue / 60.0)).value();

Info << "Engine speed = " << engineRadPerSec << " [rad/s]" << endl;

// New variables needed for new tumble, crossTumble and swirl calculations -->

scalar denTumbleCorr = 0.0;
vector numTumbleCorr = vector::zero;
scalar denCrossTumbleCorr = 0.0;
vector numCrossTumbleCorr = vector::zero;
scalar denSwirlCorr = 0.0;
vector numSwirlCorr = vector::zero;

scalar denTumbleCorrMassWeighted = 0.0;
vector numTumbleCorrMassWeighted = vector::zero;
scalar denCrossTumbleCorrMassWeighted = 0.0;
vector numCrossTumbleCorrMassWeighted = vector::zero;
scalar denSwirlCorrMassWeighted = 0.0;
vector numSwirlCorrMassWeighted = vector::zero;

scalar denomTumbleForVelCalc = 0.0;
scalar denomCrossTumbleForVelCalc = 0.0;
scalar denomSwirlForVelCalc = 0.0;
vector chargeMotionVelocityComponents(vector::zero);

// <---

forAll(tumbleCells, i)
{
    if(tumbleCells[i])
    {
        const label& celli = cylinderOutputAddressing[i];
        vector r = mesh.C()[celli] - tumbleCentre;

        // Original calculation (with 3D distance) --> correct ONLY if tumbleTol is LOW.
        // Because denominator is not the distance from tumble axis but from a point (tumble center)
        
        //  r -= r.y()*vector(0, 1, 0);

        numTumble += r ^ U[celli];
        denTumble += magSqr(r);//r & r;
        
        numTumbleMassWeighted += rho[celli] * mesh.V()[celli] * r ^ U[celli];
        denTumbleMassWeighted += rho[celli] * mesh.V()[celli] * magSqr(r);//r & r;
        
        
        // New calculation, with distance from tumble axis
        // calculated on tumble plane (valid also if the contribution of
        // the whole 3D field is considered - namely tumbleTol HIGH)
        
        // -- New tumble calculations
        vector rOutTumblePlane = tumbleAxis*(r & tumbleAxis);                    
                            
        vector rTumble = r - rOutTumblePlane;                    
        
        numTumbleCorr += mesh.V()[celli] * rTumble ^ U[celli];
        denTumbleCorr += mesh.V()[celli] * magSqr(rTumble);//rTumble & rTumble;
        
        numTumbleCorrMassWeighted += rho[celli] * mesh.V()[celli] * rTumble ^ U[celli];
        denTumbleCorrMassWeighted += rho[celli] * mesh.V()[celli] * magSqr(rTumble);//rTumble & rTumble;
        denomTumbleForVelCalc += rho[celli] * mesh.V()[celli] * mag(rTumble);
    }
}

reduce(numTumble, sumOp<vector>());
reduce(denTumble, sumOp<scalar>());
reduce(numTumbleMassWeighted, sumOp<vector>());
reduce(denTumbleMassWeighted, sumOp<scalar>());
reduce(numTumbleCorr, sumOp<vector>());
reduce(denTumbleCorr, sumOp<scalar>());
reduce(numTumbleCorrMassWeighted, sumOp<vector>());
reduce(denTumbleCorrMassWeighted, sumOp<scalar>());
reduce(denomTumbleForVelCalc, sumOp<scalar>());

Info << "Tumble is = " << numTumble / (denTumble+SMALL) / engineRadPerSec << endl;
Info << "Tumble corrected is = " << numTumbleCorr / (denTumbleCorr+SMALL) / engineRadPerSec << endl;

forAll(crossTumbleCells, i)
{
    if(crossTumbleCells[i])
    {
        const label& celli = cylinderOutputAddressing[i];
        vector r = mesh.C()[celli] - tumbleCentre;

        // Original calculation (with 3D distance) --> correct ONLY if crossTumbleTol is LOW.
        // Because denominator is not the distance from cross tumble axis but from a point (tumble center)
        
        //  r -= r.y()*vector(0, 1, 0);

        numCrossTumble += r ^ U[celli];
        denCrossTumble += magSqr(r);//r & r;
        
        numCrossTumbleMassWeighted += rho[celli] * mesh.V()[celli] * r ^ U[celli];
        denCrossTumbleMassWeighted += rho[celli] * mesh.V()[celli] * magSqr(r);//r & r;
        
        
        // New calculation, with distance from cross-tumble axis
        // calculated on cross-tumble planes (valid also if the contribution of
        // the whole 3D field is considered - namely crossTumbleTol HIGH)
        
        // -- New cross tumble calculations
        vector rOutCrossTumblePlane = crossTumbleAxis*(r & crossTumbleAxis);
        
        vector rCrossTumble = r - rOutCrossTumblePlane;                    
        
        numCrossTumbleCorr += mesh.V()[celli] * rCrossTumble ^ U[celli];
        denCrossTumbleCorr += mesh.V()[celli] * magSqr(rCrossTumble);//rCrossTumble & rCrossTumble;
        
        numCrossTumbleCorrMassWeighted += rho[celli] * mesh.V()[celli] * rCrossTumble ^ U[celli];
        denCrossTumbleCorrMassWeighted += rho[celli] * mesh.V()[celli] * magSqr(rCrossTumble);//rCrossTumble & rCrossTumble;
        denomCrossTumbleForVelCalc += rho[celli] * mesh.V()[celli] * mag(rCrossTumble);
    }
}

reduce(numCrossTumble, sumOp<vector>());
reduce(denCrossTumble, sumOp<scalar>());
reduce(numCrossTumbleMassWeighted, sumOp<vector>());
reduce(denCrossTumbleMassWeighted, sumOp<scalar>());
reduce(numCrossTumbleCorr, sumOp<vector>());
reduce(denCrossTumbleCorr, sumOp<scalar>());
reduce(numCrossTumbleCorrMassWeighted, sumOp<vector>());
reduce(denCrossTumbleCorrMassWeighted, sumOp<scalar>());
reduce(denomCrossTumbleForVelCalc, sumOp<scalar>());


//- Cross Tumble written afterwards, to avoid changing previous post-processing routines!!


forAll(swirlCells, i)
{
    if(swirlCells[i])
    {
        const label& celli = cylinderOutputAddressing[i];
        vector r = mesh.C()[celli] - swirlCentre;

        // Original calculation (with 3D distance) --> correct ONLY if swirlTol is LOW.
        // Because denominator is not the distance from tumble axis but from a point (tumble center)
        
        // r -= r.z()*vector(0, 0, 1);

        numSwirl += r ^ U[celli];
        denSwirl += magSqr(r);//r & r;
        
        numSwirlMassWeighted += rho[celli] * mesh.V()[celli] * r ^ U[celli];
        denSwirlMassWeighted += rho[celli] * mesh.V()[celli] * magSqr(r);//r & r;
        
        
        // New calculation, with distance from swirl axis
        // calculated on swirl plane (valid also if the contribution of
        // the whole 3D field is considered - namely swirlTol HIGH)
        
        // -- New swirl calculations
        vector rOutSwirlPlane = swirlAxis*(r & swirlAxis);                    
                            
        vector rSwirl = r - rOutSwirlPlane;                    
        
        numSwirlCorr += mesh.V()[celli] * rSwirl ^ U[celli];
        denSwirlCorr += mesh.V()[celli] * magSqr(rSwirl);//rSwirl & rSwirl;
        
        numSwirlCorrMassWeighted += rho[celli] * mesh.V()[celli] * rSwirl ^ U[celli];
        denSwirlCorrMassWeighted += rho[celli] * mesh.V()[celli] * magSqr(rSwirl);//rSwirl & rSwirl;
        denomSwirlForVelCalc += rho[celli] * mesh.V()[celli] * mag(rSwirl);
    }
}

reduce(numSwirl, sumOp<vector>());
reduce(denSwirl, sumOp<scalar>());
reduce(numSwirlMassWeighted, sumOp<vector>());
reduce(denSwirlMassWeighted, sumOp<scalar>());
reduce(numSwirlCorr, sumOp<vector>());
reduce(denSwirlCorr, sumOp<scalar>());
reduce(numSwirlCorrMassWeighted, sumOp<vector>());
reduce(denSwirlCorrMassWeighted, sumOp<scalar>());
reduce(denomSwirlForVelCalc, sumOp<scalar>());

Info << "Swirl is = " << numSwirl / (denSwirl+SMALL) / engineRadPerSec << endl;
Info << "Swirl corrected is = " << numSwirlCorr / (denSwirlCorr+SMALL) / engineRadPerSec << endl;

//-- Average tke

scalar totCylMass = 0.0;
scalar meank = 0.0;

forAll(tumbleCells, i)
{
    const label& celli = cylinderOutputAddressing[i];
    totCylMass += mesh.V()[celli] * rho[celli];
    meank += k[celli] * mesh.V()[celli] * rho[celli];
}

reduce(meank, sumOp<scalar>());
reduce(totCylMass, sumOp<scalar>());

meank /= totCylMass;

//- Cross Tumble

Info << "Cross tumble is = " << numCrossTumble / (denCrossTumble+SMALL) / engineRadPerSec << endl;
Info << "Cross tumble corrected is = " << numCrossTumbleCorr / (denCrossTumbleCorr+SMALL) / engineRadPerSec << endl;

//- Tumble, Cross Tumble and Swirl mass weighted

Info << "Mass weighted Tumble is = " << numTumbleMassWeighted / (denTumbleMassWeighted+SMALL) / engineRadPerSec << endl;
Info << "Mass weighted Cross Tumble is = " << numCrossTumbleMassWeighted / (denCrossTumbleMassWeighted+SMALL) / engineRadPerSec << endl;
Info << "Mass weighted Swirl is = " << numSwirlMassWeighted / (denSwirlMassWeighted+SMALL) / engineRadPerSec << endl;

Info << "Mass weighted Tumble corrected is = " << numTumbleCorrMassWeighted / (denTumbleCorrMassWeighted+SMALL) / engineRadPerSec << endl;
Info << "Mass weighted Cross Tumble corrected is = " << numCrossTumbleCorrMassWeighted / (denCrossTumbleCorrMassWeighted+SMALL) / engineRadPerSec << endl;
Info << "Mass weighted Swirl corrected is = " << numSwirlCorrMassWeighted / (denSwirlCorrMassWeighted+SMALL) / engineRadPerSec << endl;

scalar Kyz = 0.5*::sqr((numTumbleCorrMassWeighted / (denomTumbleForVelCalc+SMALL)) & (tumbleAxis)); // Kinetic energy of tumble around x-axis
scalar Kxz = 0.5*::sqr((numCrossTumbleCorrMassWeighted / (denomCrossTumbleForVelCalc+SMALL)) & (crossTumbleAxis)); // Kinetic energy of tumble around y-axis
scalar Kxy = 0.5*::sqr((numSwirlCorrMassWeighted / (denomSwirlForVelCalc+SMALL)) & (swirlAxis)); // Kinetic energy of swirl
scalar totalTumbleVelocity = ::sqrt(::sqr((numTumbleCorrMassWeighted / (denomTumbleForVelCalc+SMALL)) & (tumbleAxis)) + ::sqr((numCrossTumbleCorrMassWeighted / (denomCrossTumbleForVelCalc+SMALL)) & (crossTumbleAxis))); // Total Tumble velocity

scalar KTotTumble = 0.5*::sqr(totalTumbleVelocity);

if(Pstream::master())
{
    chargeMotions   << runTime.timeName() << "\t" 
                    << ((numTumble / (denTumble+SMALL) / engineRadPerSec) & (tumbleAxis)) << "\t" 
                    << ((numSwirl / (denSwirl+SMALL) / engineRadPerSec) & (swirlAxis)) << "\t"
                    << meank << "\t"
                    << ((numCrossTumble / (denCrossTumble+SMALL) / engineRadPerSec) & (crossTumbleAxis)) << "\t"
                    << ((numTumbleMassWeighted / (denTumbleMassWeighted+SMALL) / engineRadPerSec) & (tumbleAxis)) << "\t"
                    << ((numCrossTumbleMassWeighted / (denCrossTumbleMassWeighted+SMALL) / engineRadPerSec) & (crossTumbleAxis)) << "\t"
                    << ((numSwirlMassWeighted / (denSwirlMassWeighted+SMALL) / engineRadPerSec) & (swirlAxis)) 
                    << endl;
    
    chargeMotionsCorr   << runTime.timeName() << "\t" 
                        << ((numTumbleCorr / (denTumbleCorr+SMALL) / engineRadPerSec) & (tumbleAxis)) << "\t" 
                        << ((numSwirlCorr / (denSwirlCorr+SMALL) / engineRadPerSec) & (swirlAxis))  << "\t"
                        << meank << "\t"
                        << ((numCrossTumbleCorr / (denCrossTumbleCorr+SMALL) / engineRadPerSec) & (crossTumbleAxis)) << "\t"
                        << ((numTumbleCorrMassWeighted / (denTumbleCorrMassWeighted+SMALL) / engineRadPerSec) & (tumbleAxis)) << "\t"
                        << ((numCrossTumbleCorrMassWeighted / (denCrossTumbleCorrMassWeighted+SMALL) / engineRadPerSec) & (crossTumbleAxis)) << "\t"
                        << ((numSwirlCorrMassWeighted / (denSwirlCorrMassWeighted+SMALL) / engineRadPerSec) & (swirlAxis))
                        << endl;

    chargeMotionsKinEnCylinder << runTime.timeName() << "\t" << Kyz << "\t" << Kxz << "\t" << Kxy << "\t" << KTotTumble << endl; 
}



