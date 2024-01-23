label curCycle = 0;

scalar vCylOld = gSum(mesh.V());
scalar curVCyl = gSum(mesh.V());

scalar dvCyl = 0;

scalar dvCylOld = 0;

scalar timeAtStartCycle = runTime.value();

scalar vCylMin = GREAT;
scalar vCylMax = -GREAT;

scalar strCylMin = GREAT;
scalar strCylMax = -GREAT;

scalar vGSMin = 0;
scalar vGSMax = 0;



