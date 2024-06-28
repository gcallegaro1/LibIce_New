{
    Info << "Computing tumble flow-field: initialization" << endl << endl;

    // Creating auxiliary fields
    volVectorField C
    (
        IOobject
        (
            "C",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
        ),
        mesh,
        vector(0.0, 0.0, 0.0)
    );

    volScalarField ZV
    (
        IOobject
        (
            "ZV",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
        ),
        mesh,
        0.0
    );

    volScalarField PhiX
    (
        IOobject
        (
            "PhiX",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimensionSet(0, 0, 0, 0, 0, 0, 0), 0.0)
    );

    volScalarField PhiY("PhiY", PhiX);

    scalar A{};
    scalar B{};

    // Compute vortex shape functions
    {
        Info << "Shape function parameters" << endl;
        label orderShFunc = initializationDict.lookup<label>("besselFunctionOrder");
        scalar alphaTumble = initializationDict.subDict("shapeParameters").lookup<scalar>("alpha");
        scalar betaTumble = initializationDict.subDict("shapeParameters").lookup<scalar>("beta");
        Switch truncateTumb = initializationDict.lookup<Switch>("truncate");

        scalar gammaTumble = initializationDict.subDict("shapeParameters").lookupOrDefault("gamma", 1.0);
        scalar omegaTumble = initializationDict.subDict("shapeParameters").lookupOrDefault("omega", -1); //Disabled by default

        if (not ((orderShFunc == 1) or (orderShFunc == 2)))
        {
            FatalErrorIn(args[0] + "/initializeTumbleFlow.H")
            << "Acceprable orders of Bessel functions are 1 or 2."
            << endl
            << exit(FatalError);
        }

        Info << "order of bessel function: " << orderShFunc << endl;
        Info << "alpha: " << alphaTumble << endl;
        Info << "beta: " << betaTumble << endl;
        Info << "truancate out of range to zero: " << truncateTumb << endl;
        Info << endl;

        Info << "gamma: " << gammaTumble << endl;
        Info << "omega: " << omegaTumble << endl;
        Info << endl;

        forAll(meshForTumble.C(), celli)
        {
            vector p = meshForTumble.C()[celli];
            C[celli] = p;
            scalar r = ::sqrt(::pow(p[0],2.) + ::pow(p[1],2.)); //localTumbRad(p, tumble_baRatio);
            
            vector2D localTumbleCenterShift(0.0,0.0);
            updateTumbleCenterShiftParameters
            (
                ::max(::min(p[2]/(bore.value()/2.),1.0-SMALL),-1.0+SMALL), 
                origTumbleCenter,
                ellParam,
                omegaTumble,
                Lambda1,
                Lambda2,
                R1,
                R2,
                Gamma,
                localTumbleCenterShift
            );

            // Parameters for non-centered tumble
            Pair<scalar> RT = rhoTheta(p[0],p[1],localTumbleCenterShift,Gamma);
            scalar zV = (getRow(Gamma,2)*gOfTheta(RT[1]))(0,0)*RT[0];
            ZV[celli] = tumbleCenterShiftFunction(::max(::min(p[2]/(bore.value()/2.),1.0-SMALL),-1.0+SMALL), omegaTumble);
            
            scalar rhoQ = computeRho(RT[0], RT[1], 1.0, Gamma);
            scalar rhoP = computeRho(RT[0], RT[1], zV, Gamma);
            
            RectangularMatrix<scalar> xQ = (Gamma*gOfTheta(RT[1]))*rhoQ;
            scalar QT = ::sqrt(::pow(xQ(0,0),2.) + ::pow(xQ(1,0),2.));
            
            scalar PhiXY = radialShapeFunc(rhoP/rhoQ, betaTumble, orderShFunc, truncateTumb);
            scalar PhiMassCons = ::pow(((bore/2.).value()/QT), gammaTumble);
            
            // scalar PhiXY = radialShapeFunc(r/cylinderRadius, betaTumble, orderShFunc, truncateTumb);
            scalar PhiZ = tumbAxialShapeFunc(p.z()/cylinderRadius ,alphaTumble);

            // vector tanDir = computeTumbleTanDir(p, tumble_baRatio);
            vector tanDir = computeTumbleTanDir(RT[0], RT[1], Gamma);
            
            PhiX[celli] = PhiMassCons * PhiXY * PhiZ * tanDir.x();
            PhiY[celli] = PhiMassCons * PhiXY * PhiZ * tanDir.y();
            
            A += (-PhiX[celli]*p.y() + PhiY[celli]*p.x()) * meshForTumble.V()[celli];
            B += sqr(r) * meshForTumble.V()[celli];
        }

        // C.write();
        ZV.write();
    }

    scalar Uref = tumbleRPMRatio.value() * (B/A) * (rpm/60.0*2.0*constant::mathematical::pi).value();
    Info << "Reference flow velocity: " << Uref << " [m/s] " << endl << endl;

    //Create first guess field:
    Info << "Initializing first guess tumble flow-field" << endl;
    forAll(meshForSwirl.C(), celli)
    {
        // Initialize in tumble reference frame
        U_tumble[celli] = Uref * vector(PhiX[celli], PhiY[celli], 0.0);

        // Transform to global reference frame
        U_tumble[celli] = globToLoc(U_tumble[celli], xyTumb, XY);
    }
    
    //Checking tumble ratio:
    {
        scalar newTumbRat = computeTumbRatio(mesh, XY, xyTumb, xySwirl, tumbleCenter, swirlCenter, cylinderRadius, chamberRange[0], U_tumble, rpm.value(), tumbleTol);
        Info << "Tumble ratio (check): " << newTumbRat << endl << endl;
    }
}