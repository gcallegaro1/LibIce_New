Info << "Constructing Spray" << endl;

//pointMesh pMesh(mesh);
//volPointInterpolation vpi(mesh, pMesh);

PtrList<gasHThermoPhysics> gasProperties(composition.Y().size());

Info << "Reading the gas properties" << endl;

forAll (gasProperties, i)
{
    gasProperties.set
    (
        i,
        new gasHThermoPhysics
        (
            //thermo.subDict("thermodynamicProperties").subDict(composition.Y()[i].name())
            thermo.subDict(composition.Y()[i].name())
        )
    );
}

/*
spray dieselSpray
(
    U,
    rho,
    p,
    T,
    composition,
    gasProperties,
    thermo,
    g
);


scalar gasMass0 = fvc::domainIntegrate(rho).value();

if (dieselSpray.twoD())
{
    gasMass0 *= 2.0*constant::mathematical::pi/dieselSpray.angleOfWedge();
}

reduce(gasMass0, sumOp<scalar>());

gasMass0 -= dieselSpray.injectedMass(runTime.value())
          - dieselSpray.liquidMass();
          */
