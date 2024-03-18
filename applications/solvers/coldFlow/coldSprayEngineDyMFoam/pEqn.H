Info << "rho p Eqn" << endl;

rho = thermo.rho();
rho = max(rho, rhoMin);
rho = min(rho, rhoMax);

Info << "rho min/max" << endl;

rho.relax();

volScalarField rAU(1.0/UEqn.A());
surfaceScalarField rhorAUf("rhorAUf", fvc::interpolate(rho*rAU));
volVectorField HbyA(constrainHbyA(rAU*UEqn.H(), U, p));

if (pimple.nCorrPiso() <= 1)
{
    tUEqn.clear();
}

if (pimple.transonic())
{
    surfaceScalarField phid
    (
        "phid",
        fvc::interpolate(psi)
       *(
            fvc::flux(HbyA)
        /*            
          + MRF.zeroFilter
            (
                rhorAUf*fvc::ddtCorr(rho, U, phi, rhoUf)/fvc::interpolate(rho)
            )
        */
                    
        )
    );

    //fvc::makeRelative(phid, psi, U);
    //MRF.makeRelative(fvc::interpolate(psi), phid);

    //Changed to handle fixed piston mesh
    surfaceScalarField meshFlux
    (
        IOobject
        (
            "meshFlux",
             runTime.timeName(),
             mesh,
             IOobject::NO_READ,
             IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("phid", phid.dimensions(), 0)
    );
    
    if(mesh.moving())
    {
        meshFlux = fvc::interpolate(psi)*fvc::meshPhi(psi, U);
    }
    // <--

    surfaceScalarField::Boundary& bMeshFlux = meshFlux.boundaryFieldRef();
    forAll(phiFixPatchIDs, patchi)
    {
        label patchID = phiFixPatchIDs[patchi];
        forAll(bMeshFlux[patchID], facei)
        {
            bMeshFlux[patchID][facei] = 0.0;
        }

    }
    
    Info << "pre mesh flux" << endl;
    
    phid -= meshFlux;

    Info << "post mesh flux" << endl;

    surfaceScalarField::Boundary& phidb =  phid.boundaryFieldRef();
    surfaceScalarField::Boundary& phib =  phi.boundaryFieldRef();

    Info << "fixLinerVelocity" << endl;

    if(fixLinerVelocity)
    {
        forAll(phid.boundaryField(), patchi)
        {
            if(mesh.boundaryMesh()[patchi].name() == "liner")
            {
                forAll(phi.boundaryField()[patchi],facei)
                {
                    phidb[patchi][facei] = 0.0;
                }
            }
        }
    }

    Info << "fixLinerVelocity end" << endl;

    while (pimple.correctNonOrthogonal())
    {
        fvScalarMatrix pEqn
        (
            fvm::ddt(psi, p)
          + fvm::div(phid, p)
          - fvm::laplacian(rhorAUf, p)
         ==
            fvOptions(psi, p, rho.name())
        #ifdef _withSpray
          + parcels.Srho()
        #endif
        );

        pEqn.solve();

        if (pimple.finalNonOrthogonalIter())
        {
            phi == pEqn.flux();
        }
    }

    if(fixLinerVelocity)
    {
        forAll(phi.boundaryField(), patchi)
        {
            if(mesh.boundaryMesh()[patchi].name() == "liner")
            {
                forAll(phi.boundaryField()[patchi],facei)
                {
                    phib[patchi][facei] = 0.0;
                }
            }
        }
    }  
}
else
{
    
    Info << "phiHbyA" << endl;

    surfaceScalarField phiHbyA
    (
        "phiHbyA",
        fvc::flux(rho*HbyA)
      //+ MRF.zeroFilter(rhorAUf*fvc::ddtCorr(rho, U, phi, rhoUf))
    );

    //fvc::makeRelative(phiHbyA, rho, U);

    Info << "meshFlux" << endl;
    //Changed to handle fixed piston mesh
    surfaceScalarField meshFlux
    (
        IOobject
        (
            "meshFlux",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("phiHbyA", phiHbyA.dimensions()/dimDensity, 0)
    );
    
    Info << "mesh.moving()" << endl;
    if(mesh.moving())
    {
        meshFlux = fvc::meshPhi(rho, U);
    }
    // <--

    Info << "bMeshFlux" << endl;
    surfaceScalarField::Boundary& bMeshFlux = meshFlux.boundaryFieldRef();
    forAll(phiFixPatchIDs, patchi)
    {
        label patchID = phiFixPatchIDs[patchi];
        forAll(bMeshFlux[patchID], facei)
        {
            bMeshFlux[patchID][facei] = 0.0;
        }

    }

    Info << "pre mesh flux" << endl;
    phiHbyA -= fvc::interpolate(rho)*meshFlux;
    Info << "post mesh flux" << endl;

    //MRF.makeRelative(fvc::interpolate(rho), phiHbyA);

    // Update the pressure BCs to ensure flux consistency
    //constrainPressure(p, rho, U, phiHbyA, rhorAUf, MRF);

    surfaceScalarField::Boundary& phiHbyAb =  phiHbyA.boundaryFieldRef();


    Info << "fixLinerVelocity " << endl;

    if(fixLinerVelocity)
    {
        forAll(phiHbyA.boundaryField(), patchi)
        {
            if(mesh.boundaryMesh()[patchi].name() == "liner")
            {
                forAll(phiHbyA.boundaryField()[patchi],facei)
                {
                    phiHbyAb[patchi][facei] = 0.0;
                }
            }
        }
    }

    Info << "fixLinerVelocity end" << endl;

    while (pimple.correctNonOrthogonal())
    {
        fvScalarMatrix pEqn
        (
            fvm::ddt(psi, p)
          + fvc::div(phiHbyA)
          - fvm::laplacian(rhorAUf, p)
         ==
            fvOptions(psi, p, rho.name())
        #ifdef _withSpray
          + parcels.Srho()
        #endif
        );

        pEqn.solve();

        if (pimple.finalNonOrthogonalIter())
        {
            phi = phiHbyA + pEqn.flux();
        }
    }
}

surfaceScalarField::Boundary& phib =  phi.boundaryFieldRef();

if(fixLinerVelocity)
{
    forAll(phi.boundaryField(), patchi)
    {
        if(mesh.boundaryMesh()[patchi].name() == "liner")
        {
            forAll(phi.boundaryField()[patchi],facei)
            {
                phib[patchi][facei] = 0.0;
            }
        }
    }
}

pControl.limit(p);

#include "rhoEqn.H"
#include "compressibleContinuityErrs.H"

// Explicitly relax pressure for momentum corrector
p.relax();

// Recalculate density from the relaxed pressure
rho = thermo.rho();
rho = max(rho, rhoMin);
rho = min(rho, rhoMax);
rho.relax();

Info<< "rho max/min : " << max(rho).value()
    << " " << min(rho).value() << endl;

U = HbyA - rAU*fvc::grad(p);
U.correctBoundaryConditions(); 
fvOptions.correct(U);
K = 0.5*magSqr(U);

// Correct rhoUf if the mesh is moving
//fvc::correctRhoUf(rhoUf, rho, U, phi);

if (thermo.dpdt())
{
    dpdt = fvc::ddt(p);
    DpDt = fvc::DDt(surfaceScalarField("phiU", phi/fvc::interpolate(rho)), p);
    //DpDt = fvc::ddt(p);
    
    if (mesh.moving())
    {
        dpdt -= fvc::div(fvc::meshPhi(rho, U), p);
        //DpDt -= fvc::div(fvc::meshPhi(rho, U), p);
    }
}
