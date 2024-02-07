rho = thermo.rho(); 
//rho = max(rho, rhoMin);
//rho = min(rho, rhoMax);
//rho.relax();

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

    surfaceScalarField meshFlux = fvc::interpolate(psi)*fvc::meshPhi(psi, U);

    surfaceScalarField::Boundary& bMeshFlux = meshFlux.boundaryFieldRef();
    forAll(phiFixPatchIDs, patchi)
    {
        label patchID = phiFixPatchIDs[patchi];
        forAll(bMeshFlux[patchID], facei)
        {
            bMeshFlux[patchID][facei] = 0.0;
        }

    }
    
    phid -= meshFlux;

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
}
else
{


    surfaceScalarField phiHbyA
    (
        "phiHbyA",
        (
            fvc::flux(rho*HbyA)
            //+ MRF.zeroFilter(rhorAUf*fvc::ddtCorr(rho, U, phi, rhoUf))
        )
    );

    //fvc::makeRelative(phiHbyA, rho, U);
    //MRF.makeRelative(fvc::interpolate(rho), phiHbyA);

    surfaceScalarField meshFlux = fvc::meshPhi(rho, U);

    surfaceScalarField::Boundary& bMeshFlux = meshFlux.boundaryFieldRef();
    forAll(phiFixPatchIDs, patchi)
    {
        label patchID = phiFixPatchIDs[patchi];
        forAll(bMeshFlux[patchID], facei)
        {
            bMeshFlux[patchID][facei] = 0.0;
        }

    }

    phiHbyA -= fvc::interpolate(rho)*meshFlux;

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
        );;

        pEqn.solve();

        if (pimple.finalNonOrthogonalIter())
        {
            phi = phiHbyA + pEqn.flux();
        }
    }

}

#include "rhoEqn.H"
#include "compressibleContinuityErrs.H"

rho = thermo.rho();
//rho = max(rho, rhoMin);
//rho = min(rho, rhoMax);
//rho.relax();

Info<< "rho max/min : " << max(rho).value() << " " << min(rho).value() << endl;

U = HbyA - rAU*fvc::grad(p);
U.correctBoundaryConditions();
fvOptions.correct(U);
K = 0.5*magSqr(U);

// Correct rhoUf if the mesh is moving
fvc::correctRhoUf(rhoUf, rho, U, phi);

if (thermo.dpdt())
{
    dpdt = fvc::ddt(p);
    DpDt = fvc::DDt(surfaceScalarField("phiU", phi/fvc::interpolate(rho)), p);
    
    if (mesh.moving())
    {
        dpdt -= fvc::div(fvc::meshPhi(rho, U), p);
    }
}


Info << "Out from pEqn" << endl;
