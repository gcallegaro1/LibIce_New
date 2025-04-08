
if (!pimple_.SIMPLErho())
{
    rho_ = thermo_.rho();
}

// Thermodynamic density needs to be updated by psi*d(p) after the
// pressure solution
const volScalarField psip0(psi*p_);

volScalarField rAU(1.0/UEqn.A());
surfaceScalarField rhorAUf("rhorAUf", fvc::interpolate(rho_*rAU));
volVectorField HbyA(constrainHbyA(rAU*UEqn.H(), U_, p_));

if (pimple_.nCorrPISO() <= 1)
{
    tUEqn.clear();
}

surfaceScalarField phiHbyA
(
    "phiHbyA",
    fvc::interpolate(rho_)*fvc::flux(HbyA)
  + rhorAUf*fvc::ddtCorr(rho_, U_, phi_)
);

MRF_.makeRelative(fvc::interpolate(rho_), phiHbyA);

// Update the pressure BCs to ensure flux consistency
constrainPressure(p_, rho_, U_, phiHbyA, rhorAUf, MRF_);

if (pimple_.transonic())
{
    surfaceScalarField phid
    (
        "phid",
        (fvc::interpolate(psi)/fvc::interpolate(rho_))*phiHbyA
    );

    phiHbyA -= fvc::interpolate(psi*p_)*phiHbyA/fvc::interpolate(rho_);

    fvScalarMatrix pDDtEqn
    (
        fvc::ddt(rho_) + psi*correction(fvm::ddt(p_))
      + fvc::div(phiHbyA) + fvm::div(phid, p_)
     ==
        fvOptions_(psi, p_, rho_.name())
    );

    while (pimple_.correctNonOrthogonal())
    {
        fvScalarMatrix pEqn(pDDtEqn - fvm::laplacian(rhorAUf, p_));

        // Relax the pressure equation to ensure diagonal-dominance
        pEqn.relax();

        pEqn.solve(mesh_.solver(p_.select(pimple_.finalInnerIter())));

        if (pimple_.finalNonOrthogonalIter())
        {
            phi_ = phiHbyA + pEqn.flux();
        }
    }
}
else
{
    fvScalarMatrix pDDtEqn
    (
        fvc::ddt(rho_) + psi*correction(fvm::ddt(p_))
      + fvc::div(phiHbyA)
     ==
        fvOptions_(psi, p_, rho_.name())
    );

    while (pimple_.correctNonOrthogonal())
    {
        fvScalarMatrix pEqn(pDDtEqn - fvm::laplacian(rhorAUf, p_));

        pEqn.solve(mesh_.solver(p_.select(pimple_.finalInnerIter())));

        if (pimple_.finalNonOrthogonalIter())
        {
            phi_ = phiHbyA + pEqn.flux();
        }
    }
}

// Thermodynamic density update
thermo_.correctRho(psi*p_ - psip0);

#include "rhoEqn_MRF.H"
#include "compressibleContinuityErrs_MRF.H"

// Explicitly relax pressure for momentum corrector
p_.relax();

U_ = HbyA - rAU*fvc::grad(p_);
U_.correctBoundaryConditions();
fvOptions_.correct(U_);
K_ = 0.5*magSqr(U_);

if (pressureControl_.limit(p_))
{
    p_.correctBoundaryConditions();
    rho_ = thermo_.rho();
}
else if (pimple_.SIMPLErho())
{
    rho_ = thermo_.rho();
}

if (thermo_.dpdt())
{
    dpdt_ = fvc::ddt(p_);
}
