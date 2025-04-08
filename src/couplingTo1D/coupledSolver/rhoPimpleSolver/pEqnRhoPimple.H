if ((!mesh_.steady() && !pimple_.simpleRho()) || pimple_.consistent())
{
    rho_ = thermo_.rho();
}

// Thermodynamic density needs to be updated by psi*d(p) after the
// pressure solution
const volScalarField psip0(psi*p_);

volScalarField rAU(1.0/UEqn.A());
surfaceScalarField rhorAUf("rhorAUf", fvc::interpolate(rho_*rAU));

tmp<volScalarField> rAtU
(
    pimple_.consistent()
  ? volScalarField::New("rAtU", 1.0/(1.0/rAU - UEqn.H1()))
  : tmp<volScalarField>(nullptr)
);
tmp<surfaceScalarField> rhorAtUf
(
    pimple_.consistent()
  ? surfaceScalarField::New("rhoRAtUf", fvc::interpolate(rho_*rAtU()))
  : tmp<surfaceScalarField>(nullptr)
);

const volScalarField& rAAtU = pimple_.consistent() ? rAtU() : rAU;
const surfaceScalarField& rhorAAtUf =
    pimple_.consistent() ? rhorAtUf() : rhorAUf;

volVectorField HbyA(constrainHbyA(rAU*UEqn.H(), U_, p_));

if (pimple_.nCorrPiso() <= 1)
{
    tUEqn.clear();
}
surfaceScalarField phiHbyA
(
    "phiHbyA",
    fvc::interpolate(rho_)*fvc::flux(HbyA)
  + MRF_.zeroFilter(rhorAUf*fvc::ddtCorr(rho_, U_, phi_, rhoUf_))
);

fvc::makeRelative(phiHbyA, rho_, U_);
MRF_.makeRelative(fvc::interpolate(rho_), phiHbyA);

bool adjustMass = false;

// Update the pressure BCs to ensure flux consistency
constrainPressure(p_, rho_, U_, phiHbyA, rhorAAtUf, MRF_);

if (pimple_.transonic())
{
    surfaceScalarField phid
    (
        "phid",
        (fvc::interpolate(psi)/fvc::interpolate(rho_))*phiHbyA
    );

    phiHbyA -= fvc::interpolate(psi*p_)*phiHbyA/fvc::interpolate(rho_);

    if (pimple_.consistent())
    {
        phiHbyA += (rhorAAtUf - rhorAUf)*fvc::snGrad(p_)*mesh_.magSf();
        HbyA += (rAAtU - rAU)*fvc::grad(p_);
    }

    fvScalarMatrix pDDtEqn
    (
        fvc::ddt(rho_) + psi*correction(fvm::ddt(p_))
      + fvc::div(phiHbyA) + fvm::div(phid, p_)
     ==
        fvOptions_(psi, p_, rho_.name())
    );

    while (pimple_.correctNonOrthogonal())
    {
        fvScalarMatrix pEqn(pDDtEqn - fvm::laplacian(rhorAAtUf, p_));

        // Relax the pressure equation to ensure diagonal-dominance
        pEqn.relax();

        pEqn.setReference
        (
            pressureControl_.refCell(),
            pressureControl_.refValue()
        );

        pEqn.solve();

        if (pimple_.finalNonOrthogonalIter())
        {
            phi_ = phiHbyA + pEqn.flux();
        }
    }
}
else
{
    if (mesh_.steady())
    {
        adjustMass = adjustPhi(phiHbyA, U_, p_);
    }

    if (pimple_.consistent())
    {
        phiHbyA += (rhorAAtUf - rhorAUf)*fvc::snGrad(p_)*mesh_.magSf();
        HbyA += (rAAtU - rAU)*fvc::grad(p_);
    }

    fvScalarMatrix pDDtEqn
    (
        fvc::ddt(rho_) + psi*correction(fvm::ddt(p_))
      + fvc::div(phiHbyA)
     ==
        fvOptions_(psi, p_, rho_.name())
    );

    while (pimple_.correctNonOrthogonal())
    {
        fvScalarMatrix pEqn(pDDtEqn - fvm::laplacian(rhorAAtUf, p_));

        pEqn.setReference
        (
            pressureControl_.refCell(),
            pressureControl_.refValue()
        );

        pEqn.solve();

        if (pimple_.finalNonOrthogonalIter())
        {
            phi_ = phiHbyA + pEqn.flux();
        }
    }
}

if (mesh_.steady())
{
   //TBD  #include "incompressible/continuityErrs.H"
}
else
{
    const bool limitedp = pressureControl_.limit(p_);

    // Thermodynamic density update
    thermo_.correctRho(psi*p_ - psip0);

    if (limitedp)
    {
        rho_ = thermo_.rho();
    }

    #include "rhoEqn.H"
    #include "compressibleContinuityErrs.H"
}

// Explicitly relax pressure for momentum corrector
p_.relax();

U_ = HbyA - rAU*fvc::grad(p_);
U_.correctBoundaryConditions();
fvOptions_.correct(U_);
K_ = 0.5*magSqr(U_);

if (mesh_.steady())
{
    pressureControl_.limit(p_);
}

// For steady compressible closed-volume cases adjust the pressure level
// to obey overall mass continuity
if (adjustMass && !thermo_.incompressible())
{
    p_ += (initialMass_ - fvc::domainIntegrate(thermo_.rho()))
        /fvc::domainIntegrate(psi);
    p_.correctBoundaryConditions();
}

if (mesh_.steady() || pimple_.simpleRho() || adjustMass)
{
    rho_ = thermo_.rho();
}

// Correct rhoUf if the mesh is moving
fvc::correctRhoUf(rhoUf_, rho_, U_, phi_);

if ((mesh_.steady() || pimple_.simpleRho()) && !pimple_.transonic())
{
    rho_.relax();
}

if (thermo_.dpdt())
{
    dpdt_ = fvc::ddt(p_);

    if (mesh_.moving())
    {
        dpdt_ -= fvc::div(fvc::meshPhi(rho_, U_), p_);
    }
}
