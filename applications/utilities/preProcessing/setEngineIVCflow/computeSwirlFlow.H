//Compute swirl
scalar Vphi = (constant::mathematical::pi*swirlRPMRatio*rpm/30).value();
scalar b1 = j1(swirlProfile).value();
scalar b2 = 2.0*b1/swirlProfile.value() - j0(swirlProfile).value();
scalar omega = 0.125*(Vphi*bore*swirlProfile/b2).value();

forAll(mesh.C(), celli)
{
    vector c = mesh.C()[celli] - swirlCenter;
    scalar r = ::pow(sqr(c & xT) + sqr(c & yT), 0.5);
    if (r <= cylinderRadius)
    {
        scalar b = j1(swirlProfile*r/cylinderRadius).value();
        scalar vEff = omega*b;
        r = max(r, SMALL);
        Usw[celli] = ((vEff/r)*(c & yT))*xT + (-(vEff/r)*(c & xT))*yT;
    }
}
