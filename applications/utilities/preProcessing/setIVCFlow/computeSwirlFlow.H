// Reference frame
Info << "Creating reference frame for swirl" << endl;
vector swirlCenter = geometryDict.lookup("center");
vector swirlAxis = geometryDict.subDict("axes").lookup("swirl");
vector tumbleAxis = geometryDict.subDict("axes").lookup("tumble");

Info << "center: " << swirlCenter << endl;
Info << "swirl axis: " << swirlAxis << endl;
Info << "tumble axis: " << tumbleAxis << endl;
Info << endl;

vector zT = swirlAxis;
vector xT = tumbleAxis;
vector yT = (zT ^ xT);

//swirlAxis doesn't have to be of unit length.
xT /= mag(xT);
yT /= mag(yT);
zT /= mag(zT);

forAll(mesh.C(), celli)
{
    vector c = mesh.C()[celli] - swirlCenter;
    scalar r = ::pow(sqr(c & xT) + sqr(c & yT), 0.5);
    vector tau = ((1./r)*(c & yT))*xT + (-(1./r)*(c & xT))*yT;
    U_swirl[celli] = ((U[celli] - U_piston[celli]) & tau) * tau;
}
