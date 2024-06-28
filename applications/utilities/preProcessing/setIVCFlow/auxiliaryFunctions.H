// Check if directory exists
bool dirExist(string dirName)
{
    struct stat statbuf;
    
    string dirNameString(dirName);
    
    if (stat(dirNameString.c_str(), &statbuf) != -1)
    {
        if (S_ISDIR(statbuf.st_mode))
        {
            return true;
        }
        else
        {
            return false;
        }
    }
    else
    {
        return false;
    }
    
    return true;
}

// Run a command and optionally abort
label runCommand(const string& cmd, const bool& endScript=true)
{
    Info << "Running " << cmd << endl;
    label kk = system(cmd);

    if(endScript && kk != 0)
    {
        Foam::FatalError << "Error running" << endl
        << cmd << endl
        << "Aborted" << endl
        << exit(FatalError);
    }

    return kk;
}

// compute transformation from global reference to local reference through center
point globToLoc
(
    const point p, //Point
    Pair<vector> XY, //Global xy axes
    Pair<vector> xy, //Local xy axes
    const vector center=vector::zero    //Translation of the center of the frame
)
{
    //Translation
    point pNew = p - center;
    
    //Normalization
    xy[0] /= mag(xy[0]);
    xy[1] /= mag(xy[1]);
    XY[0] /= mag(XY[0]);
    XY[1] /= mag(XY[1]);
    
    // Check that both local and global x-y are orthogonal (orthogonal reference frame)
    if 
    (
        ((xy[0] & xy[1]) > SMALL)
        or
        ((XY[0] & XY[1]) > SMALL)
    )
    {
        Foam::FatalError                << endl <<
        "   globToLoc"                  << endl <<
        "   ("                          << endl <<
        "       const vector p,"        << endl <<
        "       const Pair<vector> XY," << endl <<
        "       const Pair<vector> xy"  << endl <<
        "       const vector center"    << endl <<
        "   )"                          << endl <<
        "Error while moving from global to local reference frame: both frames must be orthogonal (x & y = 0)" << endl <<
        exit(FatalError);
    }
    
    // Move x axis:
    const tensor Tx = rotationTensor(xy[0], XY[0]);
    pNew = transform(Tx, p);
    
    xy[1] = transform(Tx, xy[1]);
    
    // Move y axis:
    const tensor Ty = rotationTensor(xy[1], XY[1]);
    pNew = transform(Ty, pNew);
    
    return pNew - transform(Ty,transform(Tx, center));
}

//extend to list
List<point> globToLoc
(
    const List<point>& p, //Points
    Pair<vector> XY, //Global xy axes
    Pair<vector> xy, //Local xy axes
    const vector center=vector::zero    //Translation of the center of the frame
)
{
    List<point> pNew(p.size(), vector::zero);
    forAll(pNew, II)
    {
        pNew[II] = globToLoc(p[II], xy, XY, center);
    }
    return pNew;
}

//extend to field
pointField globToLoc
(
    const pointField& p, //Points
 Pair<vector> XY, //Global xy axes
 Pair<vector> xy, //Local xy axes
 const vector center=vector::zero    //Translation of the center of the frame
)
{
    pointField pNew = p;
    forAll(pNew, II)
    {
        pNew[II] = globToLoc(p[II], xy, XY, center);
    }
    return pNew;
}

// Extend to mesh
void globToLoc
(
    fvMesh& mesh,  //Mesh
    Pair<vector> XY, //Global xy axes
    Pair<vector> xy, //Local xy axes
    const vector center=vector::zero    //Translation of the center of the frame
)
{
    pointField newPoints = globToLoc(mesh.points(), xy, XY, center);
    
    tmp<scalarField> aux = mesh.movePoints(newPoints);
}

// local tumble radial coordinate (assuming p is in local ref frame)
scalar localTumbRad(const point p, const scalar yxRatio)
{
    if (mag(p.x()) < SMALL)
    {
        return mag(p.y())/yxRatio;
    }
    else if (mag(p.y()) < SMALL)
    {
        return mag(p.x())*yxRatio;
    }
    else
    {
        return mag(p.x())/::cos(::atan((p.y())/(p.x()*yxRatio)));
    }
}

// Compute center and b/a ratio of ellipse (tumble vortex)
List<scalar> solveEllipse(const scalar yMax, const scalar yMin, const scalar cylRad, const scalar pentroofAngle)
{
    //Computation of ellipse inscribed in the chamber accounting for:
    //  -) min max z (normalized to cyl. radius)
    //  -) pentroof angle
    
    Info << "Solving elliplse inscribed in chamber with parameters:" << nl <<
    "   yMax: " << yMax << nl <<
    "   yMin: " << yMin << nl <<
    "   cylRad: " << cylRad << nl <<
    "   pentroofAngle: " << pentroofAngle << endl;
    
    if (( pentroofAngle <= 0.0 ) or (pentroofAngle > 180.0))
    {
        Foam::FatalError                        << endl <<
        "   solveElliple"                       << endl <<
        "   ("                                  << endl <<
        "       const scalar yMax,"             << endl <<
        "       const scalar yMin,"             << endl <<
        "       const scalar cylRad,"           << endl <<
        "       const scalar pentroofAngle,"    << endl <<
        "   )"                                  << endl <<
        "Error while computing inscribed ellipse: pentroofAngle must be in range (0,180]." << endl <<
        exit(FatalError);
    }
    
    scalar gamma = ::tan((constant::mathematical::pi/180.0)*(180.0 - pentroofAngle)/2.0);
    Info << "gamma " << gamma << endl;
    
    scalar deltaY = (yMax - yMin);
    scalar a = min(deltaY/(2.*gamma + SMALL), cylRad);
    scalar b = (sqr(deltaY) - sqr(a * gamma))/(2. * deltaY);
    scalar y0 = yMin + b;
    
    Info << "Ellipse parameters: " << nl <<
    "   a: " << a << nl <<
    "   b: " << b << nl <<
    "   y0: " << y0 << endl;
    
    return List<scalar>{a, b, y0};
}

// Bessell shape function:
scalar radialShapeFunc(const scalar r, const scalar beta, const label order=1, const Switch truncate=false)
{
    if ((r > 1.0) and truncate)
    {
        return 0.0;
    }
    
    // Compute value from bessel functions, normalized to maximum:
    scalar y = max(Foam::jn(order, beta*r), 0.0);
    return y;
}

// Shape function for turmble initialization - profile along tumble axis:
scalar tumbAxialShapeFunc(const scalar z, const scalar alpha)
{
    scalar gamma=1.0/(1.0 - alpha);
    scalar y = 0.0;
    if (z < 1.)
    {
        y = 1.0 - ::pow(::mag(z), gamma);
    }
    
    return y;
}

// Compute tangential direction of point in tumble vortex:
vector computeTumbleTanDir(const vector p, const scalar baRatio)
{
    scalar alpha{};
    
    if (mag(p.y()) > SMALL)
    {
        scalar slope =  -::pow(baRatio,2.0) * p.x() / p.y();
        alpha = ::atan(slope);
    }
    else
    {
        alpha = constant::mathematical::pi/2.0 * ::sign(p.x());
    }
    
    vector tanDir(::cos(alpha), ::sin(alpha), 0.0);
    return tanDir * ::sign(p.y());
}

// Computing the tumble ratio:
scalar computeTumbRatio(const fvMesh& mesh, const Pair<vector> XY, const Pair<vector> xyTumb, const Pair<vector> xySwirl, const vector tumbleCenter, const vector swirlCenter, const scalar pistonRadius, const scalar creviceMaxZ, const vectorField& Utum, const scalar rpm, const scalar tumbleTol)
{
    scalar tumbRat = 0.0;
    scalar integralNumerator = 0.0;
    scalar integralDenominator = 0.0;
    
    forAll(mesh.C(), celli)
    {
        vector c = mesh.C()[celli];
        vector cT = globToLoc(c, XY, xyTumb, tumbleCenter);
        vector cSw = globToLoc(c, XY, xySwirl, swirlCenter);
        
        //Variable to check if in cylinder (excluding crevice)
        scalar r = ::pow(sqr(cSw.x()) + sqr(cSw.y()), 0.5);
        scalar z = cSw.z();
        
        //Account only if in cylinder
        if (not ((r >= pistonRadius) and (z <= creviceMaxZ)))
        {
            // Consider only within distance from tumble plane
            if (mag(cT.z()) <= tumbleTol)
            {
                vector u =  globToLoc(Utum[celli], XY, xyTumb);
                vector R = cT - vector(0, 0, cT.z());
                
                integralNumerator += (cT ^ u).z() * mesh.V()[celli];
                integralDenominator += (R & R) * mesh.V()[celli];
            }
        }
    }

    tumbRat = integralNumerator / (integralDenominator * (rpm/60.0*2.0*constant::mathematical::pi) + SMALL);
    return tumbRat;
}

//Extract line from Matrix
RectangularMatrix<scalar> getRow(const SquareMatrix<scalar>& mat, const label r)
{
    RectangularMatrix<scalar> row(1, mat.m(), 0.0);
    for (Foam::label i=0; i<mat.m(); i++)
    {
        row(0,i) = mat(r,i);
    }

    return row;
}

//Auxiliary function:
// (df/drho) with:
//     |rho*cos(theta)
// f = |rho*sin(theta)
//     |rho
RectangularMatrix<scalar> gOfTheta(scalar theta)
{
    RectangularMatrix<scalar> g(3,1,0.0);
    g(0,0) = ::cos(theta);
    g(1,0) = ::sin(theta);
    g(2,0) = 1.0;
    return g;
}

//Auxiliary function:
// (df/d(rho,theta)) with:
//     |rho*cos(theta)
// f = |rho*sin(theta)
//     |rho
RectangularMatrix<scalar> dfdrhoTheta(scalar rho, scalar theta)
{
    RectangularMatrix<scalar> out(3,2,0.0);
    out(0,0) = ::cos(theta);
    out(1,0) = ::sin(theta);
    out(2,0) = 1.0;
    out(0,1) = -rho*::sin(theta);
    out(1,1) = rho*::cos(theta);
    out(2,1) = 0.0;

    return out;
}

// Computation of local parameters rho and theta:
Pair<scalar> rhoTheta(const scalar x, const scalar y, const vector2D& Xt, const SquareMatrix<scalar>& Gamma)
{
    scalar kx = x - Xt[0];
    scalar ky = y - Xt[1];
    
    scalar A = kx*Gamma(1,1) - ky*Gamma(0,1);
    scalar B = kx*Gamma(1,0) - ky*Gamma(0,0);
    scalar C = -(kx*Gamma(1,2) - ky*Gamma(0,2));
    
    scalar psi = ::sqrt(::pow(A,2.) + ::pow(B,2.));
    scalar phi = fmod(std::arg(std::complex<scalar>(A,B)), constant::mathematical::pi*2.0);
    
    scalar theta = fmod(::asin((C + SMALL)/(psi + SMALL)) - phi, 2.*constant::mathematical::pi);
    scalar rho = kx/((getRow(Gamma, 0)*gOfTheta(theta))(0,0));

    return Pair<scalar>(rho,theta);
}

// Compute tangential direction of point in tumble vortex:
vector computeTumbleTanDir(const scalar rho, const scalar theta, const SquareMatrix<scalar>& Gamma)
{
    RectangularMatrix<scalar> M = Gamma*dfdrhoTheta(rho,theta);

    // Set positive direction along theta
    scalar dTheta = 1.0;
    scalar dRho = -M(2,1)/M(2,0)*dTheta;

    scalar taux = M(0,0)*dRho + M(0,1)*dTheta;
    scalar tauy = M(1,0)*dRho + M(1,1)*dTheta;

    vector tanDir(taux, tauy, 0.0);
    tanDir /= mag(tanDir);
    return tanDir;
}

scalar computeRho(const scalar rho, const scalar theta, const scalar z, const SquareMatrix<scalar>& Gamma)
{
    RectangularMatrix<scalar> M = Gamma*dfdrhoTheta(rho,theta);
    return z/M(2,0);
}

scalar tumbleCenterShiftFunction(const scalar zNorm, const scalar omega)
{
    if (omega < 0)
    {
        return 1.0;
    }

    scalar y = 1. - 1./(::pow(1. - ::mag(zNorm),omega) + SMALL);
    scalar res = (::exp(-::pow(y,2.)/(omega + SMALL)));
    return res;
}

void updateTumbleCenterShiftParameters(
    const scalar zNorm, 
    const vector2D& origTumbleCenter,
    const scalarList& ellParam,
    const scalar omega,
    SquareMatrix<scalar>& Lambda1,
    SquareMatrix<scalar>& Lambda2, 
    SquareMatrix<scalar>& R1, 
    SquareMatrix<scalar>& R2,
    SquareMatrix<scalar>& Gamma,
    vector2D& localTumbleCenterShift
    )
{

    localTumbleCenterShift = origTumbleCenter*tumbleCenterShiftFunction(zNorm, omega);

    // Parameters for tumble center schifting
    // NOTE: Angles in range [0;2*pi]

    Lambda2(0,0) = ellParam[0];
    Lambda2(1,1) = ellParam[1];
    Lambda2(2,2) = 1.0;

    scalar beta = fmod(-std::arg(std::complex<scalar>(localTumbleCenterShift[0],localTumbleCenterShift[1])),2.*constant::mathematical::pi);
    R1(0,0) = ::cos(beta);
    R1(0,1) = -::sin(beta);
    R1(1,0) = ::sin(beta);
    R1(1,1) = ::cos(beta);
    R1(2,2) = 1.0;
    
    RectangularMatrix<scalar> xT4(3,1,0.0);
    xT4(0,0) = localTumbleCenterShift[0]/ellParam[0];
    xT4(1,0) = localTumbleCenterShift[1]/ellParam[1];
    RectangularMatrix<scalar> xT3 = R1 * xT4;

    scalar alpha = fmod(std::arg(std::complex<scalar>(xT3(0,0), 1. - ::sqrt(1. - ::pow(xT3(0,0), 2.)))),2.*constant::mathematical::pi);
    R2(0,0) = ::cos(alpha);
    R2(0,2) = -::sin(alpha);
    R2(2,0) = ::sin(alpha);
    R2(2,2) = ::cos(alpha);
    R2(1,1) = 1.0;

    scalar A = (1. - ::pow(::tan(alpha),2.))/(1 + ::pow(::tan(alpha),2.));
    scalar B = ::sqrt(::cos(alpha*2.));
    Lambda1(0,0) = A;
    Lambda1(1,1) = B;
    Lambda1(2,2) = 1.0;

    Gamma = Lambda2*R1.T()*Lambda1*R2;

    // Info << endl;
    // Info << "alpha: " << alpha*180./constant::mathematical::pi << endl;
    // Info << "beta: " << beta*180./constant::mathematical::pi << endl << endl;
    
    // Info << endl;
    // Info << "Lambda1: " << Lambda1 << endl;
    // Info << "Lambda2: " << Lambda2 << endl;
    // Info << "R1: " << R1 << endl;
    // Info << "R2: " << R2 << endl;
    // Info << "Gamma: " << Gamma << endl << endl;
}