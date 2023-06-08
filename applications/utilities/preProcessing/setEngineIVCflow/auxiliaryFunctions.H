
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

// Computing the tumble ratio:
scalar computeTumbRatio(const fvMesh& mesh, const vector xTtum, const vector yTtum, const vector tumbleCenter, const vector zTtum, const scalar pistonRadius, const scalar creviceMaxZ, const vectorField& Utum, const scalar rpm, const Switch computeTumbleOnPlane)
{
    scalar tumbRat = 0.0;
    scalar integralNumerator = 0.0;
    scalar integralDenominator = 0.0;
    if (computeTumbleOnPlane)
    {
        forAll(mesh.C(), celli)
        {
            vector cCelli = mesh.C()[celli];
            vector c = cCelli - tumbleCenter;
            scalar rCelli = ::pow(sqr(c & xTtum) + sqr(c & yTtum), 0.5);
            scalar dimCelli = ::pow(mesh.V()[celli], 1.0/3.0);
            if (!((rCelli >= pistonRadius) && (cCelli.z() <= creviceMaxZ)) && ((c & zTtum) <= dimCelli))
            {
                integralNumerator += (+(c & xTtum)*(Utum[celli] & yTtum) - 
                (c & yTtum)*(Utum[celli] & xTtum)) * mesh.V()[celli];
                integralDenominator += sqr(rCelli) * mesh.V()[celli];
            }
        }
    }
    else
    {
        forAll(mesh.C(), celli)
        {
            vector cCelli = mesh.C()[celli];
            vector c = cCelli - tumbleCenter;
            scalar rCelli = ::pow(sqr(c & xTtum) + sqr(c & yTtum), 0.5);
            scalar dimCelli = ::pow(mesh.V()[celli], 1.0/3.0);
            if (!((rCelli >= pistonRadius) && (cCelli.z() <= creviceMaxZ)))
            {
                integralNumerator += (+(c & xTtum)*(Utum[celli] & yTtum) - 
                (c & yTtum)*(Utum[celli] & xTtum)) * mesh.V()[celli];
                integralDenominator += sqr(rCelli) * mesh.V()[celli];
            }
        }
    }
    
    tumbRat = integralNumerator / (integralDenominator * (rpm/60.0*2.0*constant::mathematical::pi) + SMALL);
    return tumbRat;
}

// Shape function for turmble initialization - profile along tumble axis:
scalar tumbAxialShapeFunc(const scalar Z, const scalar z, const scalar alpha)
{
    scalar gamma=1.0/(1.0 - alpha);
    scalar y = 0.0;
    if (z < Z)
    {
        y = 1.0 - ::pow(::mag(z/Z), gamma);
    }
    
    return y;
}

// Bessell shape function:
scalar radialShapeFunc(const scalar R, const scalar r, const scalar beta)
{
    //Find maximum in range x=[0,1] to normalize
    // Derivative: dj1 = 0.5*(j0 - j2)
    scalar x0 = 0.0;
    scalar x1 = 1.0;
    scalar d0 = 0.5*(Foam::j0(x0*beta) - Foam::jn(2, x0*beta));
    scalar d1 = 0.5*(Foam::j0(x1*beta) - Foam::jn(2, x1*beta));
    
    scalar xMax = 0.0;
    if ((d0*d1) >= 0.0)  //Maximum is at position r/R = 1.0
    {
        xMax = 1.0;
    }
    else    //Maximum is in the range [0,1]
    {
        scalar xNew = 0.0;
        scalar dNew = 1e10;
        while (::mag(dNew) > 1e-5)
        {
            xNew = (x0 + x1)/2.0;
            dNew = 0.5*(Foam::j0(xNew*beta) - Foam::jn(2, xNew*beta));
            
            if (dNew == 0.0)
            {
                break;
            }
            else if (d0*dNew > 0)
            {
                x0 = xNew;
                d0 = dNew;
            }
            else if (d1*dNew > 0)
            {
                x1 = xNew;
                d1 = dNew;
            }
        }
        
        xMax = xNew;
    }
    
    // Compute value from bessel functions, normalized to maximum:
    scalar x = r/R;
    scalar y = max(Foam::j1(beta*x)/Foam::j1(beta*xMax), 0.0);
    return y;
}

// Compute tangential direction of point in tumble vortex:
vector computeTumbleTanDir(const vector c, const vector xTtum, const vector yTtum, const vector zTtum, const scalar D, const scalar H)
{
    scalar xTanDir = 0.0;
    scalar yTanDir = 0.0;
    if (!((::mag(c & xTtum) == 0.0) && (::mag(c & yTtum) == 0.0)))
    {
        scalar abRat = (H/D);
        scalar a = 0.0;
        scalar b = 0.0;
        scalar theta = 0.0;
        if ((c & xTtum) == 0.0)
        {
            b = ::mag(c & yTtum);
            theta = ::asin((c & yTtum)/b);
            a = b*abRat;
        }
        else if ((c & yTtum) == 0.0)
        {
            a = ::mag(c & xTtum);
            theta = ::acos((c & xTtum)/a);
            b = a/abRat;
        }
        else
        {
            theta = ::atan((c & yTtum)/(c & xTtum)/abRat);
            if ((c & xTtum) < 0.0)
            {
                theta += constant::mathematical::pi;
            }
            
            if (theta < 0.0)
            {
                theta += 2.0*constant::mathematical::pi;
            }
            
            if (theta > 2.0*constant::mathematical::pi)
            {
                theta -= 2.0*constant::mathematical::pi;
            }
            
            a = (c & xTtum)/::cos(theta);
            b = (c & xTtum)/::sin(theta);
        }
        
        xTanDir = (-::sin(theta)) * (H/D);     //Sbagliato, da correggere
        yTanDir = ::cos(theta);     //Sbagliato, da correggere
        
        scalar magnitudeTanDir = ::sqrt(sqr(xTanDir) + sqr(yTanDir));
        
        xTanDir/= magnitudeTanDir;
        yTanDir/= magnitudeTanDir;
    }
    
    vector tanDir(xTanDir, yTanDir, 0.0);
    return tanDir;
}
