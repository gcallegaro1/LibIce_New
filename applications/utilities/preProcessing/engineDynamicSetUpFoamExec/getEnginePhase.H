exPhase = false;
inPhase = false;
overPhase = false;
compPhase = false;
noOverPhase = false;

scalar fTime = std::fmod(iTime, 720.0);

Info<< "--------------------------------" << endl;
Info<< "    EVO: " << EVO << endl;
Info<< "    IVO: " << IVO << endl;
Info<< "    EVC: " << EVC << endl;
Info<< "    IVC: " << IVC << endl;

Info<< nl << "    Current phase angle: " << fTime << endl;
Info<< "--------------------------------" << nl << endl;

#include "orderEnginePhases.H"

scalar tol = 0.001;

if(ordFTime < ordIVC)
{
    //if(ordFTime >= ordIVO)
    if(ordFTime > (ordIVO-tol))
    {
        //if(ordFTime >= ordEVC)
        if(ordFTime > (ordEVC-tol))
        {
            inPhase = true;
            Info << "    Intake phase" << endl;
            currentPhase = INTAKE;
        }
        else
        {
            overPhase = true;
            Info << "    Overlap phase" << endl;
            currentPhase = OVERLAP;
        }
    }
    //else if(ordFTime >= ordEVC)
    else if(ordFTime > (ordEVC-tol))
    {
        noOverPhase = true;
        Info << "    Both valve closed, without overlap phase" << endl;

        currentPhase = NO_OVERLAP;
    }
    else
    {
        exPhase = true;
        Info << "    Exhaust phase" << endl;
        currentPhase = EXHAUST;
    }
}
else
{
    compPhase = true;
    Info << "    Compression phase" << endl;
    currentPhase = COMPRESSION;
}

/* OLD VERSION
if(fTime >= EVO && fTime < IVC)
{
    if(fTime >= IVO)
    {
        if(fTime >= EVC)
        {
            inPhase = true;
            Info << "Intake phase" << endl;
            currentPhase = INTAKE;
        }
        else
        {
            overPhase = true;
            Info << "Overlap phase" << endl;
            currentPhase = OVERLAP;
        }
    }
    else if(fTime >= EVC)
    {
        noOverPhase = true;
        Info << "Both valve closed, without overlap phase" << endl;

        currentPhase = NO_OVERLAP;
    }
    else
    {
        exPhase = true;
        Info << "Exhaust phase" << endl;
        currentPhase = EXHAUST;
    }
}
else
{
    compPhase = true;
    Info << "Compression phase" << endl;
    currentPhase = COMPRESSION;
}
*/

