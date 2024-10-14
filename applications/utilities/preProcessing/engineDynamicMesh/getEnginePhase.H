exPhase = false;
inPhase = false;
overPhase = false;
compPhase = false;
noOverPhase = false;

scalar fTime = std::fmod(iTime, engineCycles.cycleDuration());

Info<< "--------------------------------" << endl;
Info<< tab << "Current phase angle: " << fTime << " [CAD]" << nl << endl;

#include "orderEnginePhases.H"

scalar tol = 0.001;

if(ordFTime < ordIVC)
{
    if(ordFTime > (ordIVO-tol))
    {
        if(ordFTime > (ordEVC-tol))
        {
            inPhase = true;
            Info << tab << "INTAKE phase" << endl;
            currentPhase = INTAKE;
        }
        else
        {
            overPhase = true;
            Info << tab << "OVERLAP phase" << endl;
            currentPhase = OVERLAP;
        }
    }
    else if(ordFTime > (ordEVC-tol))
    {
        noOverPhase = true;
        Info << tab << "Both valve closed, NO OVERLAP phase" << endl;

        currentPhase = NO_OVERLAP;
    }
    else
    {
        exPhase = true;
        Info << tab << "EXHAUST phase" << endl;
        currentPhase = EXHAUST;
    }
}
else
{
    compPhase = true;
    Info << tab << "COMPRESSION phase" << endl;
    currentPhase = COMPRESSION;
}

