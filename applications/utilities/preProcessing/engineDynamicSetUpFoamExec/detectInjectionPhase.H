injPhase = false;

scalar fTime = std::fmod(iTime, 720.0);

Info<< "--------------------------------" << endl;
Info<< "    SOI: " << SOI << endl;
Info<< "    EOI: " << EOI << endl;

Info<< nl << "    Current phase angle: " << fTime << endl;
Info<< "--------------------------------" << nl << endl;

#include "orderInjectionStartEnd.H"

scalar tol = 0.001;

if(ordFTime > (ordSOI-tol))
{
    if(ordFTime > (ordEOI-tol))
    {
        injPhase = false;
        Info << "    After injection (no injection active)" << endl;
        currPhaseNameWithInjection = word(enginePhaseName[currentPhase]);
    }
    else
    {
        injPhase = true;
        Info << "    Injection phase" << endl;
        currPhaseNameWithInjection = word(enginePhaseName[currentPhase])+"Injection";
    }
}
else
{
    injPhase = false;
    Info << "    Before injection (no injection active)" << endl;
    currPhaseNameWithInjection = word(enginePhaseName[currentPhase]);
}
