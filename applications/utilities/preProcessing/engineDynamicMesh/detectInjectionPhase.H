injPhase = false;

scalar fTime = std::fmod(iTime, engineCycles.cycleDuration());

//Info<< "--------------------------------" << endl;
//Info<< "    SOI: " << SOI << endl;
//Info<< "    EOI: " << EOI << endl;

//Info<< nl << "    Current phase angle: " << fTime << endl;
Info<< "--------------------------------" << nl << endl;

#include "orderInjectionStartEnd.H"

scalar tol = 0.001;

if(ordFTime > (ordSOI-tol))
{
    if(ordFTime > (ordEOI-tol))
    {
        injPhase = false;
        Info << tab << "AFTER INJECTION (no injection active)" << endl;
        currPhaseNameWithInjection = word(enginePhaseName[currentPhase]);
    }
    else
    {
        injPhase = true;
        Info << tab << "INJECTION phase" << endl;
        currPhaseNameWithInjection = word(enginePhaseName[currentPhase])+"Injection";
    }
}
else
{
    injPhase = false;
    Info << tab << "BEFORE INJECTION (no injection active)" << endl;
    currPhaseNameWithInjection = word(enginePhaseName[currentPhase]);
}
