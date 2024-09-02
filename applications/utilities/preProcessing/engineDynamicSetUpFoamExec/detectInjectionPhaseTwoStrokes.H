injPhase = false;

scalar fTime = std::fmod(iTime, 720.0);

Info<< "--------------------------------" << endl;
Info<< "    SOI: " << SOI << endl;
Info<< "    EOI: " << EOI << nl << endl;

Info<< "    SOI2: " << SOI2 << endl;
Info<< "    EOI2: " << EOI2 << endl;

Info<< nl << "    Current phase angle: " << fTime << endl;
Info<< "--------------------------------" << nl << endl;

#include "orderInjectionStartEnd.H"
#include "orderInjectionStartEndTwoStrokes.H"

scalar tol = 0.001;

if(ordFTime > (ordSOI-tol))
{
    if(ordFTime > (ordEOI-tol))
    {
        if(ordFTime > (ordSOI2-tol))
        {
            if(ordFTime > (ordEOI2-tol))
            {
                injPhase = false;
                Info << "    After 2nd cycle injection (no injection active)" << endl;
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
            Info << "    After 1st cycle and before 2nd cycle injections (no injection active)" << endl;
            currPhaseNameWithInjection = word(enginePhaseName[currentPhase]);
        }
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
