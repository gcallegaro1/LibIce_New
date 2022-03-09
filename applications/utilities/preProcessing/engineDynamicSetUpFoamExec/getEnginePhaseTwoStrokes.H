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
Info<< "    IVC: " << IVC << nl << endl;

Info<< "    EVO2: " << EVO2 << endl;
Info<< "    IVO2: " << IVO2 << endl;
Info<< "    EVC2: " << EVC2 << endl;
Info<< "    IVC2: " << IVC2 << endl;

Info<< nl << "    Current phase angle: " << fTime << endl;
Info<< "--------------------------------" << nl << endl;;

#include "orderEnginePhases.H"
#include "orderEnginePhasesTwoStrokes.H"

if(ordFTime < ordIVC)
{
    if(ordFTime >= ordIVO)
    {
        if(ordFTime >= ordEVC)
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
    else if(ordFTime >= ordEVC)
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
    if(ordFTime >= ordEVO2 && ordFTime < ordIVC2)
    {
        if(ordFTime >= ordIVO2)
        {
            if(ordFTime >= ordEVC2)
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
        else if(ordFTime >= ordEVC2)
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
}

