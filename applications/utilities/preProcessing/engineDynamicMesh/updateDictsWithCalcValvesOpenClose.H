//- Update engineControlDict dictionary

Info << tab << "Update fullCycleInfo file with EVO, IVO, EVC and IVC " << endl;

wordList valvesPhaseNames(4);
scalarList valvesPhaseVal(4);

valvesPhaseNames[0] = "EVO";
valvesPhaseVal[0] = EVO;

valvesPhaseNames[1] = "IVO";
valvesPhaseVal[1] = IVO;

valvesPhaseNames[2] = "EVC";
valvesPhaseVal[2] = EVC;

valvesPhaseNames[3] = "IVC";
valvesPhaseVal[3] = IVC;

forAll(valvesPhaseNames, phaseI)
{
    //- Set the valve phaseI
    fileName phaseIString = valvesPhaseNames[phaseI];
    word phaseIVal = Foam::name(valvesPhaseVal[phaseI]);
    fileName phaseIValString = phaseIVal;

    setEntryToDict
    (
        FCInfoFileName,
        phaseIString,
        phaseIValString
    );
}
