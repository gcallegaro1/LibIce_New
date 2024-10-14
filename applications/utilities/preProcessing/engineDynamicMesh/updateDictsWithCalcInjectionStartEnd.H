//- Update engineControlDict dictionary

Info << tab << "Update fullCycleInfo file with SOI and EOI " << endl;

wordList injectorPhaseNames(2);
scalarList injectorPhaseVal(2);

injectorPhaseNames[0] = "SOI";
injectorPhaseVal[0] = SOI;

injectorPhaseNames[1] = "EOI";
injectorPhaseVal[1] = EOI;

forAll(injectorPhaseNames, phaseI)
{
    //- Set the valve phaseI
    fileName phaseIString = injectorPhaseNames[phaseI];
    word phaseIVal = Foam::name(injectorPhaseVal[phaseI]);
    fileName phaseIValString = phaseIVal;

    setEntryToDict
    (
        FCInfoFileName,
        phaseIString,
        phaseIValString
    );
}
