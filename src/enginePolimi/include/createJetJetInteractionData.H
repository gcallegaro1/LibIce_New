Switch computeJetJetInteraction(false);

if(runTime.controlDict().found("computeJetJetInteraction"))
{
    computeJetJetInteraction = Switch(runTime.controlDict().lookup("computeJetJetInteraction"));
}
