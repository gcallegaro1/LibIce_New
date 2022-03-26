//- Check if number "userCACorr" is inside phase interval
                        
scalar ordUserCACorr = std::fmod(userCACorr, 720.0);
if(ordUserCACorr < EVO)
{
    ordUserCACorr += 720;
}

if
(
    (ordUserCACorr >= minCALimitCurrPhase)
    &&
    (ordUserCACorr < maxCALimitCurrPhase)                            
)
{
    inPhaseInterval = true;
}

if(twoStrokesEngine && (!inPhaseInterval))
{
    if
    (
        (ordUserCACorr >= minCALimitCurrPhase2)
        &&
        (ordUserCACorr < maxCALimitCurrPhase2)                            
    )
    {
        inPhaseInterval = true;
    }
}
