//- Check if number "userCACorr" is inside phase interval
                        
scalar ordUserCACorr = std::fmod(userCACorr, engineCycles.cycleDuration());
if(ordUserCACorr < EVO)
{
    ordUserCACorr += engineCycles.cycleDuration();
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
