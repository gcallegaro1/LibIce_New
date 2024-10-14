scalar ordFEndTime = std::fmod(endTime, engineCycles.cycleDuration());

if(ordFEndTime < ordFTime)
{
    ordFEndTime += engineCycles.cycleDuration();
}

