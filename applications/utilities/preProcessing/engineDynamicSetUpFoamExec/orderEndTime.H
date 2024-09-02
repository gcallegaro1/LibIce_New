scalar ordFEndTime = std::fmod(endTime, 720.0);

if(ordFEndTime < ordFTime)
{
    ordFEndTime += 720;
}

