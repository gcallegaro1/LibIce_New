OFstream homogOut(path+"/homogIndex"+extension);

#ifdef _withSpray
    OFstream mixingSummary(path+"/mixingSummary"+extension);
    OFstream airMassEntrainedOut(path+"/airMassEntrained"+extension);
    OFstream kUEnergyOut(path+"/kUEnergy"+extension);
    OFstream massInEquivValuesOut(path+"/massInEquivValues"+extension);
    OFstream tempInEquivValuesOut(path+"/tempInEquivValues"+extension);
    OFstream massFracInEquivValuesOut(path+"/massFracInEquivValues"+extension);
    OFstream injRateOut(path+"/injRate"+extension);
#endif
