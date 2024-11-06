OFstream homogOut(path+"/homogIndex"+extension);

#ifdef _withSpray
    OFstream mixingSummary(path+"/mixingSummary"+extension);
    OFstream airMassEntrainedOut(path+"/airMassEntrained"+extension);
    OFstream kUEnergyOut(path+"/kUEnergy"+extension);
    OFstream massInEquivValuesOut(path+"/massInEquivValues"+extension);
    OFstream tempInEquivValuesOut(path+"/tempInEquivValues"+extension);
    OFstream massFracInEquivValuesOut(path+"/massFracInEquivValues"+extension);
    OFstream fuelMassInEquivValuesOut(path+"/fuelMassInEquivValues"+extension);
    OFstream injRateOut(path+"/injRate"+extension);
#endif

#ifdef _withSpray
#ifdef _tracers
List<OFstream*> mixingSummaryNozzle(Ztracers.size());
forAll(mixingSummaryNozzle, kk)
{
    mixingSummaryNozzle[kk] = new OFstream(path+"/mixingSummaryNozzle"+Foam::name(kk)+extension);
}
#endif
#endif
