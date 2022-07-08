autoPtr<gasExchangeSystem> gasExchange
(
    gasExchangeSystem::New
    (
        thermo,
        runTime
    )
);

autoPtr<heatRelease> heatReleaseComb
(
    heatRelease::New
    (
        thermo,
        runTime,
        stoichMixtureFraction
    )
);

