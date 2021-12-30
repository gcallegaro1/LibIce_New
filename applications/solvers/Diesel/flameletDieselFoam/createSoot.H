  autoPtr<sootModel>  dieselSoot
(
     sootModel::New
     (
         thermo,
         rho,
         U,
         phi,
        turbulence
     )
);

