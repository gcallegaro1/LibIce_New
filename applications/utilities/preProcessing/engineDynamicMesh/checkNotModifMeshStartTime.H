// **** Check for the current engine phase if iTime is a NOT modifiable mesh start-time (e.g. IVO, EVO, etc.)

scalar tol = 0.001;

if
(
    (iTime < (minCALimitCurrPhase+tol))
    &&
    (iTime > (minCALimitCurrPhase-tol))
)
{
    notModifiableMeshStartTime = true;
}

if(userImposedCurTimeForDynamicMeshGen)
{
    notModifiableMeshStartTime = true;
}
