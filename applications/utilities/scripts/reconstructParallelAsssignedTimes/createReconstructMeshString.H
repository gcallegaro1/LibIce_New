cmd[i] += reconstructMeshUtilityName;
cmd[i] += " -time '";

for (label j = 0; j < procTimes[i].size(); ++j)
{
    cmd[i] += procTimes[i][j];
    if (j < procTimes[i].size() - 1)
        cmd[i] += ", "; 
}
cmd[i] += "' >log.reconstructParMesh_";
cmd[i] += std::to_string(i);