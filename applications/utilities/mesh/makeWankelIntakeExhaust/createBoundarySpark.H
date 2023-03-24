OFstream wankelSpFile(path/"constant"/"sparkBoundary");


for(label ns = 0; ns < nSparks; ns++)
{
    npOffset += 16;

    wankelSpFile << token::TAB << "sparkInterface" + Foam::name(ns) << endl;
    wankelSpFile << token::TAB << "{" << endl;
    wankelSpFile << token::TAB << token::TAB << "type wall;" << endl;
    wankelSpFile << token::TAB << token::TAB << "faces" << endl;
    wankelSpFile << token::TAB << token::TAB << "(" << endl;

    forAll(blocks, blocki)
    {
        wankelSpFile << token::TAB << token::TAB << token::TAB << "(";
        for(label i = 4; i < 8; i++)
        {
            wankelSpFile << blocks[blocki][i] + npOffset << token::SPACE;
        }
        wankelSpFile << ")" << endl;

    }


    wankelSpFile << token::TAB << token::TAB << ");" << endl;

    wankelSpFile << token::TAB << "}" << endl;

    //

    wankelSpFile << token::TAB << "sparkWall" + Foam::name(ns)  << endl;
    wankelSpFile << token::TAB << "{" << endl;
    wankelSpFile << token::TAB << token::TAB << "type wall;" << endl;
    wankelSpFile << token::TAB << token::TAB << "faces" << endl;
    wankelSpFile << token::TAB << token::TAB << "(" << endl;

    forAll(blocks, blocki)
    {
        wankelSpFile << token::TAB << token::TAB << token::TAB << "(";
        for(label i = 0; i < 4; i++)
        {
            wankelSpFile << blocks[blocki][i] + npOffset << token::SPACE;
        }
        wankelSpFile << ")" << endl;

    }


    wankelSpFile << token::TAB << token::TAB << ");" << endl;

    wankelSpFile << token::TAB << "}" << endl;

    //

    wankelSpFile << token::TAB << "sparkSideWalls" + Foam::name(ns)  << endl;
    wankelSpFile << token::TAB << "{" << endl;
    wankelSpFile << token::TAB << token::TAB << "type wall;" << endl;
    wankelSpFile << token::TAB << token::TAB << "faces" << endl;
    wankelSpFile << token::TAB << token::TAB << "(" << endl;

    //for(label blocki = 0; blocki < 4; blocki++)
    {

        wankelSpFile << token::TAB << token::TAB << token::TAB << "(";
        wankelSpFile << 0 + npOffset << token::SPACE;
        wankelSpFile << 1 + npOffset << token::SPACE;
        wankelSpFile << 9 + npOffset << token::SPACE;
        wankelSpFile << 8 + npOffset << token::SPACE;
        wankelSpFile << ")" << endl;

        wankelSpFile << token::TAB << token::TAB << token::TAB << "(";
        wankelSpFile << 1 + npOffset << token::SPACE;
        wankelSpFile << 7 + npOffset << token::SPACE;
        wankelSpFile << 15 + npOffset << token::SPACE;
        wankelSpFile << 9 + npOffset << token::SPACE;
        wankelSpFile << ")" << endl;

        wankelSpFile << token::TAB << token::TAB << token::TAB << "(";
        wankelSpFile << 6 + npOffset << token::SPACE;
        wankelSpFile << 7 + npOffset << token::SPACE;
        wankelSpFile << 15 + npOffset << token::SPACE;
        wankelSpFile << 14 + npOffset << token::SPACE;
        wankelSpFile << ")" << endl;

        wankelSpFile << token::TAB << token::TAB << token::TAB << "(";
        wankelSpFile << 0 + npOffset << token::SPACE;
        wankelSpFile << 6 + npOffset << token::SPACE;
        wankelSpFile << 14 + npOffset << token::SPACE;
        wankelSpFile << 8 + npOffset << token::SPACE;
        wankelSpFile << ")" << endl;
    }


    wankelSpFile << token::TAB << token::TAB << ");" << endl;

    wankelSpFile << token::TAB << "}" << endl;
}