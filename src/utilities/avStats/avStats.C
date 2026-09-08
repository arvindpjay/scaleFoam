/*  Report the wall area-to-volume ratio a_v = A_face / V_cell for every face of
    a named patch.  The calcite rate law converts a surface rate to a volumetric
    source with a SINGLE GLOBAL a_v, so the spread reported here is the spread of
    the error that constant carries.                                            */
#include "fvCFD.H"
#include "OFstream.H"

int main(int argc, char *argv[])
{
    argList::addArgument("patch");
    #include "addRegionOption.H"
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createNamedMesh.H"

    const word patchName(args.get<word>(1));
    const label patchI = mesh.boundaryMesh().findPatchID(patchName);
    if (patchI < 0) FatalError << "no patch " << patchName << exit(FatalError);

    const polyPatch& pp = mesh.boundaryMesh()[patchI];
    const scalarField magSf(mag(pp.faceAreas()));
    const labelUList& fc = pp.faceCells();
    const scalarField& V = mesh.V();

    scalarField av(pp.size());
    scalarField dy(pp.size());
    forAll(fc, i)
    {
        av[i] = magSf[i] / V[fc[i]];
        dy[i] = 1.0 / av[i];
    }

    // area-weighted statistics: what the deposit integral actually sees
    const scalar A = gSum(magSf);
    const scalar avBar = gSum(magSf*av) / A;
    const scalar dyBar = gSum(magSf*dy) / A;

    scalarField s(dy);
    sort(s);
    auto q = [&](scalar f){ return s[min(s.size()-1, label(f*s.size()))]; };

    Info<< nl << "patch " << patchName << ": " << pp.size() << " faces, area "
        << A*1e6 << " mm2" << nl
        << "  wall-cell height dy1 = 1/a_v  [um]" << nl
        << "    min    " << gMin(dy)*1e6 << nl
        << "    p05    " << q(0.05)*1e6 << nl
        << "    median " << q(0.50)*1e6 << nl
        << "    p95    " << q(0.95)*1e6 << nl
        << "    max    " << gMax(dy)*1e6 << nl
        << "    area-weighted mean " << dyBar*1e6 << nl
        << "  a_v [1/m]  area-weighted mean " << avBar
        << "   min " << gMin(av) << "   max " << gMax(av) << nl;

    // If a single global a_v = avBar is used, the local rate is wrong by
    // av_local/avBar.  Report that distribution directly.
    scalarField err(av/avBar);
    sort(err);
    auto qe = [&](scalar f){ return err[min(err.size()-1, label(f*err.size()))]; };
    Info<< "  local rate error factor if a single a_v = "
        << avBar << " is used:" << nl
        << "    min " << gMin(err) << "  p05 " << qe(0.05)
        << "  median " << qe(0.50) << "  p95 " << qe(0.95)
        << "  max " << gMax(err) << nl;

    // area fraction outside +/-10 % and +/-25 %
    scalar a10 = 0, a25 = 0;
    forAll(fc, i)
    {
        const scalar e = av[i]/avBar;
        if (e < 0.90 || e > 1.10) a10 += magSf[i];
        if (e < 0.75 || e > 1.25) a25 += magSf[i];
    }
    Info<< "    area fraction beyond 10 % : " << 100*a10/A << " %" << nl
        << "    area fraction beyond 25 % : " << 100*a25/A << " %" << nl << endl;

    Info<< "End" << nl << endl;
    return 0;
}
