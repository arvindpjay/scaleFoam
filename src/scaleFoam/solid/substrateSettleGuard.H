/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | scaleFoam: coupled CFD-geochemical fouling solver
   \\    /   O peration     | Built on OpenFOAM (www.openfoam.com)
    \\  /    A nd           |
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Arvind Prakash Jay
-------------------------------------------------------------------------------
License
    This file is part of scaleFoam.

    scaleFoam is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.  scaleFoam is compiled and linked
    against OpenFOAM, which is licensed under the same terms.

    scaleFoam is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with scaleFoam.  If not, see <http://www.gnu.org/licenses/>.

Description
    The refusal a case earns by turning acceleration on while its substrate is
    still warming.

    A block that enters the macro-step part-way through its own thermal
    transient never reaches steady state inside the run, because the macro-step
    advances the deposit clock and leaves the substrate on the flow clock.  The
    check is the drift of the plate-integrated interface heat flux over the
    last check interval: a settled block holds it, a warming one does not.

    Included twice.  At the entry to MACRO_READY, which is where the refusal
    belongs; and at the end of the first equilibration window, for the
    construction in which the run restarts at exactly its own startTime and has
    taken no flow step by the time the first inclusion is reached.

    Spec: the substrate-settle specification section 2.
\*---------------------------------------------------------------------------*/

if
(
    foulingEnabled
 && !settleSubstrate
 && settleHasInterface
 && !settleGuardDone
)
{
    if (settleDriftValid)
    {
        settleGuardDone = true;
        settleGuardPending = false;

        if (settleFluxDrift > settleTolerance)
        {
            FatalErrorInFunction
                << "the substrate is still warming and acceleration is on."
                << nl
                << "    The plate-integrated interface heat flux drifted by "
                << settleFluxDrift*100.0 << " % over the last "
                << settleCheckSteps << " flow steps ("
                << settleFluxLast << " -> " << settleFluxPrev
                << " W/m2), against a tolerance of "
                << settleTolerance*100.0 << " %." << nl
                << "    The fouling macro-step advances the DEPOSIT clock and"
                << " leaves the substrate's thermal transient on the flow"
                << " clock, which barely moves once acceleration has begun, so"
                << " a block that enters acceleration part-way through its"
                << " warm-up never reaches steady state inside the run and"
                << " every flux read from it is a warming block rather than a"
                << " deposit." << nl
                << "    Set foulingAcceleration.settleSubstrate true to settle"
                << " the substrate on the flow clock with the chemistry off"
                << " before acceleration begins, or raise"
                << " foulingAcceleration.startTime so the block is settled by"
                << " the time it is reached." << nl
                << "    foulingAcceleration.settleTolerance is the tolerance"
                << " this guard judges against." << exit(FatalError);
        }

        Info<< "  Substrate settle guard: interface-flux drift "
            << settleFluxDrift << " over the last " << settleCheckSteps
            << " flow steps, below the tolerance " << settleTolerance
            << "; the substrate is settled." << nl << endl;
    }
    else
    {
        // No two samples yet.  This happens when the run restarts at exactly
        // its own startTime, so the entry to MACRO_READY is reached before a
        // single flow step has been taken.  The test is deferred to the end of
        // the first equilibration window, whose own flow steps supply the
        // samples.
        settleGuardPending = true;
    }
}


// ************************************************************************* //
