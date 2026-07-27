// ==========================================================================
// T-01: Kinetic Precipitation Unit Test — PhreeqcRM KINETICS
// ==========================================================================
//
// Purpose: Verify that PhreeqcRM KINETICS block produces correct
//          calcite precipitation rates using the Plummer et al. (1978)
//          rate law in phreeqc.dat.
//
// Tests:
//   1. Precipitation rate > 0 when SI > 0 (supersaturated)
//   2. Rate increases with temperature (retrograde solubility)
//   3. Calcite mineral moles grow after kinetic steps
//   4. Mass balance: Ca removed = calcite precipitated
//
// Rate law (phreeqc.dat RATES Calcite, Plummer et al. 1978):
//   rate = area * (k1*ACT("H+") + k2*ACT("CO2") + k3*ACT("H2O"))
//                * (1 - 10^(2/3*SI))
//   k1 = 10^(0.198 - 444/TK)
//   k2 = 10^(2.84 - 2177/TK)
//   k3 = 10^(-5.86 - 317/TK)   if TC <= 25
//      = 10^(-1.1 - 1737/TK)   if TC > 25
//
// Build: make  (see Makefile)
// ==========================================================================

#include <iostream>
#include <iomanip>
#include <vector>
#include <string>
#include <cmath>
#include <fstream>
#include "PhreeqcRM.h"

int main()
{
    try
    {
        // ---- Configuration ----
        const int nxyz = 4;       // One cell per temperature
        const int nthreads = 1;
        const double temps[] = {25.0, 50.0, 70.0, 90.0};
        const double dt_sec = 600.0;  // 10-minute kinetic timestep
        const int nsteps = 5;         // Run 5 timesteps

        std::cout << "=== T-01: Kinetic Precipitation Unit Test ===" << std::endl;
        std::cout << "    PhreeqcRM KINETICS, Plummer et al. (1978)" << std::endl;
        std::cout << "    dt = " << dt_sec << " s, " << nsteps << " timesteps" << std::endl;
        std::cout << std::endl;

        // ---- Create PhreeqcRM instance ----
        PhreeqcRM phreeqc_rm(nxyz, nthreads);

        phreeqc_rm.SetErrorHandlerMode(1);
        phreeqc_rm.SetComponentH2O(false);

        // Set units: mol/L for solutions
        phreeqc_rm.SetUnitsSolution(2);     // mol/L
        phreeqc_rm.SetUnitsKinetics(1);     // mol/L water

        // Cell properties
        std::vector<double> rv(nxyz, 1.0);
        std::vector<double> por(nxyz, 1.0);
        std::vector<double> sat(nxyz, 1.0);
        phreeqc_rm.SetRepresentativeVolume(rv);
        phreeqc_rm.SetPorosity(por);
        phreeqc_rm.SetSaturationUser(sat);

        // ---- Load database ----
        std::string db_path = "../../../chemistry/phreeqc.dat";
        phreeqc_rm.LoadDatabase(db_path);
        std::cout << "Database loaded: " << db_path << std::endl;

        // ---- Define KINETICS + SELECTED_OUTPUT ----
        // PARM(1) = 2e4 cm^2/mol, PARM(2) = 0.6 (exponent)
        // m0 = 0.01 mol seed (enough area for measurable rate)
        // area = 2e4 * 0.01 = 200 cm^2 initially
        std::string kinetics_input =
            "KINETICS 1\n"
            "    Calcite\n"
            "        -tol    1e-8\n"
            "        -m0     0.01\n"
            "        -m      0.01\n"
            "        -parms  2e4  0.6\n"
            "SELECTED_OUTPUT 1\n"
            "    -reset              false\n"
            "    -si                 Calcite\n"
            "    -totals             Ca C(4)\n"
            "    -kinetic_reactants  Calcite\n"
            "USER_PUNCH 1\n"
            "    -headings  Omega  pH_out  KIN_Calcite\n"
            "    10  PUNCH 10^(SI(\"Calcite\"))\n"
            "    20  PUNCH -LA(\"H+\")\n"
            "    30  PUNCH KIN(\"Calcite\")\n"
            "END\n";

        phreeqc_rm.RunString(true, true, false, kinetics_input.c_str());
        std::cout << "KINETICS + SELECTED_OUTPUT defined" << std::endl;

        // ---- Define solutions at different temperatures ----
        std::string sol_input;
        for (int i = 0; i < nxyz; i++)
        {
            sol_input +=
                "SOLUTION " + std::to_string(i + 1) + "\n"
                "    units   mmol/kgw\n"
                "    temp    " + std::to_string(temps[i]) + "\n"
                "    pH      8.0\n"
                "    Ca      3.5\n"
                "    C(4)    5.88\n"
                "    Na      0.0  charge\n"
                "    Cl      7.0\n";
        }
        sol_input += "END\n";

        phreeqc_rm.RunString(false, true, false, sol_input.c_str());
        std::cout << "Solutions defined at T = 25, 50, 70, 90 degC" << std::endl;

        // ---- Map to module cells ----
        std::vector<int> ic1(nxyz * 7, -1);
        for (int i = 0; i < nxyz; i++)
        {
            ic1[0 * nxyz + i] = i + 1;    // SOLUTION (i+1)
            ic1[6 * nxyz + i] = 1;         // KINETICS 1
        }
        phreeqc_rm.InitialPhreeqc2Module(ic1);
        std::cout << "Cells mapped: SOLUTION 1-4, KINETICS 1" << std::endl;

        // ---- Find components ----
        int ncomps = phreeqc_rm.FindComponents();
        std::cout << "Components: " << ncomps << std::endl;

        const std::vector<std::string>& comps = phreeqc_rm.GetComponents();
        for (int k = 0; k < ncomps; k++)
        {
            std::cout << "  [" << k << "] " << comps[k] << std::endl;
        }

        // ---- Enable selected output ----
        phreeqc_rm.SetSelectedOutputOn(true);

        // ---- Get initial concentrations ----
        std::vector<double> c(ncomps * nxyz);
        phreeqc_rm.GetConcentrations(c);

        // Find Ca component index
        int ca_idx = -1;
        for (int k = 0; k < ncomps; k++)
        {
            if (comps[k] == "Ca") ca_idx = k;
        }
        if (ca_idx < 0)
        {
            std::cerr << "ERROR: Ca component not found" << std::endl;
            return 1;
        }

        // Store initial Ca (mol/L)
        std::vector<double> Ca_initial(nxyz);
        for (int i = 0; i < nxyz; i++)
        {
            Ca_initial[i] = c[ca_idx * nxyz + i];
        }

        // ---- Print selected output headings for debug ----
        phreeqc_rm.SetConcentrations(c);
        phreeqc_rm.SetTime(0.0);
        phreeqc_rm.SetTimeStep(0.0);
        phreeqc_rm.RunCells();
        phreeqc_rm.GetConcentrations(c);

        phreeqc_rm.SetCurrentSelectedOutputUserNumber(1);
        int ncol = phreeqc_rm.GetSelectedOutputColumnCount();
        int nrow = phreeqc_rm.GetSelectedOutputRowCount();

        std::cout << "\nSelected output: " << nrow << " rows x " << ncol << " cols" << std::endl;
        std::cout << "Column headings:" << std::endl;
        for (int j = 0; j < ncol; j++)
        {
            std::string h;
            phreeqc_rm.GetSelectedOutputHeading(j, h);
            std::cout << "  [" << j << "] " << h << std::endl;
        }
        std::cout << std::endl;

        // ---- Identify column indices ----
        int colSI = -1, colCa = -1, colC4 = -1;
        int colOmega = -1, colpH = -1;
        int colCalcite = -1, colDCalcite = -1, colKIN = -1;

        for (int j = 0; j < ncol; j++)
        {
            std::string h;
            phreeqc_rm.GetSelectedOutputHeading(j, h);
            if (h == "si_Calcite") colSI = j;
            else if (h == "Ca(mol/kgw)") colCa = j;
            else if (h == "C(4)(mol/kgw)") colC4 = j;
            else if (h == "Omega") colOmega = j;
            else if (h == "pH_out") colpH = j;
            else if (h == "Calcite") colCalcite = j;
            else if (h == "d_Calcite") colDCalcite = j;
            else if (h == "KIN_Calcite") colKIN = j;
        }

        std::cout << "Column mapping: SI=" << colSI << " Ca=" << colCa
                  << " Calcite=" << colCalcite << " d_Calcite=" << colDCalcite
                  << " KIN=" << colKIN << std::endl;

        // Use whichever column reports calcite moles
        int colM = (colCalcite >= 0) ? colCalcite : colKIN;
        if (colM < 0)
        {
            std::cerr << "ERROR: Cannot find calcite moles column" << std::endl;
            return 1;
        }

        // ---- Open results file ----
        std::ofstream fout("t01_results.csv");
        fout << "step,T_C,SI_Calcite,pH,Ca_mmolL,C4_mmolL,Calcite_mol,d_Calcite_mol,Omega"
             << std::endl;

        // ---- Helper to extract and print selected output ----
        auto extractSO = [&](int step) -> std::vector<double>
        {
            phreeqc_rm.SetCurrentSelectedOutputUserNumber(1);
            int nc = phreeqc_rm.GetSelectedOutputColumnCount();
            int nr = phreeqc_rm.GetSelectedOutputRowCount();
            std::vector<double> so(nr * nc);
            phreeqc_rm.GetSelectedOutput(so);

            std::cout << "Step " << step << " (t = " << step * dt_sec << " s):" << std::endl;
            std::cout << "  T(C)    SI_calc    pH      Ca(mmol/L) C4(mmol/L) "
                      << "  Calcite(mol)  d_Calcite    Omega" << std::endl;

            for (int i = 0; i < nr; i++)
            {
                double SI = (colSI >= 0) ? so[colSI * nr + i] : 0;
                double Ca = (colCa >= 0) ? so[colCa * nr + i] * 1000.0 : 0;
                double C4 = (colC4 >= 0) ? so[colC4 * nr + i] * 1000.0 : 0;
                double Om = (colOmega >= 0) ? so[colOmega * nr + i] : 0;
                double pH = (colpH >= 0) ? so[colpH * nr + i] : 0;
                double M  = (colM >= 0) ? so[colM * nr + i] : 0;
                double dM = (colDCalcite >= 0) ? so[colDCalcite * nr + i] : 0;

                std::cout << std::fixed;
                std::cout << "  " << std::setw(5) << std::setprecision(0) << temps[i]
                          << std::setw(10) << std::setprecision(4) << SI
                          << std::setw(9) << std::setprecision(4) << pH
                          << std::setw(11) << std::setprecision(4) << Ca
                          << std::setw(11) << std::setprecision(4) << C4
                          << std::setw(14) << std::scientific << std::setprecision(4) << M
                          << std::setw(14) << std::scientific << std::setprecision(4) << dM
                          << std::setw(10) << std::fixed << std::setprecision(2) << Om
                          << std::endl;

                fout << step << "," << temps[i] << "," << SI << "," << pH
                     << "," << Ca << "," << C4 << "," << M << "," << dM << "," << Om
                     << std::endl;
            }
            std::cout << std::endl;
            return so;
        };

        // ---- Initial state ----
        std::cout << "===========================================================" << std::endl;
        std::vector<double> so_initial = extractSO(0);

        // Store initial calcite moles
        std::vector<double> M_initial(nxyz);
        for (int i = 0; i < nxyz; i++)
        {
            M_initial[i] = (colM >= 0) ? so_initial[colM * nrow + i] : 0;
        }

        // ---- Run kinetic timesteps ----
        std::vector<double> so_final;
        for (int step = 1; step <= nsteps; step++)
        {
            phreeqc_rm.SetConcentrations(c);
            phreeqc_rm.SetTime(step * dt_sec);
            phreeqc_rm.SetTimeStep(dt_sec);
            phreeqc_rm.RunCells();
            phreeqc_rm.GetConcentrations(c);

            so_final = extractSO(step);
        }
        std::cout << "===========================================================" << std::endl;
        fout.close();

        // ---- Acceptance criteria ----
        // Re-read final row count (should be same)
        int nr_final = phreeqc_rm.GetSelectedOutputRowCount();

        std::cout << std::endl;
        std::cout << "=== ACCEPTANCE CRITERIA ===" << std::endl;

        // 1. Precipitation occurs (calcite moles increased from initial)
        bool precip_occurs = true;
        for (int i = 0; i < nxyz; i++)
        {
            double M_final = (colM >= 0) ? so_final[colM * nr_final + i] : 0;
            if (M_final <= M_initial[i])
            {
                precip_occurs = false;
                std::cout << "  FAIL: Cell " << i << " (T=" << temps[i]
                          << "): M_final=" << std::scientific << M_final
                          << " <= M_initial=" << M_initial[i] << std::endl;
            }
        }
        std::cout << "[" << (precip_occurs ? "PASS" : "FAIL")
                  << "] Precipitation occurs in all supersaturated cells" << std::endl;

        // 2. Rate increases with temperature (more calcite accumulated at higher T)
        bool rate_increases = true;
        double prev_M = -1;
        for (int i = 0; i < nxyz; i++)
        {
            double M_final = (colM >= 0) ? so_final[colM * nr_final + i] : 0;
            double dM = M_final - M_initial[i];
            if (i > 0 && dM <= prev_M)
            {
                rate_increases = false;
                std::cout << "  FAIL: dCalcite at T=" << temps[i]
                          << " (" << std::scientific << dM
                          << ") <= at T=" << temps[i-1]
                          << " (" << prev_M << ")" << std::endl;
            }
            prev_M = dM;
        }
        std::cout << "[" << (rate_increases ? "PASS" : "FAIL")
                  << "] Precipitation rate increases with temperature" << std::endl;

        // 3. Ca removed from solution
        bool ca_consumed = true;
        for (int i = 0; i < nxyz; i++)
        {
            double Ca_final = c[ca_idx * nxyz + i];
            if (Ca_final >= Ca_initial[i])
            {
                ca_consumed = false;
                std::cout << "  FAIL: Cell " << i << " Ca_final=" << Ca_final
                          << " >= Ca_initial=" << Ca_initial[i] << std::endl;
            }
        }
        std::cout << "[" << (ca_consumed ? "PASS" : "FAIL")
                  << "] Ca consumed from solution by precipitation" << std::endl;

        // 4. Mass balance: delta_Ca ~ delta_Calcite
        bool mass_balance = true;
        std::cout << std::endl;
        std::cout << "  Mass balance (delta_Ca vs delta_Calcite):" << std::endl;
        for (int i = 0; i < nxyz; i++)
        {
            double Ca_final = c[ca_idx * nxyz + i];
            double dCa = Ca_initial[i] - Ca_final;  // mol/L removed from solution
            double M_final = (colM >= 0) ? so_final[colM * nr_final + i] : 0;
            double dM = M_final - M_initial[i];      // mol precipitated
            double err = (dM > 1e-12) ? std::abs(dCa - dM) / dM : 0;

            std::cout << "  T=" << std::fixed << std::setprecision(0) << temps[i]
                      << "C: dCa=" << std::scientific << std::setprecision(4) << dCa
                      << " mol/L, dCalcite=" << dM << " mol"
                      << ", rel_err=" << std::fixed << std::setprecision(6) << err
                      << std::endl;

            if (dM > 1e-12 && err > 0.05)  // 5% tolerance
            {
                mass_balance = false;
            }
        }
        std::cout << "[" << (mass_balance ? "PASS" : "FAIL")
                  << "] Ca-Calcite mass balance within 5%" << std::endl;

        bool all_pass = precip_occurs && rate_increases && ca_consumed && mass_balance;
        std::cout << std::endl;
        std::cout << "=== OVERALL: " << (all_pass ? "PASS" : "FAIL") << " ===" << std::endl;
        std::cout << "Results written to t01_results.csv" << std::endl;

        return all_pass ? 0 : 1;
    }
    catch (PhreeqcRMStop &e)
    {
        std::cerr << "PhreeqcRM error: " << e.what() << std::endl;
        return 2;
    }
    catch (std::exception &e)
    {
        std::cerr << "Error: " << e.what() << std::endl;
        return 2;
    }
}
