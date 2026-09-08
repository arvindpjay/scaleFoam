// ==========================================================================
// V-01: PHREEQC Database Verification — Calcite SI vs Temperature
// ==========================================================================
//
// Purpose: Verify that phreeqc.dat produces correct SI_calcite for synthetic
//          hard water at 25, 50, 70, 90 °C. This confirms:
//          (1) PhreeqcRM loads phreeqc.dat without errors
//          (2) Retrograde solubility (SI increases with T)
//          (3) Ksp values match the phreeqc.dat analytical expression
//
// Water chemistry (synthetic hard water, per ADR-009):
//   Ca   = 3.5  mmol/L
//   C(4) = 5.88 mmol/L  (as HCO3-)
//   Cl   = 7.0  mmol/L
//   Na   = charge balance
//   pH   = 8.0 at each temperature
//
// phreeqc.dat calcite Ksp analytical expression (line 970, adopted
// 2026-09-02, programme row B-05):
//   log_K = -171.9065 - 0.077993*T_K + 2839.319/T_K + 71.595*log10(T_K)
//   Source: Plummer & Busenberg (1982), Table 15 regression (their eq. 57).
//   Replaces the three-term Ellis (1959) fit previously carried at this
//   line; see the research repository and
//   cases/sensitivity/s09_database_validation/ (dissertation repository)
//   for the residuals of both lines against Plummer and Busenberg's own
//   primary data (their Table 14).
//
// Build: make (see Makefile)
// ==========================================================================

#include <iostream>
#include <iomanip>
#include <vector>
#include <string>
#include <cmath>
#include <fstream>
#include "PhreeqcRM.h"

// Compute log_Ksp(calcite) from phreeqc.dat analytical expression
// -analytic -171.9065 -0.077993 2839.319 71.595
double calcite_logKsp(double T_C)
{
    double T_K = T_C + 273.15;
    return -171.9065 + (-0.077993) * T_K + 2839.319 / T_K
           + 71.595 * std::log10(T_K);
}

int main()
{
    try
    {
        // ---- Configuration ----
        const int nxyz = 4;       // One cell per temperature
        const int nthreads = 1;
        const double temps[] = {25.0, 50.0, 70.0, 90.0};

        std::cout << "=== V-01: PHREEQC Database Verification ===" << std::endl;
        std::cout << "    Calcite SI vs Temperature (phreeqc.dat)" << std::endl;
        std::cout << std::endl;

        // ---- Create PhreeqcRM instance ----
        PhreeqcRM phreeqc_rm(nxyz, nthreads);
        IRM_RESULT status;

        status = phreeqc_rm.SetErrorHandlerMode(1);  // throw on error

        // Set units: mol/L for solutions
        status = phreeqc_rm.SetUnitsSolution(2);  // 2 = mol/L

        // Set cell properties (required by PhreeqcRM)
        std::vector<double> rv(nxyz, 1.0);   // representative volume
        std::vector<double> por(nxyz, 1.0);  // porosity = 1 (open water)
        std::vector<double> sat(nxyz, 1.0);  // saturation = 1
        status = phreeqc_rm.SetRepresentativeVolume(rv);
        status = phreeqc_rm.SetPorosity(por);
        status = phreeqc_rm.SetSaturationUser(sat);

        // ---- Load database ----
        std::string db_path = "../../../chemistry/phreeqc.dat";
        status = phreeqc_rm.LoadDatabase(db_path);
        std::cout << "Database loaded: " << db_path << std::endl;

        // ---- Define selected output on workers AND InitialPhreeqc ----
        // SELECTED_OUTPUT must be defined on workers for GetSelectedOutput to work.
        // USER_PUNCH computes log_Ksp and Omega from activity products.
        std::string so_input =
            "SELECTED_OUTPUT 1\n"
            "    -reset       false\n"
            "    -si          Calcite\n"
            "    -temperature\n"
            "    -pH\n"
            "    -totals      Ca C(4)\n"
            "USER_PUNCH\n"
            "    -headings log_Ksp log_IAP Omega\n"
            "    10 SI_calc = SI(\"Calcite\")\n"
            "    20 log_IAP = LA(\"Ca+2\") + LA(\"CO3-2\")\n"
            "    30 log_Ksp = log_IAP - SI_calc\n"
            "    40 Omega = 10^SI_calc\n"
            "    50 PUNCH log_Ksp, log_IAP, Omega\n"
            "END\n";

        // Run on workers (1st arg) AND InitialPhreeqc (2nd arg)
        status = phreeqc_rm.RunString(true, true, false, so_input.c_str());
        std::cout << "SELECTED_OUTPUT defined on workers and InitialPhreeqc" << std::endl;

        // ---- Define solutions on InitialPhreeqc only ----
        std::string sol_input =
            "SOLUTION 1  Synthetic hard water at 25C\n"
            "    units   mmol/kgw\n"
            "    temp    25.0\n"
            "    pH      8.0\n"
            "    Ca      3.5\n"
            "    C(4)    5.88\n"
            "    Na      0.0  charge\n"
            "    Cl      7.0\n"
            "SOLUTION 2  Synthetic hard water at 50C\n"
            "    units   mmol/kgw\n"
            "    temp    50.0\n"
            "    pH      8.0\n"
            "    Ca      3.5\n"
            "    C(4)    5.88\n"
            "    Na      0.0  charge\n"
            "    Cl      7.0\n"
            "SOLUTION 3  Synthetic hard water at 70C\n"
            "    units   mmol/kgw\n"
            "    temp    70.0\n"
            "    pH      8.0\n"
            "    Ca      3.5\n"
            "    C(4)    5.88\n"
            "    Na      0.0  charge\n"
            "    Cl      7.0\n"
            "SOLUTION 4  Synthetic hard water at 90C\n"
            "    units   mmol/kgw\n"
            "    temp    90.0\n"
            "    pH      8.0\n"
            "    Ca      3.5\n"
            "    C(4)    5.88\n"
            "    Na      0.0  charge\n"
            "    Cl      7.0\n"
            "END\n";

        // Run on InitialPhreeqc only (2nd arg = true)
        status = phreeqc_rm.RunString(false, true, false, sol_input.c_str());
        std::cout << "Solutions defined on InitialPhreeqc instance" << std::endl;

        // ---- Map initial solutions to module cells ----
        // ic1 is 7*nxyz: solutions, pp, exchange, surface, gas, ss, kinetics
        std::vector<int> ic1(nxyz * 7, -1);
        for (int i = 0; i < nxyz; i++)
        {
            ic1[i] = i + 1;  // cell i -> SOLUTION (i+1)
        }
        status = phreeqc_rm.InitialPhreeqc2Module(ic1);
        std::cout << "Solutions mapped to module cells" << std::endl;

        // ---- Find components ----
        int ncomps = phreeqc_rm.FindComponents();
        std::cout << "Components found: " << ncomps << std::endl;

        // ---- Enable selected output and run ----
        status = phreeqc_rm.SetSelectedOutputOn(true);
        status = phreeqc_rm.SetTime(0.0);
        status = phreeqc_rm.SetTimeStep(0.0);
        status = phreeqc_rm.RunCells();
        std::cout << "RunCells completed" << std::endl;
        std::cout << std::endl;

        // ---- Extract selected output ----
        int nso = phreeqc_rm.GetSelectedOutputCount();
        if (nso < 1)
        {
            std::cerr << "ERROR: No selected output available" << std::endl;
            return 1;
        }

        // Set to first selected output (user number 1)
        status = phreeqc_rm.SetCurrentSelectedOutputUserNumber(1);

        int ncol = phreeqc_rm.GetSelectedOutputColumnCount();
        int nrow = phreeqc_rm.GetSelectedOutputRowCount();

        std::cout << "Selected output: " << nrow << " rows x " << ncol << " columns" << std::endl;

        // Get headings
        std::vector<std::string> headings(ncol);
        for (int j = 0; j < ncol; j++)
        {
            status = phreeqc_rm.GetSelectedOutputHeading(j, headings[j]);
        }

        // Get data (column-major: so[col * nrow + row])
        std::vector<double> so(nrow * ncol);
        status = phreeqc_rm.GetSelectedOutput(so);

        // ---- Find column indices ----
        int col_temp = -1, col_pH = -1, col_SI = -1;
        int col_Ca = -1, col_C4 = -1;
        int col_logKsp = -1, col_logIAP = -1, col_Omega = -1;

        for (int j = 0; j < ncol; j++)
        {
            if (headings[j] == "temp(C)")          col_temp = j;
            else if (headings[j] == "pH")           col_pH = j;
            else if (headings[j] == "si_Calcite")   col_SI = j;
            else if (headings[j] == "Ca(mol/kgw)")  col_Ca = j;
            else if (headings[j] == "C(4)(mol/kgw)") col_C4 = j;
            else if (headings[j] == "log_Ksp")      col_logKsp = j;
            else if (headings[j] == "log_IAP")      col_logIAP = j;
            else if (headings[j] == "Omega")        col_Omega = j;
        }

        // ---- Print results table ----
        std::cout << std::fixed << std::setprecision(4);
        std::cout << std::endl;
        std::cout << "==========================================================================" << std::endl;
        std::cout << "  T(C)     pH      Ca       C(4)     SI_calc   log_Ksp  log_IAP    Omega" << std::endl;
        std::cout << "          (-)   (mmol/L)  (mmol/L)    (-)       (-)      (-)        (-)" << std::endl;
        std::cout << "==========================================================================" << std::endl;

        bool ksp_pass = true;
        bool si_monotonic = true;
        double prev_SI = -1e30;

        // Open results file
        std::ofstream fout("v01_results.csv");
        fout << "T_C,pH,Ca_mmolL,C4_mmolL,SI_Calcite,log_Ksp_PHREEQC,"
             << "log_Ksp_analytic,Ksp_error,log_IAP,Omega" << std::endl;

        for (int i = 0; i < nrow; i++)
        {
            // PhreeqcRM selected output is column-major: so[col * nrow + row]
            double T   = (col_temp >= 0)   ? so[col_temp * nrow + i]   : -999;
            double pH  = (col_pH >= 0)     ? so[col_pH * nrow + i]     : -999;
            double SI  = (col_SI >= 0)     ? so[col_SI * nrow + i]     : -999;
            double Ca  = (col_Ca >= 0)     ? so[col_Ca * nrow + i] * 1000.0 : -999;
            double C4  = (col_C4 >= 0)     ? so[col_C4 * nrow + i] * 1000.0 : -999;
            double lKs = (col_logKsp >= 0) ? so[col_logKsp * nrow + i] : -999;
            double lIA = (col_logIAP >= 0) ? so[col_logIAP * nrow + i] : -999;
            double Om  = (col_Omega >= 0)  ? so[col_Omega * nrow + i]  : -999;

            std::cout << std::setw(7) << T
                      << std::setw(8) << pH
                      << std::setw(10) << Ca
                      << std::setw(10) << C4
                      << std::setw(10) << SI
                      << std::setw(10) << lKs
                      << std::setw(10) << lIA
                      << std::setw(10) << Om
                      << std::endl;

            // Check SI monotonicity (retrograde solubility)
            if (SI <= prev_SI)
            {
                si_monotonic = false;
            }
            prev_SI = SI;

            // Check Ksp against phreeqc.dat analytical expression
            double ref_lKs = calcite_logKsp(T);
            double ksp_error = std::abs(lKs - ref_lKs);
            if (ksp_error > 0.01)  // tolerance: 0.01 log units
            {
                ksp_pass = false;
                std::cout << "  ** WARNING: log_Ksp error = " << ksp_error
                          << " vs analytic " << ref_lKs << std::endl;
            }

            // Write to CSV
            fout << T << "," << pH << "," << Ca << "," << C4 << ","
                 << SI << "," << lKs << "," << ref_lKs << ","
                 << ksp_error << "," << lIA << "," << Om << std::endl;
        }
        fout.close();

        std::cout << "==========================================================================" << std::endl;
        std::cout << std::endl;

        // ---- Ksp comparison table ----
        std::cout << "--- Ksp Verification vs phreeqc.dat Analytical Expression ---" << std::endl;
        std::cout << "    log_K = -171.9065 - 0.077993*T_K + 2839.319/T_K + 71.595*log10(T_K)" << std::endl;
        std::cout << "    (Plummer and Busenberg, 1982, Table 15 regression)" << std::endl;
        std::cout << std::endl;
        std::cout << "  T(C)   log_Ksp(PHREEQC)  log_Ksp(analytic)  error" << std::endl;
        std::cout << "  ----   ----------------  -----------------  -----" << std::endl;
        for (int i = 0; i < nrow; i++)
        {
            double T   = (col_temp >= 0) ? so[col_temp * nrow + i] : temps[i];
            double lKs = (col_logKsp >= 0) ? so[col_logKsp * nrow + i] : -999;
            double ref = calcite_logKsp(T);
            double err = lKs - ref;
            std::cout << std::setw(6) << T
                      << std::setw(16) << lKs
                      << std::setw(19) << ref
                      << std::setw(10) << err
                      << std::endl;
        }
        std::cout << std::endl;

        // ---- Summary ----
        std::cout << "=== ACCEPTANCE CRITERIA ===" << std::endl;
        std::cout << "[" << (status == IRM_OK ? "PASS" : "FAIL")
                  << "] PhreeqcRM loads phreeqc.dat without errors" << std::endl;
        std::cout << "[" << (si_monotonic ? "PASS" : "FAIL")
                  << "] SI_calcite increases with temperature (retrograde solubility)" << std::endl;
        std::cout << "[" << (ksp_pass ? "PASS" : "FAIL")
                  << "] log_Ksp matches phreeqc.dat analytical expression within 0.01" << std::endl;
        std::cout << std::endl;
        std::cout << "Results written to v01_results.csv" << std::endl;

        return (ksp_pass && si_monotonic) ? 0 : 1;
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
