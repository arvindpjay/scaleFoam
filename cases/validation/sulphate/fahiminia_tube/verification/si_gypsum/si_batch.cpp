// ==========================================================================
// F-18 verification 1: gypsum saturation index against the database line
// ==========================================================================
//
// Purpose
//   (1) Confirm that PhreeqcRM loads the chosen database and speciates the
//       calcium sulphate test water without error.
//   (2) Check that the gypsum saturation index PHREEQC returns equals the
//       database's own analytical expression for log K, to the round-off of
//       the activity product, at 25, 40, 50, 60, 70, 80 and 90 degC.
//       log_Ksp(returned) = log_IAP - SI must reproduce the -analytical_
//       expression coefficients of the PHASES entry.
//   (3) Report the ionic strength at each temperature, which decides whether
//       the ion-association model of phreeqc.dat is admissible or whether the
//       specific-ion-interaction model of pitzer.dat is required.
//   (4) Compare gypsum with anhydrite over the same range, so that the
//       statement "gypsum is the phase that precipitates below about 90 degC"
//       rests on the databases and not on assertion.
//
// Water: Fahiminia, Watkinson and Epstein (2007) prepared their supersaturated
//   calcium sulphate solutions from calcium nitrate tetrahydrate and sodium
//   sulphate in deionised water, leaving 3875 to 4500 ppm of sodium nitrate as
//   the background electrolyte.  Neither phreeqc.dat's Pitzer counterpart nor
//   pitzer.dat carries nitrate, so the background is modelled here as sodium
//   chloride at the same molality, which matches the ionic strength exactly
//   and the individual activity coefficients only approximately.  That
//   substitution is assumption A-4 of the specification.
//
//   C_b = 3400 ppm CaSO4 = 24.975 mmol/kgw  (M = 136.14 g/mol)
//   Na = Cl = 2 * 24.975 = 49.950 mmol/kgw  (one NaNO3 per half CaSO4 formed)
//
// Build: make          Run: ./si_batch <database.dat> <out.csv>
// ==========================================================================

#include <iostream>
#include <iomanip>
#include <vector>
#include <string>
#include <cmath>
#include <fstream>
#include <sstream>
#include "PhreeqcRM.h"

int main(int argc, char** argv)
{
    const std::string db =
        (argc > 1) ? argv[1] : "../../../../../../chemistry/phreeqc.dat";
    const std::string out = (argc > 2) ? argv[2] : "si_gypsum.csv";
    // Pressure in atmospheres.  1 atm is the state the database's
    // -analytical_expression is written at, and is what the log K check needs;
    // 6.45 atm is Fahiminia's loop pressure of 653 kPa absolute, at which the
    // -Vm volume correction shifts log K slightly.
    const double pAtm = (argc > 3) ? std::stod(argv[3]) : 6.45;

    const std::vector<double> temps =
        {25.0, 40.0, 50.0, 60.0, 70.0, 80.0, 90.0};
    const int nxyz = static_cast<int>(temps.size());

    // Fahiminia's 3400 ppm solution, in mmol/kgw
    const double mCaSO4 = (argc > 4 ? std::stod(argv[4]) : 3.400) / 136.14 * 1000.0;
    const double mNaCl = 2.0 * mCaSO4;               // 49.950 mmol/kgw

    try
    {
        PhreeqcRM rm(nxyz, 1);
        rm.SetErrorHandlerMode(1);
        rm.SetUnitsSolution(2);                       // mol/L
        std::vector<double> rv(nxyz, 1.0), por(nxyz, 1.0), sat(nxyz, 1.0);
        rm.SetRepresentativeVolume(rv);
        rm.SetPorosity(por);
        rm.SetSaturationUser(sat);
        rm.LoadDatabase(db);
        std::cout << "Database loaded: " << db
                  << "   pressure " << pAtm << " atm" << std::endl;

        std::string so =
            "SELECTED_OUTPUT 1\n"
            "    -reset        false\n"
            "    -si           Gypsum Anhydrite\n"
            "    -temperature\n"
            "    -pH\n"
            "    -ionic_strength\n"
            "    -totals       Ca S(6) Na Cl\n"
            "USER_PUNCH\n"
            "    -headings log_IAP_gyp log_Ksp_gyp Omega_gyp "
            "log_IAP_anh log_Ksp_anh Omega_anh gamma_Ca gamma_SO4 "
            "m_CaSO4aq m_Ca_tot\n"
            "    10 si_g  = SI(\"Gypsum\")\n"
            "    20 si_a  = SI(\"Anhydrite\")\n"
            "    30 iap_g = LA(\"Ca+2\") + LA(\"SO4-2\") + 2*LA(\"H2O\")\n"
            "    40 iap_a = LA(\"Ca+2\") + LA(\"SO4-2\")\n"
            "    50 PUNCH iap_g, iap_g - si_g, 10^si_g\n"
            "    60 PUNCH iap_a, iap_a - si_a, 10^si_a\n"
            "    70 PUNCH 10^(LA(\"Ca+2\") - LM(\"Ca+2\"))\n"
            "    80 PUNCH 10^(LA(\"SO4-2\") - LM(\"SO4-2\"))\n"
            "    90 PUNCH MOL(\"CaSO4\")\n"
            "   100 PUNCH TOT(\"Ca\")\n"
            "END\n";
        rm.RunString(true, true, false, so.c_str());

        std::ostringstream sol;
        for (int k = 0; k < nxyz; k++)
        {
            sol << "SOLUTION " << (k + 1) << "\n"
                << "    units   mmol/kgw\n"
                << "    temp    " << temps[k] << "\n"
                << "    pressure " << pAtm << "\n"
                << "    pH      7.0\n"
                << "    Ca      " << mCaSO4 << "\n"
                << "    S(6)    " << mCaSO4 << "\n"
                << "    Na      " << mNaCl << "\n"
                << "    Cl      " << mNaCl << "\n";
        }
        sol << "END\n";
        rm.RunString(false, true, false, sol.str().c_str());

        std::vector<int> ic(nxyz * 7, -1);
        for (int k = 0; k < nxyz; k++) ic[k] = k + 1;   // SOLUTION
        rm.FindComponents();
        rm.InitialPhreeqc2Module(ic);

        std::vector<double> tk(nxyz);
        for (int k = 0; k < nxyz; k++) tk[k] = temps[k];
        rm.SetTemperature(tk);
        rm.SetPressure(std::vector<double>(nxyz, pAtm));
        rm.SetTimeStep(0.0);
        rm.RunCells();

        rm.SetCurrentSelectedOutputUserNumber(1);
        const int ncol = rm.GetSelectedOutputColumnCount();
        const int nrow = rm.GetSelectedOutputRowCount();
        std::vector<double> v;
        rm.GetSelectedOutput(v);
        std::vector<std::string> head(ncol);
        for (int c = 0; c < ncol; c++) rm.GetSelectedOutputHeading(c, head[c]);

        auto col = [&](const std::string& name) -> int
        {
            for (int c = 0; c < ncol; c++) if (head[c] == name) return c;
            return -1;
        };

        std::ofstream f(out);
        f << "# gypsum and anhydrite saturation in Fahiminia's 3400 ppm CaSO4 "
             "water at 653 kPa\n";
        f << "# database: " << db << "\n";
        f << "# pressure_atm: " << pAtm << "\n";
        f << "T_C";
        for (int c = 0; c < ncol; c++) f << "," << head[c];
        f << "\n";
        f << std::setprecision(10);
        for (int k = 0; k < nrow; k++)
        {
            f << temps[k];
            for (int c = 0; c < ncol; c++) f << "," << v[c * nrow + k];
            f << "\n";
        }
        f.close();

        const int cSIg = col("si_Gypsum"), cSIa = col("si_Anhydrite");
        const int cI = col("mu"), cOg = col("Omega_gyp");
        const int cKg = col("log_Ksp_gyp"), cKa = col("log_Ksp_anh");
        const int cPair = col("m_CaSO4aq");
        const int cCat = col("m_Ca_tot");

        std::cout << std::fixed << std::setprecision(4);
        std::cout << "\n  T_C   I(mol/kgw)   SI_gyp   SI_anh   Omega_gyp"
                     "   logKsp_gyp  logKsp_anh   CaSO4(aq)/Ca\n";
        for (int k = 0; k < nrow; k++)
        {
            std::cout << std::setw(6) << temps[k]
                      << std::setw(12) << (cI >= 0 ? v[cI*nrow+k] : -1)
                      << std::setw(9) << (cSIg >= 0 ? v[cSIg*nrow+k] : 0)
                      << std::setw(9) << (cSIa >= 0 ? v[cSIa*nrow+k] : 0)
                      << std::setw(12) << (cOg >= 0 ? v[cOg*nrow+k] : 0)
                      << std::setw(12) << (cKg >= 0 ? v[cKg*nrow+k] : 0)
                      << std::setw(12) << (cKa >= 0 ? v[cKa*nrow+k] : 0)
                      << std::setw(15)
                      << ((cPair >= 0 && cCat >= 0 && v[cCat*nrow+k] > 0)
                          ? v[cPair*nrow+k]/v[cCat*nrow+k] : 0.0)
                      << "\n";
        }
        std::cout << "\nwrote " << out << std::endl;
    }
    catch (const std::exception& e)
    {
        std::cerr << "FAILED: " << e.what() << std::endl;
        return 1;
    }
    return 0;
}
