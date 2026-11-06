module;

#include <cmath>

export module base.units;

namespace base::unit {

export constexpr double CONST_AVOGADRO = 6.02214076e23;

export constexpr double BOHR2ANGSTROM = 0.529177210544;
export constexpr double ANGSTROM2BOHR = 1.0 / BOHR2ANGSTROM;

export constexpr double NANOMETER2ANGSTROM = 10.0;
export constexpr double ANGSTROM2NANOMETER = 0.1;

export constexpr double BOHR2NANOMETER = BOHR2ANGSTROM * ANGSTROM2NANOMETER;
export constexpr double NANOMETER2BOHR = NANOMETER2ANGSTROM * ANGSTROM2BOHR;

export constexpr double CENTIMETER2NANOMETER = 1.0e7;
export constexpr double NANOMETER2CENTIMETER = 1.0 / CENTIMETER2NANOMETER;

export constexpr double HARTREE2J = 4.3597447222060e-18;
export constexpr double EV2J = 1.602176634e-19;
export constexpr double KCAL2KJ = 4.184;

export constexpr double HARTREE2EV = 27.211386245981;
export constexpr double EV2HARTREE = 1.0 / HARTREE2EV;

export constexpr double HARTREE2KJ = HARTREE2J * CONST_AVOGADRO / 1000.0;
export constexpr double EV2KJ = EV2J * CONST_AVOGADRO / 1000.0;

export constexpr double HARTREE2KCAL = HARTREE2KJ / KCAL2KJ;
export constexpr double EV2KCAL = EV2KJ / KCAL2KJ;

export constexpr double HARTREE_BOHR2EV_ANGSTROM = HARTREE2EV / BOHR2ANGSTROM;
export constexpr double EV_ANGSTROM2HARTREE_BOHR =
    1.0 / HARTREE_BOHR2EV_ANGSTROM;
export constexpr double EV_ANGSTROM2KJ_NANOMETER = EV2KJ * NANOMETER2ANGSTROM;
export constexpr double KJ_NANOMETER2EV_ANGSTROM =
    1.0 / EV_ANGSTROM2KJ_NANOMETER;

export const double Q2AMBERCHARGE = std::sqrt(HARTREE2KCAL * BOHR2ANGSTROM);

} // namespace base::unit
