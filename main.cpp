#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

// Stale parametry zadania. Program rozwiazuje dokladnie przypadek z tresci:
// D = 1, tmax = 0.5, warunki brzegowe jednorodne i warunek poczatkowy sin(pi*x).
constexpr double Pi = 3.141592653589793238462643383279502884;
constexpr double D = 1.0;
constexpr double Tmax = 0.5;
constexpr double TargetLambda = 1.0;

// Wybor schematu czasowego. Oba schematy sa metodami posrednimi, wiec w kazdym
// kroku czasu trzeba rozwiazac uklad rownan liniowych dla wartosci U^(n+1).
enum class Scheme {
    Laasonen,
    CrankNicolson,
};

// Wybor algorytmu rozwiazywania ukladu algebraicznego. LU traktuje macierz jako
// pelna, natomiast Thomas wykorzystuje fakt, ze macierz jest trojdiagonalna.
enum class SolverKind {
    FullLU,
    Thomas,
};

struct TimeGrid {
    int steps{};
    double dt{};
    double lambda{};
};

struct RunConfig {
    Scheme scheme{};
    SolverKind solver{};
    int intervals{};
};

struct RunResult {
    TimeGrid timeGrid{};
    double h{};
    double finalMaxError{};
    std::vector<double> u;
    std::vector<double> maxErrorByTime;
};

struct MatrixCoefficients {
    double lower{};
    double diagonal{};
    double upper{};
};

std::string schemeName(Scheme scheme) {
    return scheme == Scheme::Laasonen ? "Laasonen" : "Crank-Nicolson";
}

std::string solverName(SolverKind solver) {
    return solver == SolverKind::FullLU ? "LU pelne" : "Thomas";
}

double exactSolution(double x, double t) {
    return std::exp(-Pi * Pi * D * t) * std::sin(Pi * x);
}

// Dobor kroku czasu. Dla metod posrednich zgodnie z poleceniem przyjmujemy
// lambda mozliwie bliskie 1. Jednoczesnie wymuszamy calkowita liczbe krokow,
// zeby ostatnia chwila obliczen byla dokladnie rowna Tmax.
TimeGrid makeTimeGrid(int intervals) {
    const double h = 1.0 / static_cast<double>(intervals);
    const double targetDt = TargetLambda * h * h / D;
    const int steps = std::max(1, static_cast<int>(std::ceil(Tmax / targetDt)));
    const double dt = Tmax / static_cast<double>(steps);
    return {steps, dt, D * dt / (h * h)};
}

MatrixCoefficients makeMatrixCoefficients(Scheme scheme, double lambda) {
    if (scheme == Scheme::Laasonen) {
        // Wspolczynniki macierzy ukladu dla Laasonena:
        // -lambda * U_(i-1)^(n+1) + (1+2lambda) * U_i^(n+1)
        // -lambda * U_(i+1)^(n+1) = U_i^n.
        return {-lambda, 1.0 + 2.0 * lambda, -lambda};
    }

    // Wspolczynniki macierzy ukladu dla Cranka-Nicolsona:
    // -lambda/2, 1+lambda, -lambda/2. Inna jest tez prawa strona,
    // budowana w funkcji applyRightSide().
    return {-0.5 * lambda, 1.0 + lambda, -0.5 * lambda};
}

class FullLUSolver {
public:
    explicit FullLUSolver(std::vector<std::vector<double>> matrix)
        : lu_(std::move(matrix)), piv_(lu_.size()) {
        // Rozklad LU wykonujemy tylko raz, poniewaz macierz dla danego h,
        // lambda i schematu nie zmienia sie podczas kolejnych krokow czasu.
        factorize();
    }

    [[nodiscard]] std::vector<double> solve(const std::vector<double>& rhs) const {
        const int n = static_cast<int>(lu_.size());
        std::vector<double> y(n);

        // Rozwiazanie Ly = Pb. Wektor piv_ opisuje permutacje wierszy powstala
        // podczas wyboru elementu glownego, dlatego prawa strona musi byc
        // czytana w tej samej kolejnosci co logiczne wiersze macierzy LU.
        for (int i = 0; i < n; ++i) {
            double sum = rhs[piv_[i]];
            for (int j = 0; j < i; ++j) {
                sum -= lu_[piv_[i]][j] * y[j];
            }
            y[i] = sum;
        }

        std::vector<double> x(n);
        // Rozwiazanie Ux = y przez podstawianie wstecz. Wynik x to wektor
        // nowych wartosci U_1^(n+1), ..., U_(N-1)^(n+1).
        for (int i = n - 1; i >= 0; --i) {
            double sum = y[i];
            for (int j = i + 1; j < n; ++j) {
                sum -= lu_[piv_[i]][j] * x[j];
            }
            x[i] = sum / lu_[piv_[i]][i];
        }
        return x;
    }

private:
    void factorize() {
        const int n = static_cast<int>(lu_.size());
        for (int i = 0; i < n; ++i) {
            piv_[i] = i;
        }

        for (int k = 0; k < n; ++k) {
            // Czesciowy wybor elementu glownego: w aktualnej kolumnie szukamy
            // najwiekszego co do modulu elementu od wiersza k w dol. Macierz
            // nie jest fizycznie przestawiana; zamieniamy tylko indeksy w piv_.
            int pivot = k;
            double best = std::abs(lu_[piv_[k]][k]);
            for (int i = k + 1; i < n; ++i) {
                const double candidate = std::abs(lu_[piv_[i]][k]);
                if (candidate > best) {
                    best = candidate;
                    pivot = i;
                }
            }

            if (best <= 0.0) {
                throw std::runtime_error("Macierz osobliwa w dekompozycji LU.");
            }

            std::swap(piv_[pivot], piv_[k]);

            // Eliminacja Gaussa. Elementy pod przekatna staja sie mnoznikami
            // macierzy L, a pozostala czesc wiersza jest modyfikowana tak, aby
            // zawierala wspolczynniki macierzy U.
            const int pivotRow = piv_[k];
            const double pivotValue = lu_[pivotRow][k];
            for (int i = k + 1; i < n; ++i) {
                const int row = piv_[i];
                lu_[row][k] /= pivotValue;
                for (int j = k + 1; j < n; ++j) {
                    lu_[row][j] -= lu_[row][k] * lu_[pivotRow][j];
                }
            }
        }
    }

    std::vector<std::vector<double>> lu_;
    std::vector<int> piv_;
};

class ThomasSolver {
public:
    ThomasSolver(std::vector<double> lower, std::vector<double> diagonal, std::vector<double> upper)
        : lower_(std::move(lower)), diag_(std::move(diagonal)), upper_(std::move(upper)) {
        // Dla macierzy trojdiagonalnej mozna wykonac uproszczona eliminacje
        // Gaussa. Tak jak w LU, czesc niezalezna od prawej strony robimy raz.
        factorize();
    }

    [[nodiscard]] std::vector<double> solve(const std::vector<double>& rhs) const {
        const int n = static_cast<int>(diag_.size());
        std::vector<double> solution = rhs;
        // Modyfikacja prawej strony zgodna z mnoznikami zapisanymi w lower_.
        for (int i = 1; i < n; ++i) {
            solution[i] -= lower_[i - 1] * solution[i - 1];
        }

        // Podstawianie wstecz dla macierzy gornotrojkatnej otrzymanej po
        // eliminacji. Kopia prawej strony jest nadpisywana wynikiem.
        solution[n - 1] /= diag_[n - 1];
        for (int i = n - 2; i >= 0; --i) {
            solution[i] = (solution[i] - upper_[i] * solution[i + 1]) / diag_[i];
        }
        return solution;
    }

private:
    void factorize() {
        const int n = static_cast<int>(diag_.size());
        // lower_ ma dlugosc n-1. Element lower_[i-1] odpowiada elementowi pod
        // przekatna w wierszu i. Po tej petli lower_ przechowuje mnozniki
        // eliminacji, a diag_ zmodyfikowana przekatna glowna.
        for (int i = 1; i < n; ++i) {
            const double multiplier = lower_[i - 1] / diag_[i - 1];
            lower_[i - 1] = multiplier;
            diag_[i] -= multiplier * upper_[i - 1];
        }
    }

    std::vector<double> lower_;
    std::vector<double> diag_;
    std::vector<double> upper_;
};

std::vector<std::vector<double>> makeFullMatrix(int unknowns, double lower, double diagonal, double upper) {
    std::vector<std::vector<double>> matrix(unknowns, std::vector<double>(unknowns, 0.0));
    // Wypelniamy tylko trzy przekatne, ale zapisujemy je w macierzy pelnej,
    // poniewaz ten wariant ma pokazac klasyczna dekompozycje LU macierzy pelnej.
    for (int i = 0; i < unknowns; ++i) {
        matrix[i][i] = diagonal;
        if (i > 0) {
            matrix[i][i - 1] = lower;
        }
        if (i + 1 < unknowns) {
            matrix[i][i + 1] = upper;
        }
    }
    return matrix;
}

std::vector<double> applyRightSide(Scheme scheme, const std::vector<double>& u, double lambda) {
    const int intervals = static_cast<int>(u.size()) - 1;
    const int unknowns = intervals - 1;
    std::vector<double> rhs(unknowns, 0.0);

    // Budowa prawej strony ukladu. Dla Laasonena prawa strona to po prostu
    // wartosci z poprzedniego kroku czasu. Dla Cranka-Nicolsona prawa strona
    // zawiera srednia informacje ze starego kroku: punkt i oraz jego sasiadow.
    for (int i = 1; i < intervals; ++i) {
        if (scheme == Scheme::Laasonen) {
            rhs[i - 1] = u[i];
        } else {
            rhs[i - 1] = (1.0 - lambda) * u[i] + 0.5 * lambda * (u[i - 1] + u[i + 1]);
        }
    }
    return rhs;
}

double maxAbsoluteError(const std::vector<double>& u, double t) {
    const int intervals = static_cast<int>(u.size()) - 1;
    double maxError = 0.0;
    // Blad liczony jest we wszystkich punktach siatki, lacznie z brzegami.
    // Na brzegach powinien byc zerowy, ale uwzglednienie ich nie szkodzi i
    // upraszcza porownanie calego profilu.
    for (int i = 0; i <= intervals; ++i) {
        const double x = static_cast<double>(i) / static_cast<double>(intervals);
        maxError = std::max(maxError, std::abs(u[i] - exactSolution(x, t)));
    }
    return maxError;
}

RunResult runSimulation(RunConfig config) {
    const int intervals = config.intervals;
    const int unknowns = intervals - 1;
    const double h = 1.0 / static_cast<double>(intervals);
    const TimeGrid timeGrid = makeTimeGrid(intervals);
    const double lambda = timeGrid.lambda;

    const MatrixCoefficients coefficients = makeMatrixCoefficients(config.scheme, lambda);

    // Warunek poczatkowy U(x,0)=sin(pi*x). W punktach brzegowych wartosc
    // automatycznie wynosi zero, zgodnie z warunkami brzegowymi.
    std::vector<double> u(intervals + 1);
    for (int i = 0; i <= intervals; ++i) {
        const double x = static_cast<double>(i) * h;
        u[i] = std::sin(Pi * x);
    }

    std::vector<double> errors;
    errors.reserve(timeGrid.steps + 1);
    errors.push_back(maxAbsoluteError(u, 0.0));

    if (config.solver == SolverKind::FullLU) {
        FullLUSolver solver(makeFullMatrix(unknowns, coefficients.lower, coefficients.diagonal, coefficients.upper));
        for (int step = 1; step <= timeGrid.steps; ++step) {
            // solve() zwraca wszystkie nowe wartosci wewnetrzne naraz. To jest
            // zasadnicza cecha metody posredniej: nie liczymy punktow osobno
            // prostym wzorem jawnym, tylko rozwiazujemy uklad sprzezonych rownan.
            std::vector<double> nextInterior = solver.solve(applyRightSide(config.scheme, u, lambda));
            for (int i = 1; i < intervals; ++i) {
                u[i] = nextInterior[i - 1];
            }
            errors.push_back(maxAbsoluteError(u, step * timeGrid.dt));
        }
    } else {
        ThomasSolver solver(
            std::vector<double>(unknowns - 1, coefficients.lower),
            std::vector<double>(unknowns, coefficients.diagonal),
            std::vector<double>(unknowns - 1, coefficients.upper));
        for (int step = 1; step <= timeGrid.steps; ++step) {
            // Ten sam uklad rozwiazywany algorytmem Thomasa. Wyniki powinny
            // zgadzac sie z LU, roznica dotyczy kosztu obliczen i pamieci.
            std::vector<double> nextInterior = solver.solve(applyRightSide(config.scheme, u, lambda));
            for (int i = 1; i < intervals; ++i) {
                u[i] = nextInterior[i - 1];
            }
            errors.push_back(maxAbsoluteError(u, step * timeGrid.dt));
        }
    }

    return {timeGrid, h, maxAbsoluteError(u, Tmax), std::move(u), std::move(errors)};
}

void writePlotScripts(const std::filesystem::path& dir) {
    // Skrypty gnuplot sa generowane razem z danymi, aby latwo odtworzyc wykresy
    // wymagane w sprawozdaniu.
    {
        std::ofstream out(dir / "plot_error_vs_h.gp");
        out << "set datafile separator ','\n"
            << "set terminal pngcairo size 1400,900 enhanced font 'Arial,16'\n"
            << "set output 'wyniki/error_vs_h.png'\n"
            << "set logscale xy\n"
            << "set format x '10^{%T}'\n"
            << "set format y '10^{%T}'\n"
            << "set grid\n"
            << "set xlabel 'krok przestrzenny h [-]' offset 0,-0.5\n"
            << "set ylabel 'maksymalny blad bezwzgledny dla t_{max} [-]' offset -1,0\n"
            << "set title 'Blad koncowy w funkcji kroku przestrzennego'\n"
            << "set key left top\n"
            << "set tics font 'Arial,14'\n"
            << "plot 'wyniki/error_vs_h.csv' using (strcol(1) eq 'Laasonen' && strcol(2) eq 'LU pelne' ? $4 : 1/0):8 every ::1 title 'Laasonen + LU' with linespoints, \\\n"
            << "     'wyniki/error_vs_h.csv' using (strcol(1) eq 'Laasonen' && strcol(2) eq 'Thomas' ? $4 : 1/0):8 every ::1 title 'Laasonen + Thomas' with points, \\\n"
            << "     'wyniki/error_vs_h.csv' using (strcol(1) eq 'Crank-Nicolson' && strcol(2) eq 'LU pelne' ? $4 : 1/0):8 every ::1 title 'Crank-Nicolson + LU' with linespoints, \\\n"
            << "     'wyniki/error_vs_h.csv' using (strcol(1) eq 'Crank-Nicolson' && strcol(2) eq 'Thomas' ? $4 : 1/0):8 every ::1 title 'Crank-Nicolson + Thomas' with points\n";
    }
    {
        std::ofstream out(dir / "plot_profiles.gp");
        out << "set datafile separator ','\n"
            << "set terminal pngcairo size 1400,900 enhanced font 'Arial,16'\n"
            << "set output 'wyniki/profiles.png'\n"
            << "set grid\n"
            << "set xlabel 'wspolrzedna przestrzenna x [-]' offset 0,-0.5\n"
            << "set ylabel 'wartosc rozwiazania U(x,t) [-]' offset -1,0\n"
            << "set title 'Profile rozwiazania: punkty numeryczne i linie analityczne'\n"
            << "set key right top\n"
            << "set tics font 'Arial,14'\n"
            << "plot for [T in '0 0.1 0.25 0.5'] 'wyniki/profiles.csv' using 1:(abs($2-T)<1e-12?$3:1/0) title sprintf('num t=%s', T) with points, \\\n"
            << "     for [T in '0 0.1 0.25 0.5'] 'wyniki/profiles.csv' using 1:(abs($2-T)<1e-12?$4:1/0) title sprintf('dokl t=%s', T) with lines\n";
    }
    {
        std::ofstream out(dir / "plot_error_time.gp");
        out << "set datafile separator ','\n"
            << "set terminal pngcairo size 1400,900 enhanced font 'Arial,16'\n"
            << "set output 'wyniki/error_time.png'\n"
            << "set grid\n"
            << "set xlabel 'czas t [-]' offset 0,-0.5\n"
            << "set ylabel 'maksymalny blad bezwzgledny [-]' offset -1,0\n"
            << "set title 'Blad maksymalny w funkcji czasu'\n"
            << "set key right top\n"
            << "set tics font 'Arial,14'\n"
            << "plot 'wyniki/error_time.csv' using 1:2 every ::1 title 'Laasonen + LU' with lines lw 2, \\\n"
            << "     'wyniki/error_time.csv' using 1:3 every 250::1 title 'Laasonen + Thomas' with points pt 7 ps 0.7, \\\n"
            << "     'wyniki/error_time.csv' using 1:4 every ::1 title 'Crank-Nicolson + LU' with lines lw 2, \\\n"
            << "     'wyniki/error_time.csv' using 1:5 every 250::1 title 'Crank-Nicolson + Thomas' with points pt 5 ps 0.8\n";
    }
}

void writeErrorTimeComparison(const std::filesystem::path& dir, int intervals) {
    const RunResult laasonenLu = runSimulation({Scheme::Laasonen, SolverKind::FullLU, intervals});
    const RunResult laasonenThomas = runSimulation({Scheme::Laasonen, SolverKind::Thomas, intervals});
    const RunResult crankLu = runSimulation({Scheme::CrankNicolson, SolverKind::FullLU, intervals});
    const RunResult crankThomas = runSimulation({Scheme::CrankNicolson, SolverKind::Thomas, intervals});

    // Maksymalny blad w funkcji czasu dla wszystkich czterech wariantow.
    // Do porownania w czasie uzywamy N=160, aby warianty z pelnym LU nie
    // przekraczaly rozsadnego czasu obliczen.
    std::ofstream errorTime(dir / "error_time.csv");
    errorTime << std::setprecision(16);
    errorTime << "t,laasonen_lu,laasonen_thomas,crank_nicolson_lu,crank_nicolson_thomas\n";
    for (std::size_t step = 0; step < crankThomas.maxErrorByTime.size(); ++step) {
        const double t = static_cast<double>(step) * crankThomas.timeGrid.dt;
        errorTime << t << ','
                  << laasonenLu.maxErrorByTime[step] << ','
                  << laasonenThomas.maxErrorByTime[step] << ','
                  << crankLu.maxErrorByTime[step] << ','
                  << crankThomas.maxErrorByTime[step] << '\n';
    }
}

void writeDetailedFiles(const std::filesystem::path& dir, const RunConfig& config) {
    RunResult result = runSimulation(config);

    const std::vector<double> selectedTimes{0.0, 0.1, 0.25, 0.5};
    std::ofstream profiles(dir / "profiles.csv");
    profiles << std::setprecision(16);
    profiles << "x,t,numerical,analytical,abs_error\n";

    const int n = config.intervals;
    const int unknowns = n - 1;
    const double lambda = result.timeGrid.lambda;
    const MatrixCoefficients coefficients = makeMatrixCoefficients(config.scheme, lambda);
    std::vector<std::size_t> selectedSteps;
    for (double selectedTime : selectedTimes) {
        const int selectedStep = std::clamp(
            static_cast<int>(std::llround(selectedTime / result.timeGrid.dt)),
            0,
            result.timeGrid.steps);
        selectedSteps.push_back(static_cast<std::size_t>(selectedStep));
    }

    std::vector<double> u(n + 1);
    for (int i = 0; i <= n; ++i) {
        u[i] = std::sin(Pi * static_cast<double>(i) / n);
    }
    ThomasSolver solver(
        std::vector<double>(unknowns - 1, coefficients.lower),
        std::vector<double>(unknowns, coefficients.diagonal),
        std::vector<double>(unknowns - 1, coefficients.upper));

    std::size_t selectedIndex = 0;
    const std::size_t totalSteps = result.maxErrorByTime.size();
    for (std::size_t step = 0; step < totalSteps; ++step) {
        // Zapisujemy profile tylko dla wybranych chwil, zeby plik byl czytelny
        // i nadawal sie bezposrednio do wykresu numeryczne punkty/analityczna linia.
        if (selectedIndex < selectedSteps.size() && step == selectedSteps[selectedIndex]) {
            const double actualTime = static_cast<double>(step) * result.timeGrid.dt;

            for (int i = 0; i <= n; ++i) {
                const double x = static_cast<double>(i) / n;
                const double exact = exactSolution(x, actualTime);
                profiles << x << ',' << actualTime << ',' << u[i] << ',' << exact << ',' << std::abs(u[i] - exact) << '\n';
            }
            ++selectedIndex;
        }

        if (step + 1 < totalSteps) {
            std::vector<double> nextInterior = solver.solve(applyRightSide(config.scheme, u, lambda));
            for (int i = 1; i < n; ++i) {
                u[i] = nextInterior[i - 1];
            }
        }
    }

    std::ofstream finalValues(dir / "best_solution.csv");
    finalValues << std::setprecision(16);
    finalValues << "x,t,numerical,analytical,abs_error\n";
    // Pelna tabela koncowa: wartosc numeryczna, analityczna i blad w kazdym
    // punkcie siatki dla t = tmax.
    for (int i = 0; i <= config.intervals; ++i) {
        const double x = static_cast<double>(i) / config.intervals;
        const double exact = exactSolution(x, Tmax);
        finalValues << x << ',' << Tmax << ',' << result.u[i] << ',' << exact << ',' << std::abs(result.u[i] - exact) << '\n';
    }
}

}

int main() {
    std::cout << std::scientific << std::setprecision(6);

    const std::filesystem::path outDir = "wyniki";
    std::filesystem::create_directories(outDir);

    const std::vector<int> hStudyIntervals{10, 20, 40, 80, 160};
    const std::vector<Scheme> schemes{Scheme::Laasonen, Scheme::CrankNicolson};
    const std::vector<SolverKind> solvers{SolverKind::FullLU, SolverKind::Thomas};

    std::ofstream errorVsH(outDir / "error_vs_h.csv");
    errorVsH << std::setprecision(16);
    errorVsH << "scheme,solver,N,h,steps,dt,lambda,final_max_abs_error,estimated_order\n";

    std::cout << "Porownanie bledu koncowego dla tmax=" << Tmax << ", D=" << D << '\n';
    for (Scheme scheme : schemes) {
        for (SolverKind solver : solvers) {
            double previousError = std::numeric_limits<double>::quiet_NaN();
            double previousH = std::numeric_limits<double>::quiet_NaN();
            for (int intervals : hStudyIntervals) {
                RunResult result = runSimulation({scheme, solver, intervals});
                double order = std::numeric_limits<double>::quiet_NaN();
                if (std::isfinite(previousError)) {
                    order = std::log(previousError / result.finalMaxError) / std::log(previousH / result.h);
                }
                errorVsH << schemeName(scheme) << ',' << solverName(solver) << ',' << intervals << ','
                         << result.h << ',' << result.timeGrid.steps << ',' << result.timeGrid.dt << ','
                         << result.timeGrid.lambda << ',' << result.finalMaxError << ',' << order << '\n';
                std::cout << schemeName(scheme) << " / " << solverName(solver)
                          << "  N=" << intervals
                          << "  h=" << result.h
                          << "  lambda=" << result.timeGrid.lambda
                          << "  max blad=" << result.finalMaxError << '\n';
                previousError = result.finalMaxError;
                previousH = result.h;
            }
        }
    }

    constexpr int detailedIntervals = 500;
    constexpr RunConfig detailedConfig{Scheme::CrankNicolson, SolverKind::Thomas, detailedIntervals};
    writeDetailedFiles(outDir, detailedConfig);

    constexpr int errorTimeIntervals = 160;
    writeErrorTimeComparison(outDir, errorTimeIntervals);

    writePlotScripts(outDir);

    std::cout << "\nZapisano wyniki w katalogu: " << std::filesystem::absolute(outDir).string() << '\n';
    std::cout << "Przykladowo: gnuplot wyniki/plot_error_vs_h.gp\n";
    return 0;
}
