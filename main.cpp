#include <iostream>
#include <iomanip>
#include <cmath>
#include <vector>
#include <string>
#include <algorithm>

// ============================================================
//  Konfiguracja
// ============================================================
const int    N         = 5;
const int    MAX_ITER  = 1000;
const double TOLX      = 1e-6;   // Tolerancja bledu wzglednego
const double TOLF      = 1e-6;   // Tolerancja residuum
const double OMEGA     = 0.5;    // Parametr relaksacji dla SOR

const double A[N][N] = {
    { 50,  5,  4,  3,  2},
    {  1, 40,  1,  2,  3},
    {  4,  5, 30, -5, -4},
    { -3, -2, -1, 20,  0},
    {  1,  2,  3,  4, 30}
};
const double b[N] = {140, 67, 62, 89, 153};
const double x0[N] = {6, 6, 6, 6, 6};

// ============================================================
//  Funkcje sprawdzajace zbieznosc (per component)
// ============================================================

// Kryterium bledu wzglednego dla kazdej skladowej z osobna
bool check_relative_error_per_component(const double x_old[], const double x_new[], double tol) {
    for (int i = 0; i < N; ++i) {
        double abs_diff = std::fabs(x_new[i] - x_old[i]);
        double rel_err = (std::fabs(x_new[i]) > 1e-12) ? (abs_diff / std::fabs(x_new[i])) : abs_diff;

        if (rel_err >= tol)
            return false;
    }
    return true;
}

// Kryterium residuum (zgodne z TOLF)
bool check_residual_per_component(const double r[], double tol) {
    for (int i = 0; i < N; ++i) {
        if (std::fabs(r[i]) >= tol)
            return false;
    }
    return true;
}

void calculate_residual(const double x[], double r[]) {
    for (int i = 0; i < N; ++i) {
        double s = b[i];
        for (int j = 0; j < N; ++j) s -= A[i][j] * x[j];
        r[i] = s;
    }
}

double get_max_rel_err(const double x_old[], const double x_new[]) {
    double max_rel = 0;
    for (int i = 0; i < N; ++i) {
        double rel = (std::fabs(x_new[i]) > 1e-12) ? (std::fabs(x_new[i] - x_old[i]) / std::fabs(x_new[i])) : std::fabs(x_new[i] - x_old[i]);
        if (rel > max_rel) max_rel = rel;
    }
    return max_rel;
}

double norm_inf(const double v[]) {
    double mx = 0.0;
    for (int i = 0; i < N; ++i) mx = std::max(mx, std::fabs(v[i]));
    return mx;
}

// ============================================================
//  Wypisywanie i Logika Metod
// ============================================================
void run_solver(std::string name, bool is_sor, double omega, bool is_jacobi) {
    std::cout << "\n>>> METODA: " << name << (is_sor ? " (w=0.5)" : "") << " <<<\n";
    std::cout << std::setw(5) << "Iter" << std::setw(12) << "x1" << std::setw(12) << "x2"
              << std::setw(12) << "x3" << std::setw(12) << "x4" << std::setw(12) << "x5"
              << std::setw(15) << "Max_Rel_Err" << std::setw(15) << "Max_Resid" << "\n";
    std::cout << std::string(110, '-') << "\n";

    double x[N], x_old[N], r[N];
    std::copy(std::begin(x0), std::end(x0), std::begin(x));

    bool conv_x = false, conv_f = false;
    int it_x = -1, it_f = -1;

    for (int iter = 1; iter <= MAX_ITER; ++iter) {
        std::copy(std::begin(x), std::end(x), std::begin(x_old));

        if (is_jacobi) {
            double x_next[N];
            for (int i = 0; i < N; ++i) {
                double s = b[i];
                for (int j = 0; j < N; ++j) if (i != j) s -= A[i][j] * x_old[j];
                x_next[i] = s / A[i][i];
            }
            std::copy(std::begin(x_next), std::end(x_next), std::begin(x));
        } else {
            for (int i = 0; i < N; ++i) {
                double s = b[i];
                for (int j = 0; j < N; ++j) if (i != j) s -= A[i][j] * x[j];
                double g_s = s / A[i][i];
                x[i] = is_sor ? (1.0 - omega) * x[i] + omega * g_s : g_s;
            }
        }

        calculate_residual(x, r);
        double current_max_rel = get_max_rel_err(x_old, x);
        double current_max_res = norm_inf(r);

        std::cout << std::setw(5) << iter;
        for (int i = 0; i < N; ++i) std::cout << std::setw(12) << std::fixed << std::setprecision(5) << x[i];
        std::cout << std::setw(15) << std::scientific << std::setprecision(2) << current_max_rel
                  << std::setw(15) << current_max_res << "\n";

        if (!conv_x && check_relative_error_per_component(x_old, x, TOLX)) { conv_x = true; it_x = iter; }
        if (!conv_f && check_residual_per_component(r, TOLF)) { conv_f = true; it_f = iter; }

        if (conv_x && conv_f) break;
    }
    std::cout << "Kryterium bledu wzglednego spelnione w iteracji: " << it_x << "\n";
    std::cout << "Kryterium residuum spelnione w iteracji: " << it_f << "\n";
}

int main() {
    run_solver("JACOBI", false, 1.0, true);
    run_solver("GAUSS-SEIDEL", false, 1.0, false);
    run_solver("SOR", true, OMEGA, false);
    return 0;
}