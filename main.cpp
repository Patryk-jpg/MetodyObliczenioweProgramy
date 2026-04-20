#include <iostream>
#include <vector>
#include <cmath>
#include <iomanip>
#include <string>
#include <algorithm>


void decompose(std::vector<std::vector<double>>& A, std::vector<int>& perm, int n) {
    perm.resize(n);
    for (int i = 0; i < n; i++) perm[i] = i;

    for (int k = 0; k < n; k++) {
        int max_idx = k;
        double max_val = std::fabs(A[perm[k]][k]);

        if (max_val <= 0) {
            // Wybor elementu glownego (pivoting)
            for (int i = k + 1; i < n; i++) {
                double cur_val = std::fabs(A[perm[i]][k]);
                if (cur_val > max_val) {
                    max_val = cur_val;
                    max_idx = i;
                }
            }
        }

        // if (max_val <=0) {
        //     throw std::runtime_error("Macierz osobliwa numerycznie.");
        // }

        std::swap(perm[k], perm[max_idx]);

        double pivot = A[perm[k]][k];
        for (int i = k + 1; i < n; i++) {
            double factor = A[perm[i]][k] / pivot;
            A[perm[i]][k] = factor;
            for (int j = k + 1; j < n; j++) {
                A[perm[i]][j] -= factor * A[perm[k]][j];
            }
        }
    }
}


void lu_solve(const std::vector<std::vector<double>>& LU, const std::vector<int>& perm,
              const std::vector<double>& b, std::vector<double>& x, int n) {
    std::vector<double> y(n);

    // Podstawianie w przod (Ly = b)
    for (int i = 0; i < n; i++) {
        double sum = b[perm[i]];
        for (int j = 0; j < i; j++) {
            sum -= LU[perm[i]][j] * y[j];
        }
        y[i] = sum;
    }

    // Podstawianie wstecz (Ux = y)
    x.assign(n, 0.0);
    for (int i = n - 1; i >= 0; i--) {
        double sum = y[i];
        for (int j = i + 1; j < n; j++) {
            sum -= LU[perm[i]][j] * x[j];
        }
        x[i] = sum / LU[perm[i]][i];
    }
}

int main() {
    const int N = 4;
    const std::vector<double> x_exact = {1.0, 2.0, 2.0, 1.0};

     std::cout << std::string(100, '=') << "\n";
    std::cout << std::left
              << std::setw(10) << "e"
              << std::setw(15) << "cond(A)"
              << std::setw(12) << "x[1]"
              << std::setw(12) << "x[2]"
              << std::setw(12) << "x[3]"
              << std::setw(12) << "x[4]"
              << std::setw(15) << "Blad Max"
              << "\n";
    std::cout << std::string(100, '-') << "\n";

    for (int p = 1; p <= 16; p++) {
        double e = std::pow(10.0, -p);

         std::vector<std::vector<double>> A(N, std::vector<double>(N, 1.0));
        for (int i = 0; i < N; i++) A[i][i] = 1.0 + e;

        std::vector<double> b = {6.0 + e, 6.0 + 2.0 * e, 6.0 + 2.0 * e, 6.0 + e};

        std::vector<int> perm;
        std::vector<double> x_calc;

        try {
            decompose(A, perm, N);
            lu_solve(A, perm, b, x_calc, N);

            double max_err = 0.0;
            for (int i = 0; i < N; i++) {
                max_err = std::max(max_err, std::fabs(x_calc[i] - x_exact[i]));
            }

            double cond = (e + 6.0L) / e;

            std::cout << std::left << "1e-" << std::setw(6) << p
                      << std::scientific << std::setprecision(2) << std::setw(15) << cond
                      << std::fixed << std::setprecision(6)
                      << std::setw(12) << x_calc[0]
                      << std::setw(12) << x_calc[1]
                      << std::setw(12) << x_calc[2]
                      << std::setw(12) << x_calc[3]
                      << std::scientific << std::setprecision(2) << std::setw(15) << max_err
                      << "\n";

        } catch (const std::exception& ex) {
            std::cout << "1e-" << std::setw(6) << p << " BLAD: " << ex.what() << "\n";
        }
    }

    std::cout << std::string(100, '=') << "\n";
    return 0;
}