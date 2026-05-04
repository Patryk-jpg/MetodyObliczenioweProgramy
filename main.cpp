#include <iostream>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <vector>
#include <string>

template <typename T>
T f(T x) { return std::cos(x); }

template <typename T>
T df_exact(T x) { return -std::sin(x); }

template <typename T>
struct Results {
    T h;
    T err_2p_start, err_3p_start;
    T err_2p_mid,   err_3p_mid;
    T err_2p_end,   err_3p_end;
};

template <typename T>
void run_analysis(const std::string& filename) {
    std::ofstream file(filename);
    file << "h,2p_start,3p_start,2p_mid,3p_mid,2p_end,3p_end\n";

    const T pi = std::acos(static_cast<T>(-1.0));
    const T x_start = 0.0;
    const T x_mid = pi / 4.0;
    const T x_end = pi / 2.0;

    for (int i = 0; i <= 16; ++i) {
        T h = std::pow(static_cast<T>(10.0), static_cast<T>(-i));

        // Exact values
        T d_start = df_exact(x_start);
        T d_mid   = df_exact(x_mid);
        T d_end   = df_exact(x_end);

        // Forward/Backward 2-point (O(h))
        T fd2_start = (f(x_start + h) - f(x_start)) / h;
        T bd2_end   = (f(x_end) - f(x_end - h)) / h;
        T cd2_mid   = (f(x_mid + h) - f(x_mid - h)) / (2.0 * h); // Central is O(h^2)

        // 3-point (O(h^2))
        T fd3_start = (-3.0*f(x_start) + 4.0*f(x_start + h) - f(x_start + 2.0*h)) / (2.0 * h);
        T bd3_end   = (3.0*f(x_end) - 4.0*f(x_end - h) + f(x_end - 2.0*h)) / (2.0 * h);

        file << std::scientific << std::setprecision(18)
             << h << ","
             << std::abs(fd2_start - d_start) << ","
             << std::abs(fd3_start - d_start) << ","
             << std::abs(cd2_mid - d_mid) << "," // Note: Central is 2-point but O(h^2)
             << std::abs(cd2_mid - d_mid) << "," // For symmetry in output
             << std::abs(bd2_end - d_end) << ","
             << std::abs(bd3_end - d_end) << "\n";
    }
    file.close();
}

int main() {
    run_analysis<double>("results_double.csv");
    run_analysis<long double>("results_long_double.csv");
    std::cout << "Obliczenia zakonczone. Dane zapisane do plikow CSV." << std::endl;
    return 0;
}