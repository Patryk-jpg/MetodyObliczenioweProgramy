#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
using namespace std;


long double f(long double x) {
    if (fabsl(x) < 1e-2L) {  // małe x -> rozwinięcie Taylora do x^8
        long double x2 = x*x;
        long double x4 = x2*x2;
        long double x6 = x4*x2;
        long double x8 = x4*x4;
        return 1.0L / (1.0L + x2/20.0L + x4/840.0L + x6/60480.0L + x8/2177280.0L);
    } else {
        return pow(x,3) / (6.0L * (sinh(x) - x));
    }
}
// TIP To <b>Run</b> code, press <shortcut actionId="Run"/> or click the <icon src="AllIcons.Actions.Execute"/> icon in the gutter.
int main() {
    // file pointer

    std::ifstream plik("dane.txt");
    std::ofstream out("wyniki.txt");

    long double log10x, x, fx;

    while (plik >> log10x >> x >> fx) {

        long double f_approx = f(x);

        long double err = f_approx - fx;
        long double relative_err = fabsl(err / fx);

        out << std::scientific << std::setprecision(20) << log10x << " " << relative_err << "\n";

    }
    return 0;
}

