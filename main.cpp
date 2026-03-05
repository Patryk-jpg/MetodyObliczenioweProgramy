#include <iostream>
#include <iomanip>
#include <limits>


void zadanie1() {
    double eps_double = 1.0;
    float eps_float = 1.0f;
    long double eps_long = 1.0L;
    int t = 0;
    while (1.0 + (eps_double / 2.0) > 1.0) {
        eps_double /= 2.0;
        t ++;
    }
    printf("double: %d\n ", t);
    std::cout   << std::scientific << std::setprecision(100) << eps_double << std::endl;

    t = 0;
    while (1.0f + (eps_float / 2.0f) > 1.0f) {
        eps_float /= 2.0f;
        t ++;
    }
    printf("float: %d\n", t);
    std::cout<< std::scientific << std::setprecision(100) << eps_float << std::endl;
    t = 0;
    while (1.0L + (eps_long /2.0L) > 1.0L) {
        eps_long /= 2.0L;
        t ++;
    }
    printf("long: %d\n", t);
    std::cout <<std::scientific << std::setprecision(100) << eps_long << std::endl;
}

int main() {
    zadanie1();

    return 0;
}
