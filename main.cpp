#include <cmath>
#include <iostream>

// TIP To <b>Run</b> code, press <shortcut actionId="Run"/> or click the <icon src="AllIcons.Actions.Execute"/> icon in the gutter.

long double function1_original(long double x) {
    long double tang = tanhl(x);

    return tang + 2.0L*(x - 1.0L);
}

long double function2_original(long double x) {

    long double sing =  sinhl(x);
    return sing + x/4.0L - 1.0L;
}
long double function1_phi(long double x) {
    long double tang = tanhl(x);

    return (2.0L - tang)/2.0L;
}
long double function2_phi(long double x) {

    long double sing =  sinhl(x);
    return 4.0L*sing - 4.0L;
}
long double function1_derivative(long double x) {
    long double cing = coshl(x);
    return (1.0L/(cing*cing)) + 2.0L;
}
long double function2_derivative(long double x) {
    long double cing = coshl(x);
    return cing + 1.0L/4.0L;
}
long double function2_phi2(long double x) {
    return asinhl(1.0L - x/4.0L);
}

long double calculatePicard(int maxIteration,
        long double (*function_phi)(long double),
        long double (*function_original)(long double),
        long double tolerance_Y,
        long double tolerance_X
        )
{
    long double x0 = 0.000001L;
    long double previous_x = x0;
    long double ex;
    long double iteration_count = 0;
    long double current_x = function_phi(x0);
    while (maxIteration-->0) {
        ex = fabsl(current_x - previous_x);
        if (fabsl(function_original(current_x)) <= tolerance_Y && ex <= tolerance_X ) {
            return current_x;
        }
        std::cout << "x: " << current_x
                  << " |f(x)|: " << fabsl(function_original(current_x))
                  << " error: " << ex
                  << std::endl;
        previous_x = current_x;
        current_x =function_phi(current_x);
        iteration_count++;
    }
    return current_x;
}

long double bisection(int maxIteration,
        long double (*function_original)(long double),
        long double tolerance_Y,
        long double tolerance_X,
        long double startA,
        long double startB) {
            long double approx = (startA + startB)/2;
            long double left_twix = function_original(startA);
            long double right_twix = function_original(approx);

            long double error_approx = (startB - startA)/2;
            if (maxIteration == 0 ) {
                return approx;
            }
            if (fabsl(error_approx) <= tolerance_X && fabsl(right_twix) <= tolerance_Y) {
                return approx;
            }
            std::cout << "range [" << startA << "," << startB << "] " <<
                               "x: " << approx
                      << " |f(x)|: " << fabsl(function_original(approx))
                      << " error: " << error_approx
                      << std::endl;

            if (std::signbit(left_twix) != std::signbit(right_twix)) {
                return bisection(maxIteration-1, function_original, tolerance_Y, tolerance_X,
                    startA, approx);
            }
            else {
                return bisection(maxIteration-1, function_original, tolerance_Y, tolerance_X,
                    approx, startB);
            }
}

long double newton(int maxIteration,
        long double (*function_original)(long double),
        long double(*function_derivative)(long double),
        long double tolerance_Y,
        long double tolerance_X) {
        long double x0 = 0.000001L;
        long double previous_x = x0;
        long double ex;
        long double iteration_count = 0;
        long double current_x = x0 - function_original(x0)/function_derivative(x0);

        while (maxIteration-->0) {
            ex = fabsl(current_x - previous_x);
            std::cout << "x: " << current_x
          << " |f(x)|: " << fabsl(function_original(current_x))
          << " error: " << ex
          << std::endl;
            if (fabsl(function_original(current_x)) <= tolerance_Y && ex <= tolerance_X ) {
                return current_x;
            }
            previous_x = current_x;
            current_x  = current_x - function_original(current_x)/function_derivative(current_x);
            iteration_count++;

        }

    return current_x;
}

long double sieczne(int maxIteration,
    long double (*function_original)(long double),
    long double tolerance_Y,
    long double tolerance_X)
{
    long double previous_x = 0.000001L;   // x_{n-1}
    long double current_x = 2.0005L;      // x_n

    while (maxIteration-- > 0) {
        long double f_prev = function_original(previous_x);
        long double f_curr = function_original(current_x);

        if (fabsl(f_curr - f_prev) < 1e-12L) {
            std::cerr << "Error: division by zero in secant!" << std::endl;
            return NAN;
        }

        long double next_x = current_x
            - f_curr * (current_x - previous_x) / (f_curr - f_prev);

        long double ex = fabsl(next_x - current_x);
        std::cout << "x: " << current_x
                  << " |f(x)|: " << fabsl(function_original(current_x))
                  << " error: " << ex
                  << std::endl;
        if (fabsl(f_curr) <= tolerance_Y && ex <= tolerance_X) {
            return current_x;
        }

        previous_x = current_x;
        current_x = next_x;


    }

    return current_x;
}
long double findDifferentSigns( long double maxIter,long double start, long double (*function)(long double))
{
    long double current_x_down = start;
    long double current_x_up = start;
    while(maxIter-- > 0) {
        if(function(current_x_up) * function(start) < 0) {

            return current_x_up;
        }
        else if(function(current_x_down) * function(start) < 0){
            return current_x_down;
        }
        current_x_down = current_x_down - 10;
        current_x_up = current_x_up + 10;
    }

    return NAN;
}
int main() {
    int maxIter = 50;
    long double tolX = 1e-10L;
    long double tolY = 1e-10L;
    long double startX1 = 0.01L;
    long double startX2 = 0.1L;
    long double end_bisection_1 = findDifferentSigns(100, startX1, function1_original);
    long double end_bisection_2 = findDifferentSigns(100, startX2, function2_original);
    if(end_bisection_1 < startX1){
        long double tmp = startX1;
        startX1 = end_bisection_1;
        end_bisection_1 = tmp;
    }
    if(end_bisection_2 < startX2){
        long double tmp = startX2;
        startX2 = end_bisection_2;
        end_bisection_2 = tmp;
    }
    std::cout << "================ FUNCTION 1 ================\n";

    std::cout << "\n--- PICARD ---\n";
    long double r1_picard = calculatePicard(maxIter, function1_phi, function1_original, tolY, tolX);
    std::cout << "Result: " << r1_picard << "\n";

    std::cout << "\n--- BISECTION ---\n";
    long double r1_bis = bisection(maxIter, function1_original, tolY, tolX, startX1, end_bisection_1);
    std::cout << "Result: " << r1_bis << "\n";

    std::cout << "\n--- NEWTON ---\n";
    long double r1_newton = newton(maxIter, function1_original, function1_derivative, tolY, tolX);
    std::cout << "Result: " << r1_newton << "\n";

    std::cout << "\n--- SECANT ---\n";
    long double r1_sec = sieczne(maxIter, function1_original, tolY, tolX);
    std::cout << "Result: " << r1_sec << "\n";


    std::cout << "\n\n================ FUNCTION 2 ================\n";

    std::cout << "\n--- PICARD ---\n";
    long double r2_picard = calculatePicard(maxIter, function2_phi, function2_original, tolY, tolX);
    std::cout << "Result: " << r2_picard << "\n";

    std::cout << "\n--- BISECTION ---\n";
    long double r2_bis = bisection(maxIter, function2_original, tolY, tolX, startX2, end_bisection_2);
    std::cout << "Result: " << r2_bis << "\n";

    std::cout << "\n--- PICARD  different phi---\n";
    long double r2_picard2 = calculatePicard(maxIter, function2_phi2, function2_original, tolY, tolX);
    std::cout << "Result: " << r2_picard2 << "\n";

    std::cout << "\n--- NEWTON ---\n";
    long double r2_newton = newton(maxIter, function2_original, function2_derivative, tolY, tolX);
    std::cout << "Result: " << r2_newton << "\n";

    std::cout << "\n--- SECANT ---\n";
    long double r2_sec = sieczne(maxIter, function2_original, tolY, tolX);
    std::cout << "Result: " << r2_sec << "\n";

    return 0;
}


