#include <cmath>
#include <iomanip>
#include <iostream>
#include <list>
#include <string>
#include <vector>


void decompose(std::vector<std::vector<double>> &A, std::vector<int> &perm, int n)
{
     perm.resize(n);
     for (int i = 0; i < n; i++)
         perm[i] = i;
     for (int k = 0; k < n; k++)
     {

         int max_idx = k;
         double max_val = std::fabs(A[perm[k]][k]);
         if (max_val <= 0) {
             for (int i = k + 1; i < n; i++)
             {
                 double cur_val = std::fabs(A[perm[i]][k]);
                 if (cur_val > max_val)
                 {
                     max_val = cur_val;
                     max_idx = i;
                 }
             }
         }

         if (max_val <= 0)
             throw std::runtime_error("Macierz jest osobliwa lub bliska osobliwej!");



         std::swap(perm[k], perm[max_idx]);


         double pivot = A[perm[k]][k];
         for (int i = k + 1; i < n; i++)
         {

              double factor = A[perm[i]][k] / pivot;
             A[perm[i]][k] = factor;

              for (int j = k + 1; j < n; j++)
                 A[perm[i]][j] -= factor * A[perm[k]][j];
         }
     }
}


void lu_solve(const std::vector<std::vector<double>>& A,
              const std::vector<int>& perm,
              const std::vector<double>& b,
              std::vector<double>& x,
              int n)
{
    std::vector<double> y(n);


    for (int i = 0; i < n; i++)
    {
        double sum = b[perm[i]];
        for (int j = 0; j < i; j++)
            sum -= A[perm[i]][j] * y[j];
        y[i] = sum;
     }


    x.resize(n);
    for (int i = n - 1; i >= 0; i--)
    {
        double sum = y[i];
        for (int j = i + 1; j < n; j++)
            sum -= A[perm[i]][j] * x[j];
        x[i] = sum / A[perm[i]][i];
    }
}
void print_matrix(const std::vector<std::vector<double>>& A,
                  const std::string& name, int n)
{
    std::cout << name << ":\n";
    for (int i = 0; i < n; i++)
    {
        std::cout << "  [";
        for (int j = 0; j < n; j++)
            std::cout << std::setw(10) << std::fixed << std::setprecision(4) << A[i][j];
        std::cout << " ]\n";
    }
}

void print_vector(const std::vector<double>& v,
                  const std::string& name, int n)
{
    std::cout << name << ": [";
    for (int i = 0; i < n; i++)
        std::cout << std::setw(10) << std::fixed << std::setprecision(6) << v[i];
    std::cout << " ]\n";
}

void print_perm(const std::vector<int>& perm, int n)
{
    std::cout << "perm: [";
    for (int i = 0; i < n; i++)
        std::cout << std::setw(3) << perm[i];
    std::cout << " ]\n";
}


int main()
{
    int n = 5;
    std::vector<std::vector<double>> A = {
        {  5,  4, 3,  2, 1 },
        {  10,  8,  7,  6,5 },
        { -1,  2,  -3, 4,-5 },
        {6,5,-4,3,-2},
        {  1,  2,3,  4, 5 }
    };
    std::vector<double> b = {
        37,
         99,
        -9,
       12,
        53,
    };

     std::cout << "   Dekompozycja LU z częściowym pivotingiem\n";
    std::cout << "   (wariant z tablicą indeksów)\n";
    std::cout << "============================================\n\n";

     print_matrix(A, "Macierz A (oryginalna)", n);
    print_vector(b, "Wektor b", n);
    std::cout << "\n";

     std::vector<std::vector<double>> LU = A;
    std::vector<int> perm;

     try {
        decompose(LU, perm, n);
    }
    catch (const std::runtime_error& e) {
        std::cerr << "Błąd: " << e.what() << "\n";
        return 1;
    }

    std::cout << "--- Wyniki dekompozycji LU ---\n";
    print_perm(perm, n);
    print_matrix(LU, "Macierz LU (L poniżej dg., U powyżej dg. włącznie)", n);

     std::vector<std::vector<double>> L(n, std::vector<double>(n, 0.0));
    std::vector<std::vector<double>> U(n, std::vector<double>(n, 0.0));
    for (int i = 0; i < n; i++)
    {
        L[i][i] = 1.0;
        for (int j = 0; j < i; j++)
            L[i][j] = LU[perm[i]][j];
        for (int j = i; j < n; j++)
            U[i][j] = LU[perm[i]][j];
    }

    std::cout << "\n";
    print_matrix(L, "Macierz L", n);
    print_matrix(U, "Macierz U", n);

     std::vector<double> x;
    lu_solve(LU, perm, b, x, n);
    std::cout<< "Rozwiązanie\n";
    for (int ab = 0; ab < x.size(); ab++) {

        std::cout << "x" <<ab+1<<" :"<< x[ab] << "\n";

    }



    return 0;
}
