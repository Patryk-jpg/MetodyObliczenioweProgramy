#include <algorithm>
#include <cmath>
#include <iostream>
struct Result {

    long double x,y,z;
};
void solve(long double A[3][4], long double& dx, long double& dy,long double& dz)
{
    // eliminacja Gaussa
    for(int i=0;i<3;i++)
    {
        // dzielenie przez element diagonalny
        long double pivot = A[i][i];
        for(int j=i;j<4;j++)
            A[i][j] /= pivot;

        // zerowanie poniżej
        for(int k=i+1;k<3;k++)
        {
            long double factor = A[k][i];
            for(int j=i;j<4;j++)
                A[k][j] -= factor * A[i][j];
        }
    }

    // podstawianie wsteczne
    dz = A[2][3];
    dy = A[1][3] - A[1][2]*dz;
    dx = A[0][3] - A[0][1]*dy - A[0][2]*dz;
}


Result calculate_newton(Result result,
    long double (*f1)(long double, long double, long double),
    long double (*f2)(long double, long double, long double),
    long double (*f3)(long double, long double, long double),
    int maxIter,
    long double tolX,
    long double tolY

    ) {
    long double dx, dy, dz;

    long double A[3][4] = {
        {2.0L*result.x, 2.0L*result.y, 2.0L*result.z, -1.0L * f1(result.x,result.y,result.z)},
        {2.0L*result.x,   result.y,   0.0L, -1.0L *f2(result.x,result.y,result.z)},
        {  result.y,   result.x,   0.0L, -1.0L * f3(result.x,result.y,result.z)}
    };

    solve(A, dx, dy, dz);

    long double norm_err = std::max(fabsl(dx),fabsl(dy));
    norm_err = std::max(fabsl(dz),norm_err);
    result.x += dx;
    result.y += dy;
    result.z += dz;

    long double max_from_functions = std::max(fabsl(f1(result.x,result.y,result.z)), fabsl(f2(result.x,result.y,result.z)));
    max_from_functions = std::max(fabsl(f3(result.x,result.y,result.z)), max_from_functions);


    std::cout << "x: " << result.x << ", y: " << result.y << ", z: " << result.z
            << " |F|: " << max_from_functions
            << " error: " << norm_err
            << std::endl;


    if (fabsl(norm_err) < tolX) {
        return result;
    }
    if (maxIter <= 0) {
        return result;
    }
    if (fabsl(max_from_functions) < tolY ) {
        return result;
    }
    return calculate_newton(result,f1,f2,f3,maxIter - 1, tolX, tolY);

}
long double f1(long double x, long double y, long double z) {
    return powl(x,2.0L) + powl(y,2.0L) + powl(z,2.0L) - 4.0L;
}
long double f2(long double x, long double y, long double z) {
    return powl(x, 2.0L) + powl(y, 2.0L)/2.0L -1.0L;
}
long double f3(long double x, long double y, long double z) {
    return x*y - 1.0L/2.0L;
}

int main() {
    long double tolX = 1e-10L;
    long double tolY = 1e-10L;
    Result start = {1,1,1};
    std::cout << "\n--- NEWTON---\n";
    Result newton = calculate_newton(start, f1,f2,f3 ,100, tolX, tolY);
    std::cout << "Result: " << newton.x << ", " << newton.y << ", " <<newton.z << "\n";
    return 0;
    // TIP See CLion help at <a href="https://www.jetbrains.com/help/clion/">jetbrains.com/help/clion/</a>. Also, you can try interactive lessons for CLion by selecting 'Help | Learn IDE Features' from the main menu.
}


