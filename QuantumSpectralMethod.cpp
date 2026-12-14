#include <iostream>
#include <cmath>
#include <fstream>
#include <iomanip>

using namespace std;

// LAPACK eigenvalue solver prototype. See the following for more information:
// LAPACK DSYEV_ routine: https://www.netlib.org/lapack/explore-html-3.6.1/d2/d8a/
// group__double_s_yeigen_ga442c43fca5493590f8f26cf42fed4044.html

extern "C" void dsyev_(char* jobz, char* uplo, int* n, double* a,
                      int* lda, double* w, double* work, int* lwork, int* info);

// Physical constants
const double HBAR = 1.054571817e-34;  // ℏ in J⋅s
const double M_ELECTRON = 9.1093837015e-31;  // electron mass in kg
const double L = 1e-9;  // well width in meters

class QuantumWell {
private:
    int numel;  // Matrix dimension
    double* H;  // Hamiltonian matrix
    double* eigenvalues;
    double* work;
    double dx;  // Integration step
    double x_min, x_max;  // Extended domain for decay observation

    // Boole's rule coefficients
    // For more information about Boole's rule, visit the following:
    // Ubale, P. V. “Numerical Solution of Boole’s Rule in Numerical Integration by Using General Quadrature Formula,”
    // The Bulletin of Society for Mathematical Services and Standards, vol. 2, pp. 1-4 (2012),
    // https://www.researchgate.net/publication/289643150	
    // _Numerical_Solution_of_Boole's_Rule_in_Numerical_Integration_by_Using_General_Quadrature_Formula
    // /fulltext/5690ca2308aec14fa558c4e1/Numerical-Solution-of-Booles-Rule-in-Numerical-Integration-
    // by-Using-General-Quadrature-Formula.pdf

    const double BOOLE_COEFF[5] = {7.0, 32.0, 12.0, 32.0, 7.0};

public:
    QuantumWell(int n) : numel(n) {
        x_min = -2*L;  // Extended domain to see decay
        x_max = 4*L;   // Extended domain to see decay
        H = new double[numel * numel];
        eigenvalues = new double[numel];
        dx = (x_max - x_min) / (numel - 1);

        buildHamiltonian();
    }

    ~QuantumWell() {
        delete[] H;
        delete[] eigenvalues;
        delete[] work;
    }

    // Modified V-shaped potential centered at x=L
    double V(double x) {
        return 1e-8 * abs(x - L);  // Centered at x=L
    }

    void buildHamiltonian() {
        // Build kinetic energy (diagonal) terms
        for(int i = 0; i < numel; i++) {
            for(int j = 0; j < numel; j++) {
                if(i == j) {
                    H[i*numel + j] = (HBAR*HBAR*i*i*M_PI*M_PI)/(2.0*M_ELECTRON*4.0*L*L);
                } else {
                    H[i*numel + j] = 0.0;
                }
            }
        }

        // Add potential energy terms using Boole's rule
        computePotentialMatrix();
    }

    void computePotentialMatrix() {
        for(int i = 1; i < numel; i++) {  // Start from 1 to avoid zero mode
            for(int j = 1; j < numel; j++) {
                double integral = 0.0;
                for(int k = 0; k < numel-4; k += 4) {
                    double x = x_min + k * dx;
                    double sum = 0.0;
                    for(int m = 0; m < 5; m++) {
                        double xm = x + m * dx;
                        // Modified basis functions for extended domain
                        double phi_i = sin(i*M_PI*(xm-x_min)/(x_max-x_min));
                        double phi_j = sin(j*M_PI*(xm-x_min)/(x_max-x_min));
                        sum += BOOLE_COEFF[m] * phi_i * V(xm) * phi_j;
                    }
                    integral += sum;
                }
                integral *= (2.0/45.0) * dx;
                H[i*numel + j] += integral/(x_max-x_min);
            }
        }
    }

    void solve() {
        char jobz = 'V';
        char uplo = 'U';
        int lwork = -1;
        int info;

        // Workspace query
        double worksize;
        dsyev_(&jobz, &uplo, &numel, H, &numel, eigenvalues,
               &worksize, &lwork, &info);

        lwork = (int)worksize;
        work = new double[lwork];

        // Actual computation
        dsyev_(&jobz, &uplo, &numel, H, &numel, eigenvalues,
               work, &lwork, &info);

        if(info != 0) {
            cout << "LAPACK error: " << info << endl;
        }
    }

    void outputResults() {
        ofstream outfile("quantum_results.txt");

        // Output eigenvalues (skipping the zero mode)
        outfile << "Eigenvalues (Energy levels):" << endl;
        for(int i = 1; i < 6; i++) {  // Output first 5 non-zero states
		outfile << scientific << setprecision(10)
                   << eigenvalues[i] << " NaN" << " NaN"
                   << " NaN" << " NaN" << " NaN" << endl;
        }

        // Output wavefunctions including decay regions
        const int points = 2000;  // Increased points for better resolution
        double dx_fine = (x_max - x_min)/points;

        for(int x_idx = 0; x_idx < points; x_idx++) {
            double x = x_min + x_idx * dx_fine;
            outfile << x;

            // Calculate first 5 non-zero wavefunctions
            for(int n = 1; n < 6; n++) {
                double psi = 0.0;
                for(int i = 1; i < numel; i++) {
                    psi += H[n*numel + i] *
                          sin(i*M_PI*(x-x_min)/(x_max-x_min));
                }
                outfile << " " << psi;
            }
            outfile << endl;
        }
        outfile.close();
    }
};

int main() {
    // Use 250 basis functions as suggested
    QuantumWell qw(250);
    qw.solve();
    qw.outputResults();

    return 0;
}
