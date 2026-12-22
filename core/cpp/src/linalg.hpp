#pragma once
//
//  linalg.hpp -- Eigen aliases and Gauss-Legendre quadrature.
//
//  The solver uses Eigen for dense symmetric matrices, vectors and Cholesky
//  factorisation.  The wall sub-problem is a small dense 63x63 matrix, so the
//  same Eigen::LLT path is used there as well.
//
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <Eigen/SparseCholesky>
#include <cmath>
#include <numbers>
#include <vector>

namespace pb3d {

    using Mat = Eigen::MatrixXd;
    using Vec = Eigen::VectorXd;

    /// Gauss-Legendre nodes/weights, ordered from +x to -x like the hard-coded
    /// tables in the original GAUSS subroutine.  Newton iteration on P_n.
    struct Quadrature {
        std::vector<double> x, w;
        [[nodiscard]] int size() const { return static_cast<int>(x.size()); }
    };

    inline Quadrature gauss_legendre(int n) {
        Quadrature q;
        q.x.resize(n);
        q.w.resize(n);
        for(int i = 0; i < n; ++i) {
            double x = std::cos(std::numbers::pi * (i + 0.75) / (n + 0.5));
            double dp = 0.0;
            for(int iter = 0; iter < 100; ++iter) {
                double p0 = 1.0, p1 = x;
                for(int k = 2; k <= n; ++k) {
                    const double p2 = ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k;
                    p0 = p1;
                    p1 = p2;
                }
                dp = n * (x * p1 - p0) / (x * x - 1.0);
                const double dx = p1 / dp;
                x -= dx;
                if(std::abs(dx) < 1.0e-16) break;
            }
            double p0 = 1.0, p1 = x;
            for(int k = 2; k <= n; ++k) {
                const double p2 = ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k;
                p0 = p1;
                p1 = p2;
            }
            dp = n * (x * p1 - p0) / (x * x - 1.0);
            q.x[i] = x;
            q.w[i] = 2.0 / ((1.0 - x * x) * dp * dp);
        }
        return q;
    }

} // namespace pb3d
