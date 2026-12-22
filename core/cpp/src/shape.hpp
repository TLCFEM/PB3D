#pragma once
//
//  shape.hpp -- element interpolation.
//
//  The original SHAPESF/SHAPES fill large 12x5 and 6x9 arrays with a handful of
//  non-zero entries each; here each family is one vector per Gauss point and the
//  zero entries simply never get written.
//
#include <array>
#include <cmath>

namespace pb3d {

    using Vec12 = std::array<double, 12>;

    /// Beam interpolation at one Gauss point of an element of length L.
    ///   n0,n1 : axial displacement and its derivative
    ///   m0,m1,m2 : bending about z (w, w', w'')
    ///   l0,l1,l2 : bending about y (v, v', v'')
    ///   k0,k1 : torsion
    struct FrameShape {
        Vec12 n0{}, n1{}, m0{}, m1{}, m2{}, l0{}, l1{}, l2{}, k0{}, k1{};
    };

    inline FrameShape frame_shape(double xi, double L) {
        FrameShape s;
        const double X = (1.0 + xi) * L / 2.0;
        const double X1 = X / L;
        const double X2 = X1 * X1;
        const double X3 = X2 * X1;
        const double iL = 1.0 / L;
        const double iL2 = iL * iL;

        // bending, w(X)
        s.m0[1] = 1.0 - 3.0 * X2 + 2.0 * X3;
        s.m0[2] = X * (1.0 - 2.0 * X1 + X2);
        s.m0[7] = 3.0 * X2 - 2.0 * X3;
        s.m0[8] = X * (X2 - X1);
        // w'(X)
        s.m1[1] = -6.0 * X1 * iL + 6.0 * X2 * iL;
        s.m1[2] = 1.0 - 4.0 * X1 + 3.0 * X2;
        s.m1[7] = 6.0 * X1 * iL - 6.0 * X2 * iL;
        s.m1[8] = 3.0 * X2 - 2.0 * X1;
        // w''(X)
        s.m2[1] = -6.0 * iL2 + 12.0 * X1 * iL2;
        s.m2[2] = -4.0 * iL + 6.0 * X1 * iL;
        s.m2[7] = 6.0 * iL2 - 12.0 * X1 * iL2;
        s.m2[8] = 6.0 * X1 * iL - 2.0 * iL;

        // bending, v(X) -- same polynomials, different degrees of freedom
        s.l0[3] = s.m0[1];
        s.l0[4] = s.m0[2];
        s.l0[9] = s.m0[7];
        s.l0[10] = s.m0[8];
        s.l1[3] = s.m1[1];
        s.l1[4] = s.m1[2];
        s.l1[9] = s.m1[7];
        s.l1[10] = s.m1[8];
        s.l2[3] = s.m2[1];
        s.l2[4] = s.m2[2];
        s.l2[9] = s.m2[7];
        s.l2[10] = s.m2[8];

        // axial
        s.n0[0] = 1.0 - X1;
        s.n0[6] = X1;
        s.n1[0] = -iL;
        s.n1[6] = iL;

        // torsion
        s.k0[5] = 1.0 - X1;
        s.k0[11] = X1;
        s.k1[5] = -iL;
        s.k1[11] = iL;

        return s;
    }

    /// Nail interpolation on the reference interval [-1,1] (original SHAPES).
    struct WallShape {
        std::array<double, 6> n0{}, n1{}, m0{}, m1{}, m2{};
    };

    inline WallShape wall_shape(double X, double L) {
        WallShape s;
        const double X2 = X * X;
        const double X3 = X2 * X;
        // bending (drift) and its derivatives
        s.m0[0] = (2.0 - 3.0 * X + X3) / 4.0;
        s.m0[1] = (1.0 - X - X2 + X3) * (L / 8.0);
        s.m0[3] = (2.0 + 3.0 * X - X3) / 4.0;
        s.m0[4] = (-1.0 - X + X2 + X3) * (L / 8.0);
        s.m1[0] = (-3.0 + 3.0 * X2) * 2.0 / (4.0 * L);
        s.m1[1] = (-1.0 - 2.0 * X + 3.0 * X2) / 4.0;
        s.m1[3] = (3.0 - 3.0 * X2) * 2.0 / (4.0 * L);
        s.m1[4] = (-1.0 + 2.0 * X + 3.0 * X2) / 4.0;
        s.m2[0] = 6.0 * X / (L * L);
        s.m2[1] = (-2.0 + 6.0 * X) / (2.0 * L);
        s.m2[3] = -6.0 * X / (L * L);
        s.m2[4] = (2.0 + 6.0 * X) / (2.0 * L);
        // axial
        s.n0[2] = (2.0 - 3.0 * X + X3) / 4.0;
        s.n0[5] = (2.0 + 3.0 * X - X3) / 4.0;
        s.n1[2] = (-3.0 + 3.0 * X2) / (2.0 * L);
        s.n1[5] = (3.0 - 3.0 * X2) / (2.0 * L);
        return s;
    }

    /// Nail embedment law (original PSUP).  D0 is an in/out argument.
    struct Embedment {
        double p{0}, dpdw{0}, d0{0};
    };

    inline Embedment psup(double d0, double w0, double p0, double w, double q0, double q1, double q4, double xk, double dmax, double sdf, double pmax) {
        Embedment r{d0, 0.0, d0};
        const double dy = q0 / (xk - q1);
        const double alf = (d0 > dy) ? std::pow(dy / d0, sdf) : 1.0;

        if(w < d0) {
            r.p = 0.0;
            r.dpdw = 0.0;
        } // gap, no contact
        if(w >= d0 && w <= w0) { // unloading
            r.p = p0 + xk * (w - w0);
            r.dpdw = xk;
            if(r.p < 0.0) {
                r.p = 0.0;
                r.dpdw = 0.0;
            }
        }
        if(w > d0 && w > w0) { // loading / reloading
            r.p = p0 + alf * xk * (w - w0);
            r.dpdw = alf * xk;
            r.d0 = w - r.p / xk;
            if(w <= dmax) {
                const double ex = std::exp(-xk * w / q0);
                const double pub = (q0 + q1 * w) * (1.0 - ex);
                if(r.p >= pub) {
                    r.p = pub;
                    r.dpdw = q1 * (1.0 - ex) + (q0 + q1 * w) * xk * ex / q0;
                    r.d0 = w - r.p / xk;
                }
            }
            if(w > dmax) {
                const double pub = pmax * std::exp(q4 * (w - dmax) * (w - dmax));
                if(r.p >= pub) {
                    r.p = pub;
                    r.dpdw = r.p * 2.0 * q4 * (w - dmax);
                    r.d0 = w - r.p / xk;
                }
            }
        }
        return r;
    }

    /// Bilinear steel with 0.1 % hardening (original STRESS).
    struct Stress {
        double s{0}, ds{0};
    };

    inline Stress stress(double st0, double ep0, double eps, double E, double sy) {
        Stress r{st0 + E * (eps - ep0), E};
        const double s1 = sy + 0.001 * E * eps;
        const double s2 = -sy + 0.001 * E * eps;
        if(r.s >= s1) {
            r.ds = 0.001 * E;
            r.s = s1;
        }
        if(r.s <= s2) {
            r.ds = 0.001 * E;
            r.s = s2;
        }
        return r;
    }

} // namespace pb3d
