//
//  wall.cpp -- the pseudo-nail wall sub-problem (original SHYSTW).
//
//  A 63-dof beam (20 elements, 3 dof per node) on two nonlinear embedment
//  layers.  Solved with a Newton loop and step halving, exactly like the
//  reference implementation, but the two-dozen hand-copied state arrays of the
//  original collapse into a single WallState that is copied as a whole.
//
#include "analysis.hpp"

#include <algorithm>
#include <cmath>

namespace pb3d {

    namespace {

        constexpr std::array<int, 2> ibeg{0, wall_nelem1};
        constexpr std::array<int, 2> ifin{wall_nelem1 - 1, wall_nelem - 1};

        struct Layer {
            double q0, q1, q4, xk, dmax, sdf, pmax;
        };

        void commit(WallState& st, const std::array<double, wall_neq>& x, const WallState::Grid& d0p, const WallState::Grid& d0n, const WallState::Grid& p0p, const WallState::Grid& p0n, const WallState::Grid& w0p, const WallState::Grid& w0n, const WallState::Field& s0, const WallState::Field& eps0) {
            st.x = x;
            st.d0p = d0p;
            st.d0n = d0n;
            st.p0p = p0p;
            st.p0n = p0n;
            st.w0p = w0p;
            st.w0n = w0n;
            st.s0 = s0;
            st.eps0 = eps0;
        }

    } // namespace

    WallResult solve_wall(WallState& st, const WallCtx& ctx, const WallType& wt, double a00, double a11, int idmg) {
        std::array<int, wall_nelem> idisp{};
        for(int j = wall_nelem1; j < wall_nelem; ++j) idisp[j] = 1;

        std::array<double, wall_ny> B{};
        for(int i = 0; i < wall_ny; ++i) B[i] = wt.D * std::sqrt(1.0 - ctx.egyw[i] * ctx.egyw[i]);

        std::array<Layer, 2> lay{{
            {wt.q0p, wt.q1p, wt.q4p, wt.xkp, wt.dmaxp, wt.sdfp, wt.pmaxp},
            {wt.q0n, wt.q1n, wt.q4n, wt.xkn, wt.dmaxn, wt.sdfn, wt.pmaxn},
        }};
        if(idmg == 2)
            for(auto& l : lay) l.sdf = 0.0;
        if(idmg == 1)
            for(auto& l : lay) l.sdf = 1.0;

        double A0 = a00;
        double AA = a11;
        int nde = 0;

        for(;;) { // label 600: restart from the committed state
            std::array<double, wall_neq> X0 = st.x;
            for(int i = 0; i <= wall_nelem; ++i) X0[i * 3] += (AA - A0) / 2.0;

            WallState::Grid d0p{}, d0n{}, p0p{}, p0n{}, w0p{}, w0n{}, p0{}, dpdw0{}, sw0{};
            WallState::Field s0{}, eps0{}, dsde0{};
            Vec rm = Vec::Zero(wall_neq), rmpr = Vec::Zero(wall_neq), x0pr = Vec::Zero(wall_neq);

            int niter = 0;
            int kniter = 0;
            bool failed = false;
            bool converged = false;

            while(!failed && !converged) { // label 700: Newton iteration
                // ---- constitutive update, always from the committed state
                d0p = st.d0p;
                d0n = st.d0n;
                p0p = st.p0p;
                p0n = st.p0n;
                w0p = st.w0p;
                w0n = st.w0n;
                s0 = st.s0;
                eps0 = st.eps0;

                for(int jl = 0; jl < 2; ++jl) {
                    for(int ie = ibeg[jl]; ie <= ifin[jl]; ++ie) {
                        std::array<double, 6> xe{};
                        for(int i = 0; i < 6; ++i) xe[i] = X0[ie * 3 + i];
                        for(int ix = 0; ix < wall_nx; ++ix) {
                            double W = 0.0, eps1 = 0.0, eps2 = 0.0;
                            for(int k = 0; k < 6; ++k) {
                                W += ctx.m0[jl][k][ix] * xe[k];
                                eps1 += ctx.n1[jl][k][ix] * xe[k];
                                eps2 += ctx.m2[jl][k][ix] * xe[k];
                            }
                            const double wt_rel = (idisp[ie] == 0) ? W : W - AA;
                            const bool pos = wt_rel >= 0.0;
                            sw0[ie][ix] = pos ? 1.0 : -1.0;
                            const auto e = psup(pos ? st.d0p[ie][ix] : st.d0n[ie][ix], pos ? st.w0p[ie][ix] : st.w0n[ie][ix], pos ? st.p0p[ie][ix] : st.p0n[ie][ix], std::abs(wt_rel), lay[jl].q0, lay[jl].q1, lay[jl].q4, lay[jl].xk, lay[jl].dmax, lay[jl].sdf, lay[jl].pmax);
                            if(pos) {
                                d0p[ie][ix] = e.d0;
                                p0p[ie][ix] = e.p;
                                w0p[ie][ix] = std::abs(wt_rel);
                            }
                            else {
                                d0n[ie][ix] = e.d0;
                                p0n[ie][ix] = e.p;
                                w0n[ie][ix] = std::abs(wt_rel);
                            }
                            p0[ie][ix] = e.p;
                            dpdw0[ie][ix] = e.dpdw;
                            for(int iy = 0; iy < wall_ny; ++iy) {
                                const double Y = ctx.egyw[iy] * wt.D / 2.0;
                                const double eps = eps1 - Y * eps2;
                                const auto sr = stress(st.s0[ie][ix][iy], st.eps0[ie][ix][iy], eps, wt.E, wt.Sy);
                                s0[ie][ix][iy] = sr.s;
                                eps0[ie][ix][iy] = eps;
                                dsde0[ie][ix][iy] = sr.ds;
                            }
                        }
                    }
                }

                // ---- tangent stiffness and residual
                Mat C = Mat::Zero(wall_neq, wall_neq);
                std::array<double, wall_neq> psi{};
                for(int jl = 0; jl < 2; ++jl) {
                    for(int ie = ibeg[jl]; ie <= ifin[jl]; ++ie) {
                        for(int i = 0; i < 6; ++i) {
                            for(int j = 0; j <= i; ++j) {
                                double ce = 0.0;
                                for(int ix = 0; ix < wall_nx; ++ix) {
                                    ce += ctx.hgxw[ix] * dpdw0[ie][ix] * ctx.m0[jl][i][ix] * ctx.m0[jl][j][ix] * ctx.delta[jl] / 2.0;
                                    for(int iy = 0; iy < wall_ny; ++iy) {
                                        const double Y = ctx.egyw[iy] * wt.D / 2.0;
                                        const double fac1 = ctx.n1[jl][j][ix] - Y * ctx.m2[jl][j][ix];
                                        const double fac2 = ctx.n1[jl][i][ix] - Y * ctx.m2[jl][i][ix];
                                        ce += ctx.hgxw[ix] * ctx.hgyw[iy] * (dsde0[ie][ix][iy] * fac1 * fac2 * B[iy]) * (ctx.delta[jl] * wt.D) / 4.0;
                                    }
                                }
                                const int gi = ie * 3 + i;
                                const int gj = ie * 3 + j;
                                C(gi, gj) += ce;
                                if(i != j) C(gj, gi) += ce;
                            }
                            double psie = 0.0;
                            for(int ix = 0; ix < wall_nx; ++ix) {
                                psie += ctx.hgxw[ix] * p0[ie][ix] * sw0[ie][ix] * ctx.m0[jl][i][ix] * ctx.delta[jl] / 2.0;
                                for(int iy = 0; iy < wall_ny; ++iy) {
                                    const double Y = ctx.egyw[iy] * wt.D / 2.0;
                                    const double fac2 = ctx.n1[jl][i][ix] - Y * ctx.m2[jl][i][ix];
                                    psie += ctx.hgxw[ix] * ctx.hgyw[iy] * s0[ie][ix][iy] * fac2 * B[iy] * (ctx.delta[jl] * wt.D) / 4.0;
                                }
                            }
                            psi[ie * 3 + i] += psie;
                        }
                    }
                }

                for(int i = 0; i < wall_neq; ++i) rm[i] = -psi[i];

                // ---- single support: axial dof of the first node
                {
                    constexpr int k = 2;
                    for(int i = 0; i < wall_neq; ++i) {
                        if(i == k) continue;
                        rm[i] += C(i, k) * X0[k];
                        C(i, k) = 0.0;
                        C(k, i) = 0.0;
                    }
                    C(k, k) = 1.0;
                    rm[k] = -X0[k];
                }

                if(kniter != 0) {
                    // label 1133: convergence on the residual and the drift increment
                    double dpsi = 0.0, dx = 0.0;
                    for(int i = 0; i < wall_neq; ++i) dpsi += std::pow(rm[i] - rmpr[i], 2);
                    for(int ie = 0; ie < wall_nelem; ++ie) dx += std::pow(x0pr[ie * 3] - X0[ie * 3], 2);
                    if(std::sqrt(dpsi) <= 1.0e-6 && std::sqrt(dx) <= 1.0e-6) {
                        converged = true;
                        break;
                    }
                }
                rmpr = rm;
                for(int i = 0; i < wall_neq; ++i) x0pr[i] = X0[i];

                Eigen::LLT<Mat> llt(C);
                if(llt.info() != Eigen::Success) { // label 1170
                    failed = true;
                    break;
                }
                rm = llt.solve(rm);
                for(int i = 0; i < wall_neq; ++i) X0[i] += rm[i];
                ++niter;
                kniter = 1;
                if(niter == 50) {
                    failed = true;
                    break;
                }
            }

            if(failed) { // halve the drift step and restart
                AA = (A0 + AA) / 2.0;
                if(++nde > 10) return {0.0, false};
                continue;
            }

            commit(st, X0, d0p, d0n, p0p, p0n, w0p, w0n, s0, eps0);

            if(AA == a11) {
                double fy = 0.0;
                for(int ie = ibeg[0]; ie <= ifin[0]; ++ie)
                    for(int ix = 0; ix < wall_nx; ++ix)
                        if(idisp[ie] == 0) fy += ctx.hgxw[ix] * p0[ie][ix] * sw0[ie][ix] * ctx.delta[0] / 2.0;
                return {fy, true};
            }
            A0 = AA;
            AA = a11;
            nde = 0;
        }
    }

} // namespace pb3d
