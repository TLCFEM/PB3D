//
//  analysis.cpp -- model setup, assembly and the implicit time stepping loop.
//
#include "analysis.hpp"

#include "format.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <format>
#include <iostream>
#include <iterator>
#include <numeric>
#include <ranges>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace pb3d {

    namespace {

        double norm(const Vec& v) {
            return v.norm();
        }

    } // namespace

    // ---------------------------------------------------------------------------
    Analysis::Analysis(Model model)
        : m_{std::move(model)} {
        plot_.open("PB3D-PLOT.OUT");
        check_.open("PB3D-CHECK.OUT");
        wallfile_.open("PB3D-WALLS.OUT");
        dsp_.open("PB3D-DSP.OUT");
        if(m_.ndyn == 1) acc_.open("PB3D-ACC.OUT");
        for(auto* f : {&plot_, &check_, &wallfile_, &dsp_, &acc_})
            if(!f->is_open()) throw std::runtime_error("cannot open output file");
    }

    // ---------------------------------------------------------------------------
    void Analysis::setup() {
        const auto qx = gauss_legendre(m_.ngxf);
        const auto qy = gauss_legendre(m_.ngyf);
        const auto qz = gauss_legendre(m_.ngzf);
        egxf_.assign(qx.x.begin(), qx.x.end());
        hgxf_.assign(qx.w.begin(), qx.w.end());
        egyf_.assign(qy.x.begin(), qy.x.end());
        hgyf_.assign(qy.w.begin(), qy.w.end());
        egzf_.assign(qz.x.begin(), qz.x.end());
        hgzf_.assign(qz.w.begin(), qz.w.end());

        const auto wx = gauss_legendre(wall_nx);
        const auto wy = gauss_legendre(wall_ny);
        egxw_.assign(wx.x.begin(), wx.x.end());
        hgxw_.assign(wx.w.begin(), wx.w.end());
        egyw_.assign(wy.x.begin(), wy.x.end());
        hgyw_.assign(wy.w.begin(), wy.w.end());

        neq_ = static_cast<int>(m_.nodes.size()) * 6;
        if(m_.nodes.size() > 1000) throw std::runtime_error("max. total number of nodes exceeds 1000");
        if(m_.members.size() + m_.walls.size() > 1000)
            throw std::runtime_error("max. total number of elements exceeds 1000");
        if(m_.walls.size() > 100) throw std::runtime_error("max. total number of shear walls exceeds 100");

        // check file preamble
        check_ << std::format("{}\n", chars(m_.title, 100));
        check_ << "***************************************\n\n";

        for(auto* m : {&a_, &a0_, &ac_, &at_, &af_, &amass_}) m->setZero(neq_, neq_);
        for(auto* v : {&x_, &xp_, &vp_, &acp_, &psi_, &psiv_, &rmu_, &rmup_, &ra_, &rfix_, &rc2_, &r0_})
            v->setZero(neq_);

        setup_members();
        setup_walls();
        setup_mass();
        setup_supports();
        setup_loading();

        build_frame_stiffness();
        at_.setZero(); // built during the first iteration of every step

        for(auto& w : wstate_) {
            w.drift = 0.0;
            w.force = 0.0;
            w.damage = 0;
        }
        wtrial_ = wstate_;
    }

    // ---------------------------------------------------------------------------
    void Analysis::setup_members() {
        const int nf = static_cast<int>(m_.members.size());
        len_.assign(nf, 0.0);
        em_.assign(nf, 0.0);
        gm_.assign(nf, 0.0);
        bm_.assign(nf, 0.0);
        hm_.assign(nf, 0.0);
        matid_.assign(nf, 1);
        ietyp_.assign(nf, 1);
        mtf_.assign(nf, 0);
        ief1_.assign(nf, 0);
        ief2_.assign(nf, 0);
        atr_.resize(nf);
        torsion_.resize(nf);
        nn_.assign(static_cast<std::size_t>(nf) * m_.ngxf * m_.ngyf * m_.ngzf * 12, 0.0);
        member_psi_.resize(nf);

#ifdef _OPENMP
        const std::size_t member_work =
            static_cast<std::size_t>(nf) * m_.ngxf * m_.ngyf * m_.ngzf;
        const int member_threads = std::min(nf, omp_get_max_threads());
#pragma omp parallel for schedule(static) num_threads(member_threads) if(member_threads > 1 && member_work > 2000)
#endif
        for(int jf = 0; jf < nf; ++jf) {
            const auto& mb = m_.members[jf];
            const int sec = mb.section - 1;
            ief1_[jf] = mb.n1;
            ief2_[jf] = mb.n2;
            ietyp_[jf] = mb.type;
            mtf_[jf] = sec;
            em_[jf] = m_.sections[sec].E;
            gm_[jf] = m_.sections[sec].G;
            bm_[jf] = m_.sections[sec].b;
            hm_[jf] = m_.sections[sec].h;
            matid_[jf] = m_.sections[sec].mat_id;

            const auto& a = m_.nodes[mb.n1 - 1];
            const auto& b = m_.nodes[mb.n2 - 1];
            const double dx = b.x - a.x, dy = b.y - a.y, dz = b.z - a.z;
            const double L = std::sqrt(dx * dx + dy * dy + dz * dz);
            len_[jf] = L;

            auto& A = atr_[jf];
            A = {};
            if(std::abs(dx) > 1.0 || std::abs(dy) > 1.0) { // non-vertical member
                const double cl = dx / L, cm = dy / L, cn = dz / L;
                const double dlm = std::sqrt(cl * cl + cm * cm);
                A[0][0] = cl;
                A[0][1] = cm;
                A[0][2] = cn;
                A[1][0] = -cm / dlm;
                A[1][1] = cl / dlm;
                A[2][3] = -cn * cl / dlm;
                A[2][4] = -cn * cm / dlm;
                A[2][5] = dlm;
                A[3][0] = -cn * cl / dlm;
                A[3][1] = -cn * cm / dlm;
                A[3][2] = dlm;
                A[4][3] = cm / dlm;
                A[4][4] = -cl / dlm;
                A[5][3] = cl;
                A[5][4] = cm;
                A[5][5] = cn;
            }
            else { // vertical member
                A[0][2] = 1.0;
                A[1][1] = 1.0;
                A[2][3] = -1.0;
                A[3][0] = -1.0;
                A[4][4] = -1.0;
                A[5][5] = 1.0;
            }
            for(int i = 0; i < 6; ++i)
                for(int j = 0; j < 6; ++j) A[i + 6][j + 6] = A[i][j];

            torsion_[jf].resize(m_.ngxf);
            for(int ix = 0; ix < m_.ngxf; ++ix) {
                const auto s = frame_shape(egxf_[ix], L);
                std::array<double, 12> v{};
                std::array<double, 12> a1{}, a2{}, a3{};
                for(int d = 0; d < 12; ++d)
                    for(int k = 0; k < 12; ++k) {
                        v[d] += A[k][d] * s.k1[k];
                        a1[d] += A[k][d] * s.n1[k];
                        a2[d] += A[k][d] * s.m2[k];
                        a3[d] += A[k][d] * s.l2[k];
                    }
                torsion_[jf][ix] = v;
                for(int iy = 0; iy < m_.ngyf; ++iy) {
                    const double Y = hm_[jf] * egyf_[iy] / 2.0;
                    for(int iz = 0; iz < m_.ngzf; ++iz) {
                        const double Z = bm_[jf] * egzf_[iz] / 2.0;
                        for(int d = 0; d < 12; ++d) {
                            const double bend = a1[d] - Y * a2[d] - Z * a3[d];
                            if(ietyp_[jf] == 1) nn(jf, ix, iy, iz, d) = bend;
                            if(ietyp_[jf] == 2) nn(jf, ix, iy, iz, d) = a1[d];
                            if(std::abs(dz) >= 2000.0) nn(jf, ix, iy, iz, d) = bend; // wall posts
                        }
                    }
                }
            }
        }
    }

    // ---------------------------------------------------------------------------
    void Analysis::setup_walls() {
        const int nw = static_cast<int>(m_.walls.size());
        wctx_.resize(nw);
        wstate_.assign(nw, WallState{});
        fsw0_.assign(nw, 0.0);
        dfsw0_.assign(nw, 0.0);
        wall_force_.assign(nw, 0.0);
        wall_stiff_.assign(nw, 0.0);

        check_ << "\n INDIVIDUAL SHEAR WALL INITIAL STIFFNESS:\n";

#ifdef _OPENMP
        const int wall_threads = std::min(nw, omp_get_max_threads());
#pragma omp parallel for schedule(dynamic) num_threads(wall_threads) if(wall_threads > 1)
#endif
        for(int kc = 0; kc < nw; ++kc) {
            const auto& w = m_.walls[kc];
            const auto& wt = m_.wall_types[w.type - 1];
            auto& c = wctx_[kc];
            c.delta[0] = (wt.L - wt.ttc) / wall_nelem1;
            c.delta[1] = wt.ttc / (wall_nelem - wall_nelem1);
            for(int jl = 0; jl < 2; ++jl)
                for(int ix = 0; ix < wall_nx; ++ix) {
                    const auto s = wall_shape(egxw_[ix], c.delta[jl]);
                    for(int k = 0; k < 6; ++k) {
                        c.m0[jl][k][ix] = s.m0[k];
                        c.n1[jl][k][ix] = s.n1[k];
                        c.m2[jl][k][ix] = s.m2[k];
                    }
                }
            for(int i = 0; i < wall_nx; ++i) c.hgxw[i] = hgxw_[i];
            for(int i = 0; i < wall_ny; ++i) {
                c.egyw[i] = egyw_[i];
                c.hgyw[i] = hgyw_[i];
            }

            // unit drift to obtain the initial (secant) stiffness
            wstate_[kc] = WallState{};
            const auto r = solve_wall(wstate_[kc], c, wt, 0.0, 1.0, 0);
            fsw0_[kc] = r.force;
            dfsw0_[kc] = r.force;
            wstate_[kc] = WallState{};
            wstate_[kc].stiff = dfsw0_[kc];
        }
        for(int kc = 0; kc < nw; ++kc)
            check_ << std::format(" WALL No.={} INITIAL STIFFENESS={}\n", fi(kc + 1, 3), fe(dfsw0_[kc], 12, 4));
    }

    // ---------------------------------------------------------------------------
    void Analysis::setup_mass() {
        if(m_.ndyn != 1) return;

        double total = 0.0;
        for(auto& ms : m_.masses) {
            ms.m *= 1.0e-6;
            total += ms.m;
        }

        const double omega = 2.0 * std::numbers::pi / m_.period;
        freq_ = omega / (2.0 * std::numbers::pi);
        period_ = 1.0 / freq_;
        damp_m_ = 1.5 * (m_.damp / 100.0) * omega;
        damp_k_ = 0.5 * (m_.damp / 100.0) / omega;

        const auto block = std::format(
            "\n FUNDAMENTAL FREQUENCY = {}(Hz)\n FUNDAMENTAL PERIOD = {} (seconds)\n"
            " DAMPING RATIO = {} % \n\n",
            ff(freq_, 12, 3), ff(period_, 12, 3), ff(m_.damp, 12, 1)
        );
        std::cout << block;
        check_ << block;

        rfix_.setZero();
        for(const auto& ms : m_.masses) rfix_[(ms.node - 1) * 6 + 2] -= ms.m * ga_;

        for(const auto& ms : m_.masses) {
            const int i1 = (ms.node - 1) * 6;
            amass_(i1, i1) += ms.m;
            amass_(i1 + 1, i1 + 1) += ms.m;
        }
    }

    // ---------------------------------------------------------------------------
    void Analysis::setup_supports() {
        // nothing to derive: supports are applied directly to the system
    }

    // ---------------------------------------------------------------------------
    void Analysis::setup_loading() {
        if(m_.ndyn == 0) {
            nsteps_ = static_cast<int>(m_.factor.size());
            if(m_.nload == 1)
                for(const auto& f : m_.force_control) {
                    const int i = (f.node - 1) * 6;
                    r0_[i] += f.px;
                    r0_[i + 1] += f.py;
                }
            return;
        }

        // ---- dynamics: read, scale and resample the accelerograms
        std::vector<double> ax, ay;
        double dt0 = 0.0;
        int nsteps = 0;
        for(int k = 0; k < 2; ++k) {
            const bool used = (k == 0) ? m_.iaccx != 0 : m_.iaccy != 0;
            const auto& rec = (k == 0) ? m_.accx : m_.accy;
            if(!used) continue;
            if(nsteps == 0) {
                nsteps = static_cast<int>(rec.a.size());
                dt0 = rec.dt;
            }
            else if(static_cast<int>(rec.a.size()) != nsteps || rec.dt != dt0) {
                std::cout << "\n ACCELEROGRAMS DO NOT SHARE EITHER THE\n NUMBER OF STEPS OR THE TIME STEP!\n";
            }
        }
        if(nsteps == 0) throw std::runtime_error("no accelerogram selected");

        ax.assign(nsteps, 0.0);
        ay.assign(nsteps, 0.0);
        for(int i = 0; i < nsteps; ++i) {
            if(m_.iaccx != 0) ax[i] = m_.accx.a[i] * m_.faa;
            if(m_.iaccy != 0) ay[i] = m_.accy.a[i] * m_.faa;
        }

        double difam = 0.0;
        for(int k = 0; k < 2; ++k) {
            const auto& a = (k == 0) ? ax : ay;
            const bool used = (k == 0) ? m_.iaccx != 0 : m_.iaccy != 0;
            if(!used) continue;
            double pk = 0.0, dmax = 0.0;
            for(int i = 0; i < nsteps; ++i) {
                pk = std::max(pk, std::abs(a[i]));
                if(i > 0) dmax = std::max(dmax, std::abs(a[i] - a[i - 1]));
            }
            difam = std::max(difam, dmax);
            if(k == 0)
                std::cout << std::format("\n PEAK X-ACCELERATION ={} (g)\n", fe(pk, 12, 4));
            else
                std::cout << std::format(" PEAK Y-ACCELERATION ={} (g)\n\n", fe(pk, 12, 4));
        }

        for(auto& v : ax) v *= ga_;
        for(auto& v : ay) v *= ga_;

        std::cout << std::format(" MAX ACC STEP SIZE = {} (g)\n", fe(difam, 12, 4));

        double astep = 0.2 * ga_;
        for(;;) {
            tim_.clear();
            adx_.clear();
            ady_.clear();
            bool overflow = false;
            for(int i = 0; i < nsteps && !overflow; ++i) {
                double nx = 0.0, ny = 0.0;
                if(i == 0) {
                    if(m_.iaccx != 0) nx = std::abs(ax[0]) / astep;
                    if(m_.iaccy != 0) ny = std::abs(ay[0]) / astep;
                }
                else {
                    if(m_.iaccx != 0) nx = std::abs(ax[i] - ax[i - 1]) / astep;
                    if(m_.iaccy != 0) ny = std::abs(ay[i] - ay[i - 1]) / astep;
                }
                int n = static_cast<int>(nx);
                if(static_cast<int>(ny) > n) n = static_cast<int>(ny);
                ++n;
                for(int j = 1; j <= n; ++j) {
                    if(static_cast<int>(tim_.size()) >= 10000) {
                        overflow = true;
                        break;
                    }
                    tim_.push_back(i * dt0 + (j * dt0) / n);
                    if(i == 0) {
                        adx_.push_back(m_.iaccx != 0 ? ax[0] * j / n : 0.0);
                        ady_.push_back(m_.iaccy != 0 ? ay[0] * j / n : 0.0);
                    }
                    else {
                        adx_.push_back(m_.iaccx != 0 ? ax[i - 1] + (ax[i] - ax[i - 1]) * j / n : 0.0);
                        ady_.push_back(m_.iaccy != 0 ? ay[i - 1] + (ay[i] - ay[i - 1]) * j / n : 0.0);
                    }
                }
            }
            if(!overflow) break;
            std::cout << "\n RESULTING NUMBER OF POINTS IN THE\n MODIFIED ACCELEROGRAMS EXCEEDS 10000!\n"
                         " INCREASE THE LARGEST ALLOWED ACCELERATION STEP\n"
                         "\n ENTER NEW LARGEST ALLOWED ACC STEP (g)\n";
            double v = 0.0;
            std::cin >> v;
            astep = v * ga_;
        }

        nsteps_ = static_cast<int>(tim_.size());
        std::cout << std::format(
            "\n NUMBER OF STEPS IN ORIGINAL ACCELEROGRAMS ={}\n"
            " NUMBER OF STEPS IN MODIFIED ACCELEROGRAMS ={}\n\n",
            fi(nsteps, 6), fi(nsteps_, 6)
        );
    }

    // ---------------------------------------------------------------------------
    void Analysis::build_frame_stiffness() {
        const int nf = static_cast<int>(m_.members.size());
        std::vector<std::array<double, 144>> cf_all(static_cast<std::size_t>(nf));
#ifdef _OPENMP
        const std::size_t member_work =
            static_cast<std::size_t>(nf) * m_.ngxf * m_.ngyf * m_.ngzf;
        const int member_threads = std::min(nf, omp_get_max_threads());
#pragma omp parallel for schedule(static) num_threads(member_threads) if(member_threads > 1 && member_work > 2000)
#endif
        for(int jf = 0; jf < nf; ++jf) {
            const double L = len_[jf], bb = bm_[jf], hh = hm_[jf], e = em_[jf];
            std::array<double, 144> cf{};
            if(ietyp_[jf] == 1)
                for(int ix = 0; ix < m_.ngxf; ++ix) {
                    const auto& v = torsion_[jf][ix];
                    const double w = gm_[jf] * hgxf_[ix] * L / 2.0;
                    for(int i = 0; i < 12; ++i)
                        for(int j = 0; j < 12; ++j) cf[i * 12 + j] += w * v[i] * v[j];
                }
            for(int ix = 0; ix < m_.ngxf; ++ix)
                for(int iy = 0; iy < m_.ngyf; ++iy)
                    for(int iz = 0; iz < m_.ngzf; ++iz) {
                        const double w = hgxf_[ix] * hgyf_[iy] * hgzf_[iz] * L * bb * hh / 8.0;
                        for(int i = 0; i < 12; ++i)
                            for(int j = 0; j < 12; ++j)
                                cf[i * 12 + j] += e * w * nn(jf, ix, iy, iz, i) * nn(jf, ix, iy, iz, j);
                    }
            for(auto& v : cf)
                if(std::abs(v) <= 1.0e-5) v = 0.0;
            cf_all[jf] = cf;
        }

        // Scatter in the original member order so floating-point summation is
        // unchanged when the element stiffnesses are assembled in parallel.
        for(int jf = 0; jf < nf; ++jf) {
            const auto& cf = cf_all[jf];
            for(int i = 0; i < 12; ++i)
                for(int j = 0; j < 12; ++j) {
                    const int gi = ((i < 6) ? ief1_[jf] : ief2_[jf]) - 1;
                    const int gj = ((j < 6) ? ief1_[jf] : ief2_[jf]) - 1;
                    af_(gi * 6 + i % 6, gj * 6 + j % 6) += cf[i * 12 + j];
                }
        }
    }

    // ---------------------------------------------------------------------------
    void Analysis::member_residual(int jf, std::array<double, 12>& psie) const {
        psie = {};
        std::array<double, 12> xe{};
        const int n1 = ief1_[jf], n2 = ief2_[jf];
        for(int i = 0; i < 6; ++i) {
            xe[i] = x_[(n1 - 1) * 6 + i];
            xe[i + 6] = x_[(n2 - 1) * 6 + i];
        }
        const double L = len_[jf], bb = bm_[jf], hh = hm_[jf], e = em_[jf];

        if(ietyp_[jf] == 1)
            for(int ix = 0; ix < m_.ngxf; ++ix) {
                const auto& v = torsion_[jf][ix];
                double xmt = 0.0;
                for(int k = 0; k < 12; ++k) xmt += v[k] * xe[k];
                const double w = gm_[jf] * hgxf_[ix] * L / 2.0;
                for(int i = 0; i < 12; ++i) psie[i] += w * v[i] * xmt;
            }

        for(int ix = 0; ix < m_.ngxf; ++ix)
            for(int iy = 0; iy < m_.ngyf; ++iy)
                for(int iz = 0; iz < m_.ngzf; ++iz) {
                    double eps = 0.0;
                    for(int k = 0; k < 12; ++k) eps += nn(jf, ix, iy, iz, k) * xe[k];
                    const double s = e * eps;
                    const double w = hgxf_[ix] * hgyf_[iy] * hgzf_[iz] * L * bb * hh / 8.0;
                    for(int i = 0; i < 12; ++i) psie[i] += s * nn(jf, ix, iy, iz, i) * w;
                }
    }

    // ---------------------------------------------------------------------------
    void Analysis::wall_contribution(int kc, int niter, double& fw, double& dfw) {
        const auto& w = m_.walls[kc];
        const auto& wt = m_.wall_types[w.type - 1];
        auto& committed = wstate_[kc];
        auto& trial = wtrial_[kc];

        const int dir = (w.orient == 1) ? 0 : 1;
        const int gi = (w.n1 - 1) * 6 + dir;
        const int gj = (w.n2 - 1) * 6 + dir;
        const double dspw = x_[gi] - x_[gj];

        fw = 0.0;
        dfw = 0.0;
        trial = committed;

        if(committed.damage == 1) {
            // wall already failed: no stiffness, no force
            fw = 0.0;
            dfw = 0.0;
        }
        else if(niter == 0) {
            fw = committed.force;
            dfw = committed.stiff;
        }
        else if(std::abs(dspw) >= wt.drift_cap && std::abs(committed.drift) < wt.drift_cap) {
            trial.damage = 1; // failure criterion exceeded during this step
        }
        else {
            const auto r = solve_wall(trial, wctx_[kc], wt, committed.drift, dspw, committed.damage);
            fw = r.force;
            const double denom = dspw - committed.drift;
            dfw = (fw - committed.force) / denom;
            if(std::abs(denom) < 1.0e-6) {
                fw = committed.force;
                dfw = committed.stiff;
            }
        }
        trial.drift = dspw;
        trial.force = fw;
        trial.stiff = dfw;
    }

    void Analysis::apply_wall_contribution(int kc, double fw, double dfw) {
        const auto& w = m_.walls[kc];
        const int dir = (w.orient == 1) ? 0 : 1;
        const int gi = (w.n1 - 1) * 6 + dir;
        const int gj = (w.n2 - 1) * 6 + dir;

        // the wall only couples the drift degree of freedom of its two nodes
        psi_[gi] += fw;
        psi_[gj] -= fw;
        rc2_[gi] += fw;
        rc2_[gj] -= fw;
        a_(gi, gi) += dfw;
        a_(gj, gj) += dfw;
        a_(gi, gj) -= dfw;
        a_(gj, gi) -= dfw;
    }

    // ---------------------------------------------------------------------------
    void Analysis::apply_bcs() {
        struct BC {
            int dof;
            double value;
        };
        std::vector<BC> bcs;

        if(m_.ndyn == 0 && m_.nload == 0)
            for(const auto& d : m_.disp_control) bcs.push_back({(d.node - 1) * 6 + d.dir - 1, d.value * fact_});

        for(const auto& s : m_.supports) {
            int k = 0;
            for(int i = 0; i < 6; ++i) {
                if(s.dof[i] == 0) continue;
                bcs.push_back({(s.node - 1) * 6 + s.dof[i] - 1, s.value[k++]});
            }
        }

        // first pass: move the prescribed values to the right-hand side, then
        // strike the row and column out of the matrix
        for(const auto& b : bcs) {
            const double d = b.value - x_[b.dof];
            Vec row = a_.row(b.dof).transpose();
            row[b.dof] = 0.0;
            psi_ -= d * row;
            a_.row(b.dof).setZero();
            a_.col(b.dof).setZero();
            a_(b.dof, b.dof) = 1.0;
        }
        // second pass: the constrained rows now carry the increment directly
        for(const auto& b : bcs) psi_[b.dof] = b.value - x_[b.dof];
    }

    // ---------------------------------------------------------------------------
    void Analysis::build(int /*ns*/, int /*ndet*/, int niter) {
        const bool dyn = m_.ndyn == 1;

        if(dyn) {
            ac_ = damp_m_ * amass_ + damp_k_ * at_;
            a0_ = (4.0 / (dt_ * dt_)) * amass_ + (2.0 / dt_) * ac_;
        }

        a_ = af_;
        psi_.setZero();
        rc2_.setZero();

        const int nf = static_cast<int>(m_.members.size());
#ifdef _OPENMP
        const std::size_t member_work =
            static_cast<std::size_t>(nf) * m_.ngxf * m_.ngyf * m_.ngzf;
        const int member_threads = std::min(nf, omp_get_max_threads());
#pragma omp parallel for schedule(static) num_threads(member_threads) if(member_threads > 1 && member_work > 2000)
#endif
        for(int jf = 0; jf < nf; ++jf) member_residual(jf, member_psi_[jf]);
        for(int jf = 0; jf < nf; ++jf) {
            const auto& psie = member_psi_[jf];
            const int n1 = ief1_[jf], n2 = ief2_[jf];
            for(int i = 0; i < 12; ++i) {
                const int gi = ((i < 6) ? n1 : n2) - 1;
                psi_[gi * 6 + i % 6] += psie[i];
                rc2_[gi * 6 + i % 6] += psie[i];
            }
        }

        const int nw = static_cast<int>(m_.walls.size());
#ifdef _OPENMP
        const int wall_threads = std::min(nw, omp_get_max_threads());
#pragma omp parallel for schedule(dynamic) num_threads(wall_threads) if(wall_threads > 1 && niter > 0)
#endif
        for(int kc = 0; kc < nw; ++kc)
            wall_contribution(kc, niter, wall_force_[kc], wall_stiff_[kc]);
        for(int kc = 0; kc < nw; ++kc)
            apply_wall_contribution(kc, wall_force_[kc], wall_stiff_[kc]);

        if(dyn) at_ = a_;

        if(!dyn) {
            psi_ -= r0_ * fact_;
        }
        else {
            rmu_ = a0_ * x_;
            const Vec v1 = (4.0 / (dt_ * dt_)) * xp_ + (4.0 / dt_) * vp_ + acp_;
            const Vec v2 = (2.0 / dt_) * xp_ + vp_;
            rmup_ = amass_ * v1 + ac_ * v2;
            ra_.setZero();
            for(const auto& ms : m_.masses) {
                ra_[(ms.node - 1) * 6] += ms.m * axx_;
                ra_[(ms.node - 1) * 6 + 1] += ms.m * ayy_;
            }
            for(int i = 0; i < neq_; ++i) {
                const double f = rmu_[i] + ra_[i] - rmup_[i] - rfix_[i];
                psi_[i] += f;
                rc2_[i] += f;
            }
            a_ += a0_;
        }

        psi_ = -psi_;

        apply_bcs();

        psiv_ = psi_;
        if(neq_ <= 500) {
            Eigen::LLT<Mat> llt(a_);
            factored_ = (llt.info() == Eigen::Success);
            if(factored_) psi_ = llt.solve(psiv_);
        }
        else {
            Eigen::SparseMatrix<double> sp = a_.sparseView();
            sp.makeCompressed();
            Eigen::SimplicialLLT<Eigen::SparseMatrix<double>> llt(sp);
            factored_ = (llt.info() == Eigen::Success);
            if(factored_) psi_ = llt.solve(psiv_);
        }
    }

    // ---------------------------------------------------------------------------
    bool Analysis::iterate(int ns, int ndet) {
        for(int niter = 0;; ++niter) {
            build(ns, ndet, niter);
            if(!factored_) return false;

            psi1_ = norm(psiv_);
            psi2_ = norm(psi_);
            psu_ = psi1_ * psi2_;
            if(ndet == 0 && niter == 0) {
                psi0_ = psi1_;
                psi20_ = psi2_;
                psu0_ = psu_;
            }

            const bool kc1 = psi1_ < m_.tol[3];
            const bool kc2 = psi2_ < m_.tol[4];
            const bool kc3 = psu_ < m_.tol[5];
            report_iteration(ns, ndet, niter, kc1, kc2, kc3);
            niter_last_ = niter;
            kc1_ = kc1;
            kc2_ = kc2;
            kc3_ = kc3;
            if(kc1 || kc2 || kc3) return true;

            x_ += psi_;
            if(niter + 1 > 10) return false; // max. equilibrium iterations
        }
    }

    // ---------------------------------------------------------------------------
    void Analysis::begin_step(int ns) {
        ndett_ = 0;
        if(m_.ndyn == 0) {
            fact_ = m_.factor[ns - 1];
        }
        else {
            axx_ = adx_[ns - 1];
            ayy_ = ady_[ns - 1];
            dt1_ = (ns == 1) ? tim_[0] : tim_[ns - 1] - tim_[ns - 2];
            dt_ = dt1_;
        }
    }

    void Analysis::split_step() {
        if(m_.ndyn == 0) {
            fact_ = (fact_ + fact0_) / 2.0;
        }
        else {
            dt_ /= 2.0;
            axx_ = (axx_ + axx0_) / 2.0;
            ayy_ = (ayy_ + ayy0_) / 2.0;
        }
    }

    bool Analysis::target_reached(int ns) const {
        if(m_.ndyn == 0) return fact_ == m_.factor[ns - 1];
        return axx_ == adx_[ns - 1] && ayy_ == ady_[ns - 1];
    }

    void Analysis::finalize_step() {
        if(m_.ndyn == 1) {
            acp_ = (x_ - vp_ * dt_ - xp_) * (4.0 / (dt_ * dt_)) - acp_;
            vp_ = (x_ - xp_) * (2.0 / dt_) - vp_;
        }
        xp_ = x_;

        for(int kc = 0; kc < static_cast<int>(m_.walls.size()); ++kc) wstate_[kc] = wtrial_[kc];
    }

    // ---------------------------------------------------------------------------
    void Analysis::run() {
        write_banner();
        const auto t0 = std::chrono::steady_clock::now();

        setup();
        write_headers();

        const char* kind = "Earthquake";
        if(m_.ndyn == 0)
            kind = (m_.nload == 0) ? "Statics, Displacement Control" : "Statics, Load Control";
        std::cout << std::format(
            "\n ***STARTS SOLUTION:\n LOAD HISTORY HAS {} STEPS ({})\n", fi(nsteps_, 6), kind
        );

        for(int ns = 1; ns <= nsteps_; ++ns) {
            begin_step(ns);
            bool done = false;
            while(!done) {
                int ndet = 0;
                bool converged = false;
                while(!converged) {
                    x_ = xp_;
                    converged = iterate(ns, ndet);
                    if(converged) break;
                    if(++ndet > 10) {
                        std::cout << std::format(
                            "\n AT STEP {}:\n NO SOLUTION HAS BEEN ACHIEVED AFTER {} SPLITS\n"
                            " *** PROGRAM STOPS ***\n\n",
                            fi(ns, 5), fi(ndet - 1, 2)
                        );
                        return;
                    }
                    split_step();
                }

                finalize_step();

                if(!target_reached(ns)) {
                    // Intermediate convergence: the reference snaps the load factor /
                    // ground acceleration to the step target, snapshots the result
                    // once and finishes the step without retrying the remainder.
                    ++ndett_;
                    if(m_.ndyn == 0) {
                        fact0_ = fact_;
                        fact_ = m_.factor[ns - 1];
                    }
                    else {
                        axx0_ = axx_;
                        axx_ = adx_[ns - 1];
                        ayy0_ = ayy_;
                        ayy_ = ady_[ns - 1];
                    }
                    tconv_ = (m_.ndyn == 1) ? tim_[ns - 1] : 0.0;
                    out(ns, tconv_);
                    // The static branch of the reference falls through both IFs at
                    // label 465, so it emits the same snapshot a second time.
                    if(m_.ndyn == 0) out(ns, tconv_);
                    write_wall_row(ns);
                    done = true;
                    continue;
                }

                report_finished(ns, niter_last_, kc1_, kc2_, kc3_);
                tconv_ = (m_.ndyn == 1) ? tim_[ns - 1] : 0.0;
                out(ns, tconv_);
                write_wall_row(ns);
                if(m_.ndyn == 0) fact0_ = fact_;
                else {
                    axx0_ = axx_;
                    ayy0_ = ayy_;
                }
                done = true;
            }
        }

        const double minutes = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() / 60.0 / 4.0;
        check_ << std::format("\n\nTIME OF CPU OPERATION WAS {}  MINUTES.\n", ff(minutes, 9, 2));
    }

    // ---------------------------------------------------------------------------
    void Analysis::write_banner() {
        std::cout << "\n\n"
                     "    *************************************************\n"
                     "    *                                               *\n"
                     "    *                PB3D (V1.2)                    *\n"
                     "    *                                               *\n"
                     "    *      DYNAMIC SIMULATION OF TIMBER BUILDINGS   *\n"
                     "    *                                               *\n"
                     "    *                                               *\n"
                     "    *          Department of Wood Science           *\n"
                     "    *        University of British Columbia         *\n"
                     "    *             Vancouver, Canada                 *\n"
                     "    *                                               *\n"
                     "    *************************************************\n\n";
        std::cout << std::format("\n PROBLEM TITLE:  {}\n", chars(m_.title, 100));
    }

    // ---------------------------------------------------------------------------
    void Analysis::write_headers() {
        const int njo = static_cast<int>(m_.nodes.size());

        plot_ << std::format("{}\n", fi(njo, 12));
        for(int i = 0; i < njo; ++i)
            plot_ << std::format(
                "{}{}{}{}\n", fi(i + 1, 12), ld(m_.nodes[i].x), ld(m_.nodes[i].y), ld(m_.nodes[i].z)
            );
        plot_ << std::format("{}\n", fi(static_cast<long long>(m_.members.size()), 12));
        for(const auto& mb : m_.members)
            plot_ << std::format("{}{}{}\n", fi(mb.n1, 12), fi(mb.n2, 12), fi(mb.type, 12));
        plot_ << std::format("{}\n", fi(static_cast<long long>(m_.walls.size()), 12));
        for(const auto& w : m_.walls)
            plot_ << std::format("{}{}{}\n", fi(w.n1, 12), fi(w.n2, 12), fi(w.orient, 12));
        plot_ << std::format("{}\n", fi(nsteps_, 12));

        // displacement history header
        std::string head = " *TIME HISTORY OF DISP* ";
        std::string names = " NS/TIME RXT(kN) RYT(kN) RZT(kN) ";
        std::string zeros;
        for(int i = 0; i < njo; ++i) {
            head += chars(" NODE", 8) + fi(i + 1, 4);
            names += chars(" UX(mm)", 8) + chars(" UY(mm)", 8);
            zeros += ff(0.0, 5, 1) + ff(0.0, 5, 1);
        }
        dsp_ << std::format("{}\n{}\n", head, names);
        dsp_ << std::format(
            "{}{}{}{}\n", ff(0.0, 5, 1), ff(0.0, 5, 1), ff(0.0, 5, 1), zeros
        );

        if(m_.ndyn == 1) {
            std::string h2 = " *TIME HISTORY OF ACC* ";
            std::string n2 = " NS/TIME RXT(kN) RYT(kN) RZT(kN) ";
            for(int i = 0; i < njo; ++i) {
                h2 += chars(" NODE", 8) + fi(i + 1, 4);
                n2 += chars(" AccX(g)", 8) + chars(" AccY(g)", 8);
            }
            acc_ << std::format("{}\n{}\n", h2, n2);
            acc_ << std::format(
                "{}{}{}{}\n", ff(0.0, 5, 1), ff(0.0, 5, 1), ff(0.0, 5, 1), zeros
            );
        }

        // wall load-drift header
        std::string w1 = " WALL_NO:";
        std::string w2 = " NS/TIME ";
        for(int i = 0; i < static_cast<int>(m_.walls.size()); ++i) {
            w1 += fi(i + 1, 4) + fi(i + 1, 4) + fi(i + 1, 4);
            w2 += "  " + chars("mm", 8) + "  " + chars("KN", 8) + "  " + chars("DMG", 8);
        }
        wallfile_ << std::format("{}\n{}\n", w1, w2);
    }

    // ---------------------------------------------------------------------------
    void Analysis::report_iteration(int ns, int ndet, int niter, bool kc1, bool kc2, bool kc3) const {
        (void)kc1;
        (void)kc2;
        (void)kc3;
        std::cout << std::format(
            "\n STEP={} INTERMEDIATE CONVERGENCES={}\n"
            " CURRENT INTERMEDIATE SPLITS= {} ITER= {}\n"
            " PSI1={} PSI2={} PSU={}\n",
            fi(ns, 5), fi(ndett_, 3), fi(ndet, 2), fi(niter, 2), fe(psi1_, 12, 5), fe(psi2_, 12, 5),
            fe(psu_, 12, 5)
        );
    }

    void Analysis::report_finished(int ns, int niter, bool kc1, bool kc2, bool kc3) const {
        std::cout << std::format(
            "\n **** FINISHED STEP ={} :\n"
            " CONVERGED AFTER{} INTERMEDIATE CONVERGENCES\n"
            " ITERATIONS DURING LAST INTERMEDIATE CONVERGENCE={}\n"
            " KCF={} KCX={} KCU={}\n\n\n",
            fi(ns, 5), fi(ndett_, 3), fi(niter, 3), fi(kc1, 2), fi(kc2, 2), fi(kc3, 2)
        );
    }

    // ---------------------------------------------------------------------------
    void Analysis::out(int ns, double t) {
        const bool dyn = m_.ndyn == 1;
        const int njo = static_cast<int>(m_.nodes.size());

        // ---- convergence summary and nodal displacements (unit 3)
        if(dyn)
            check_ << std::format("\n STEP={}  TIME={}\n", fi(ns, 4), ff(t, 10, 4));
        else
            check_ << std::format("\n STEP={}\n", fi(ns, 4));

        check_ << std::format(
            "\n CONVERGENCE DATA:\n PSI(initial) ={} PSI(converged) ={}"
            "\n PSI2(initial)={} PSI2(converged)={}\n PSU(initial) ={} PSU(converged) ={}\n",
            fe(psi0_, 11, 3), fe(psi1_, 11, 3), fe(psi20_, 11, 3), fe(psi2_, 11, 3),
            fe(psu0_, 11, 3), fe(psu_, 11, 3)
        );

        check_ << "\n NODE       DX             DY             DZ\n\n";
        {
            double wx = x_[0], wy = x_[1], wz = x_[2];
            if(std::abs(wx) < 1.0e-10) wx = 0.0;
            if(std::abs(wy) < 1.0e-10) wy = 0.0;
            if(std::abs(wz) < 1.0e-10) wz = 0.0;
            check_ << std::format(
                "{}{}{}{}\n", fi(1, 4), fe(wx, 12, 4), fe(wy, 12, 4), fe(wz, 12, 4)
            );
        }

        // ---- reactions
        check_ << "\n SUPPORT\n  NODE    RX         RY         RZ\n\n";
        double rxt = 0.0, ryt = 0.0, rzt = 0.0;
        for(const auto& s : m_.supports) {
            std::array<double, 6> rea{};
            for(int i = 0; i < 6; ++i) {
                rea[i] = rc2_[(s.node - 1) * 6 + i];
                if(std::abs(rea[i]) < 1.0e-10) rea[i] = 0.0;
            }
            const bool wanted = std::ranges::find(m_.base_shear_nodes, s.node) != m_.base_shear_nodes.end();
            if(wanted) {
                rxt += rea[0];
                ryt += rea[1];
                rzt += rea[2];
                check_ << std::format(
                    "{}{}{}{}\n", fi(s.node, 4), fe(rea[0], 12, 4), fe(rea[1], 12, 4), fe(rea[2], 12, 4)
                );
            }
        }
        if(std::abs(rxt) < 1.0e-10) rxt = 0.0;
        if(std::abs(ryt) < 1.0e-10) ryt = 0.0;
        if(std::abs(rzt) < 1.0e-10) rzt = 0.0;

        // ---- response histories
        std::string row = std::format(
            "{}{}{}{}",
            dyn ? ff(t, 8, 3) : fi(ns, 5), ff(rxt, 12, 4), ff(ryt, 12, 4), ff(rzt, 12, 4)
        );
        for(int i = 0; i < njo; ++i) {
            double ux = x_[i * 6], uy = x_[i * 6 + 1];
            if(std::abs(ux) < 1.0e-6) ux = 0.0;
            if(std::abs(uy) < 1.0e-6) uy = 0.0;
            std::format_to(std::back_inserter(row), "{}{}", ff(ux, 10, 3), ff(uy, 10, 3));
        }
        dsp_ << row << '\n';

        if(dyn) {
            std::string arow = std::format(
                "{}{}{}{}", ff(t, 8, 3), ff(rxt, 12, 4), ff(ryt, 12, 4), ff(rzt, 12, 4)
            );
            for(int i = 0; i < njo; ++i) {
                double acx = acp_[i * 6] / ga_ + axx_ / ga_;
                double acy = acp_[i * 6 + 1] / ga_ + ayy_ / ga_;
                if(std::abs(acx) < 1.0e-6) acx = 0.0;
                if(std::abs(acy) < 1.0e-6) acy = 0.0;
                std::format_to(std::back_inserter(arow), "{}{}", fe(acx, 15, 4), fe(acy, 15, 4));
            }
            acc_ << arow << '\n';
        }

        // ---- deformed shape for the plotter (unit 2)
        // The Fortran reference never assigns its local UZ array, so the third
        // component is always zero in PB3D-PLOT.OUT; reproduce that layout.
        std::string prow = fi(ns, 4);
        for(int i = 0; i < njo; ++i) {
            double ux = x_[i * 6], uy = x_[i * 6 + 1];
            if(std::abs(ux) < 1.0e-6) ux = 0.0;
            if(std::abs(uy) < 1.0e-6) uy = 0.0;
            std::format_to(
                std::back_inserter(prow), "{}{}{}", ff(ux, 10, 2), ff(uy, 10, 2), ff(0.0, 10, 2)
            );
        }
        plot_ << prow << '\n';
    }

    void Analysis::write_wall_row(int ns) {
        const bool dyn = m_.ndyn == 1;
        std::string row = ff(dyn ? tim_[ns - 1] : 0.0, 10, 3);
        for(const auto& w : wstate_)
            std::format_to(
                std::back_inserter(row), "{}{}{}", ff(w.drift, 12, 4), ff(w.force, 12, 4), fi(w.damage, 5)
            );
        wallfile_ << row << '\n';
    }

} // namespace pb3d
