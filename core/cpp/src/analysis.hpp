#pragma once
//
//  analysis.hpp -- nonlinear dynamic/static driver.
//
#include "linalg.hpp"
#include "model.hpp"
#include "shape.hpp"

#include <array>
#include <fstream>
#include <string>
#include <vector>

namespace pb3d {

    // ---------------------------------------------------------------------------
    //  Pseudo-nail wall: 20 beam elements on two embedment layers, 3 dof per node.
    // ---------------------------------------------------------------------------
    constexpr int wall_nelem = 20;  // NELSW
    constexpr int wall_nelem1 = 18; // NELSW_1
    constexpr int wall_neq = 63;    // (NELSW+1)*3
    constexpr int wall_band = 6;    // LHB
    constexpr int wall_nx = 5;      // NGXW
    constexpr int wall_ny = 9;      // NGYW

    struct WallState {
        using Grid = std::array<std::array<double, wall_nx>, wall_nelem>;
        using Field = std::array<std::array<std::array<double, wall_ny>, wall_nx>, wall_nelem>;

        std::array<double, wall_neq> x{};
        Grid d0p{}, d0n{}, p0p{}, p0n{}, w0p{}, w0n{};
        Field s0{}, eps0{};
        double drift{0}, force{0}, stiff{0};
        int damage{0};
    };

    struct WallCtx {
        std::array<double, 2> delta{};
        std::array<std::array<std::array<double, wall_nx>, 6>, 2> m0{}, n1{}, m2{};
        std::array<double, wall_nx> hgxw{};
        std::array<double, wall_ny> hgyw{}, egyw{};
    };

    struct WallResult {
        double force{0};
        bool ok{true};
    };

    /// Advances one wall from drift `a0` to drift `a1` and returns the lateral force.
    WallResult solve_wall(WallState& state, const WallCtx& ctx, const WallType& wt, double a0, double a1, int idmg);

    // ---------------------------------------------------------------------------
    class Analysis {
    public:
        explicit Analysis(Model model);

        void run();

    private:
        // ---- setup
        void setup();
        void setup_members();
        void setup_walls();
        void setup_mass();
        void setup_supports();
        void setup_loading();
        void build_frame_stiffness();

        // ---- per iteration / per step
        bool iterate(int ns, int ndet);
        void build(int ns, int ndet, int niter);
        void member_residual(int jf, std::array<double, 12>& psie) const;
        void wall_contribution(int kc, int niter, double& force, double& stiffness);
        void apply_wall_contribution(int kc, double force, double stiffness);
        void apply_bcs();
        void finalize_step();
        void begin_step(int ns);
        void split_step();
        [[nodiscard]] bool target_reached(int ns) const;

        // ---- reporting
        void write_banner();
        void write_headers();
        void report_iteration(int ns, int ndet, int niter, bool kc1, bool kc2, bool kc3) const;
        void report_finished(int ns, int niter, bool kc1, bool kc2, bool kc3) const;
        void out(int ns, double t);
        void write_wall_row(int ns);

        [[nodiscard]] double nn(int jf, int ix, int iy, int iz, int d) const {
            return nn_[((((std::size_t(jf) * m_.ngxf + ix) * m_.ngyf + iy) * m_.ngzf + iz) * 12) + d];
        }
        [[nodiscard]] double& nn(int jf, int ix, int iy, int iz, int d) {
            return nn_[((((std::size_t(jf) * m_.ngxf + ix) * m_.ngyf + iy) * m_.ngzf + iz) * 12) + d];
        }

        Model m_;
        int neq_{0};

        // frame members
        std::vector<double> len_, em_, gm_, bm_, hm_;
        std::vector<int> matid_, ietyp_, mtf_, ief1_, ief2_;
        std::vector<std::array<std::array<double, 12>, 12>> atr_;
        std::vector<std::vector<std::array<double, 12>>> torsion_; // [member][gauss][dof]
        std::vector<double> nn_;
        std::vector<std::array<double, 12>> member_psi_;

        // walls
        std::vector<WallCtx> wctx_;
        std::vector<WallState> wstate_, wtrial_;
        std::vector<double> fsw0_, dfsw0_, wall_force_, wall_stiff_;

        // quadrature
        std::vector<double> egxf_, hgxf_, egyf_, hgyf_, egzf_, hgzf_;
        std::vector<double> egxw_, hgxw_, egyw_, hgyw_;

        // system
        Mat a_, a0_, ac_, at_, af_, amass_;
        Vec x_, xp_, vp_, acp_, psi_, psiv_, rmu_, rmup_, ra_, rfix_, rc2_, r0_;

        // time integration control
        int nsteps_{0}, ndett_{0};
        double fact_{0}, fact0_{0}, dt_{0}, dt1_{0};
        double axx_{0}, axx0_{0}, ayy_{0}, ayy0_{0}, tconv_{0};
        double psi1_{0}, psi2_{0}, psu_{0}, psi0_{0}, psi20_{0}, psu0_{0}, fswt_{0};
        double damp_m_{0}, damp_k_{0}, freq_{0}, period_{0}, ga_{9810.0};
        int niter_last_{0};
        bool kc1_{false}, kc2_{false}, kc3_{false};
        bool factored_{true};
        std::vector<double> tim_, adx_, ady_;

        // output
        std::ofstream plot_, check_, wallfile_, dsp_, acc_;
    };

} // namespace pb3d
