#pragma once
//
//  model.hpp -- input model and reader.
//
//  The file format is the one written by the Qt preprocessor (Database::saveModel)
//  and read by the Fortran core: whitespace separated values, '!' comments,
//  blank lines ignored, with two whole-record fields (title and accelerogram
//  file names) read as text.
//
#include <algorithm>
#include <array>
#include <cctype>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace pb3d {

    class Reader {
    public:
        explicit Reader(const std::string& path) {
            std::ifstream in(path);
            if(!in) throw std::runtime_error("cannot open input file: " + path);
            for(std::string s; std::getline(in, s);) lines_.push_back(std::move(s));
        }

        /// One whole record, used for FORMAT(A) reads (title, accelerogram names).
        std::string record() {
            if(ti_ != 0) {
                ++li_;
                ti_ = 0;
            }
            while(li_ < lines_.size() && clean(lines_[li_]).empty()) ++li_;
            if(li_ >= lines_.size()) throw std::runtime_error("unexpected end of input");
            auto s = lines_[li_++];
            while(!s.empty() && std::isspace(static_cast<unsigned char>(s.back()))) s.pop_back();
            return s;
        }

        double number() { return std::stod(token()); }
        int integer() { return std::stoi(token()); }
        bool done() const { return li_ >= lines_.size(); }

    private:
        std::string token() {
            for(;;) {
                if(li_ >= lines_.size()) throw std::runtime_error("unexpected end of input");
                if(ti_ == 0) tokens_ = split(clean(lines_[li_]));
                if(ti_ < tokens_.size()) return tokens_[ti_++];
                ++li_;
                ti_ = 0;
            }
        }

        static std::string clean(std::string s) {
            if(auto p = s.find('!'); p != std::string::npos) s.erase(p);
            std::ranges::replace(s, ',', ' ');
            std::ranges::replace(s, '\t', ' ');
            return s;
        }

        static std::vector<std::string> split(const std::string& s) {
            std::vector<std::string> out;
            std::string cur;
            for(char c : s) {
                if(std::isspace(static_cast<unsigned char>(c))) {
                    if(!cur.empty()) out.push_back(std::move(cur));
                    cur.clear();
                }
                else {
                    cur.push_back(c);
                }
            }
            if(!cur.empty()) out.push_back(std::move(cur));
            return out;
        }

        std::vector<std::string> lines_;
        std::vector<std::string> tokens_;
        std::size_t li_{0};
        std::size_t ti_{0};
    };

    struct Node {
        double x{0}, y{0}, z{0};
    };

    struct Section {
        int mat_id{1};
        double E{0}, G{0}, b{0}, h{0};
    };

    struct WallType {
        double L{0}, D{0}, E{0}, Sy{0}, ttc{0}, drift_cap{0};
        double q0p{0}, q1p{0}, q3p{0}, xkp{0}, dmaxp{0}, sdfp{0};
        double q0n{0}, q1n{0}, q3n{0}, xkn{0}, dmaxn{0}, sdfn{0};
        // derived
        double q2p{0.8}, q2n{0.8}, q4p{0}, q4n{0}, pmaxp{0}, pmaxn{0};
    };

    struct Member {
        int type{1}; // 1 = 3D beam, 2 = 3D bar
        int n1{0}, n2{0};
        int section{0};
    };

    struct Wall {
        int n1{0}, n2{0};
        int type{0};
        int orient{1}; // 1 = global X, 2 = global Y
    };

    struct Mass {
        int node{0};
        double m{0};
    };

    struct Support {
        int node{0};
        std::array<int, 6> dof{};      // 1..6 for a restrained degree of freedom
        std::array<double, 6> value{}; // prescribed displacement
    };

    struct Accelerogram {
        double dt{0};
        std::vector<double> t, a;
    };

    struct Model {
        std::string title;
        int ngxf{2}, ngyf{2}, ngzf{2};
        int ngxw{5}, ngyw{9};
        int units{2};
        int ndyn{1};
        int nload{0};

        // dynamics
        int iaccx{0}, iaccy{0};
        double damp{0}, period{0}, faa{1};
        std::string accx_name, accy_name;
        Accelerogram accx, accy;
        std::vector<Mass> masses;

        // statics
        std::string history;
        struct DispControl {
            int node{0}, dir{0};
            double value{0};
        };
        struct ForceControl {
            int node{0};
            double px{0}, py{0};
        };
        std::vector<DispControl> disp_control;
        std::vector<ForceControl> force_control;
        std::vector<double> factor;

        std::vector<Node> nodes;
        std::vector<Section> sections;
        std::vector<WallType> wall_types;
        std::vector<Member> members;
        std::vector<Wall> walls;
        std::vector<Support> supports;
        std::vector<int> base_shear_nodes;

        std::array<double, 6> tol{}; // TOLGFR TOLGXR TOLGUR / TOLGFA TOLGXA TOLGUA
    };

    namespace detail {

        inline Accelerogram read_accelerogram(const std::string& name) {
            Reader r(name);
            Accelerogram a;
            const int n = r.integer();
            a.dt = r.number();
            a.t.resize(n);
            a.a.resize(n);
            for(int i = 0; i < n; ++i) {
                a.t[i] = r.number();
                a.a[i] = r.number();
            }
            return a;
        }

    } // namespace detail

    inline Model parse(const std::string& path, const std::string& history_file) {
        Reader r(path);
        Model m;
        m.title = r.record();
        m.ngxf = r.integer();
        m.ngyf = r.integer();
        m.ngzf = r.integer();
        (void)r.integer(); // NGXW: the core always overrides it with 5
        (void)r.integer(); // NGYW: ... and with 9
        m.units = r.integer();
        m.ndyn = r.integer();

        if(m.ndyn == 0) {
            m.nload = r.integer();
            // The original opens FRCFILE/DSPFILE here, two variables that are never
            // assigned, so the static path never worked.  The history file is taken
            // from the command line instead.
            m.history = history_file;
        }
        else {
            m.iaccx = r.integer();
            m.iaccy = r.integer();
            m.damp = r.number();
            m.period = r.number();
            m.faa = r.number();
            if(m.iaccx != 0) m.accx_name = r.record();
            if(m.iaccy != 0) m.accy_name = r.record();
        }

        const int njo = r.integer();
        const int nmembm = r.integer();
        const int nmembr = r.integer();
        const int nwall = r.integer();
        const int nmatf = r.integer();
        const int nwtyp = r.integer();

        m.nodes.resize(njo);
        for(auto& n : m.nodes) {
            (void)r.integer();
            n.x = r.number();
            n.y = r.number();
            n.z = r.number();
        }

        m.sections.resize(nmatf);
        for(auto& s : m.sections) {
            s.mat_id = r.integer();
            s.E = r.number();
            s.G = r.number();
            s.b = r.number();
            s.h = r.number();
            // convert the shear modulus to torsional rigidity (as in the original)
            if(s.b <= s.h) {
                const double rat = 0.3333 * (1.0 - std::exp(-0.55 * s.h / s.b));
                s.G *= rat * s.h * s.b * s.b * s.b;
            }
            if(s.h < s.b) {
                const double rat = 0.3333 * (1.0 - std::exp(-0.55 * s.b / s.h));
                s.G *= rat * s.b * s.h * s.h * s.h;
            }
        }

        m.wall_types.resize(nwtyp);
        for(auto& w : m.wall_types) {
            w.L = r.number();
            w.D = r.number();
            w.E = r.number();
            w.Sy = r.number();
            w.ttc = r.number();
            w.drift_cap = r.number();
            w.q0p = r.number();
            w.q1p = r.number();
            w.q3p = r.number();
            w.xkp = r.number();
            w.dmaxp = r.number();
            w.sdfp = r.number();
            w.q0n = r.number();
            w.q1n = r.number();
            w.q3n = r.number();
            w.xkn = r.number();
            w.dmaxn = r.number();
            w.sdfn = r.number();
            w.pmaxp = (w.q0p + w.q1p * w.dmaxp) * (1.0 - std::exp(-w.xkp * w.dmaxp / w.q0p));
            w.pmaxn = (w.q0n + w.q1n * w.dmaxn) * (1.0 - std::exp(-w.xkn * w.dmaxn / w.q0n));
            w.q4p = std::log(w.q2p) / std::pow((w.q3p - 1.0) * w.dmaxp, 2);
            w.q4n = std::log(w.q2n) / std::pow((w.q3n - 1.0) * w.dmaxn, 2);
        }

        m.members.reserve(nmembm + nmembr);
        for(int i = 0; i < nmembm + nmembr; ++i) {
            (void)r.integer();
            Member mb;
            mb.type = r.integer();
            mb.n1 = r.integer();
            mb.n2 = r.integer();
            mb.section = r.integer();
            m.members.push_back(mb);
        }

        m.walls.resize(nwall);
        for(auto& w : m.walls) {
            (void)r.integer();
            w.n1 = r.integer();
            w.n2 = r.integer();
            w.type = r.integer();
            w.orient = r.integer();
        }

        if(m.ndyn == 1) {
            const int nmass = r.integer();
            m.masses.resize(nmass);
            for(auto& ms : m.masses) {
                (void)r.integer();
                ms.node = r.integer();
                ms.m = r.number();
            }
        }

        const int nsupp = r.integer();
        m.supports.resize(nsupp);
        for(auto& s : m.supports) {
            (void)r.integer();
            s.node = r.integer();
            const int mnb = r.integer();
            const int mtb = r.integer();
            std::array<int, 6> codes{};
            for(auto& c : codes) c = r.integer();
            if(mtb != 0) {
                for(int i = 0; i < 6; ++i) s.value[i] = r.number();
            }
            // same compaction as the original: keep the non-zero codes in order
            int k = 0;
            for(int i = 0; i < 6; ++i)
                if(codes[i] != 0 && k < mnb) s.dof[k++] = codes[i];
            if(mtb != 0) {
                std::array<double, 6> pl{};
                int n = 0;
                for(int i = 0; i < 6; ++i)
                    if(s.value[i] != 0.0) pl[n++] = s.value[i];
                s.value = pl;
            }
        }

        if(m.ndyn == 0) {
            const int nodl = r.integer();
            if(m.nload == 0) {
                for(int i = 0; i < nodl; ++i) {
                    Model::DispControl d;
                    d.node = r.integer();
                    d.dir = r.integer();
                    d.value = r.number();
                    m.disp_control.push_back(d);
                }
            }
            else {
                for(int i = 0; i < nodl; ++i) {
                    Model::ForceControl f;
                    f.node = r.integer();
                    f.px = r.number();
                    f.py = r.number();
                    m.force_control.push_back(f);
                }
            }
            if(m.history.empty())
                throw std::runtime_error("static analysis needs a load/displacement history file");
            Reader h(m.history);
            const int nsteps = h.integer();
            if(nsteps > 5000) throw std::runtime_error("demand file has more than 5000 steps");
            m.factor.resize(nsteps);
            for(int i = 0; i < nsteps; ++i) {
                (void)h.integer();
                m.factor[i] = h.number();
            }
        }

        if(m.ndyn == 1) {
            if(m.iaccx != 0) m.accx = detail::read_accelerogram(m.accx_name);
            if(m.iaccy != 0) m.accy = detail::read_accelerogram(m.accy_name);
        }

        const int nsupl = r.integer();
        m.base_shear_nodes.resize(nsupl);
        for(auto& n : m.base_shear_nodes) n = r.integer();

        m.tol[0] = r.number();
        m.tol[1] = r.number();
        m.tol[2] = r.number();
        m.tol[3] = r.number();
        m.tol[4] = r.number();
        m.tol[5] = r.number();

        return m;
    }

} // namespace pb3d
