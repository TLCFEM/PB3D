#pragma once
//
//  format.hpp -- Fortran edit descriptors, so the result files keep the layout
//  that existing post-processing scripts expect.
//
//  fe(v,w,d)  ->  Ew.d   (0.dddddE+ee, right justified, '*' on overflow)
//  ff(v,w,d)  ->  Fw.d
//  fi(v,w)    ->  Iw
//  ld(v)      ->  list-directed real (approximation of gfortran's output)
//
#include <algorithm>
#include <cmath>
#include <format>
#include <string>

namespace pb3d {

    inline std::string fe(double v, int w, int d) {
        std::string body;
        if(std::isnan(v) || std::isinf(v)) {
            body = std::isnan(v) ? "NaN" : (v > 0 ? "Inf" : "-Inf");
            return std::string(static_cast<std::size_t>(w), '*');
        }
        const char sign = std::signbit(v) ? '-' : ' ';
        const double a = std::abs(v);
        int e = 0;
        long long q = 0;
        if(a != 0.0) {
            e = static_cast<int>(std::floor(std::log10(a))) + 1;
            double m = a / std::pow(10.0, e); // in [0.1, 1)
            const long long scale = static_cast<long long>(std::pow(10.0, d));
            q = std::llround(m * static_cast<double>(scale));
            if(q >= scale) {
                q /= 10;
                ++e;
            }
        }
        std::string digits = std::to_string(q);
        if(digits.size() < static_cast<std::size_t>(d))
            digits.insert(0, static_cast<std::size_t>(d) - digits.size(), '0');
        body = std::format("{}{}.{}E{}{:02d}", sign, '0', digits, e < 0 ? '-' : '+', std::abs(e));
        if(static_cast<int>(body.size()) > w) return std::string(static_cast<std::size_t>(w), '*');
        return std::string(static_cast<std::size_t>(w) - body.size(), ' ') + body;
    }

    inline std::string ff(double v, int w, int d) {
        if(!std::isfinite(v)) return std::string(static_cast<std::size_t>(w), '*');
        auto s = std::format("{:{}.{}f}", v, w, d);
        if(static_cast<int>(s.size()) > w) return std::string(static_cast<std::size_t>(w), '*');
        return s;
    }

    inline std::string fi(long long v, int w) {
        auto s = std::format("{:>{}}", v, w);
        if(static_cast<int>(s.size()) > w) return std::string(static_cast<std::size_t>(w), '*');
        return s;
    }

    /// gfortran list-directed real(8) output: one 26-character field.
    /// Fixed notation with 17 significant digits for 0.1 <= |v| < 1e17,
    /// otherwise 1.xxxxE±ddd scientific notation.
    inline std::string ld(double v) {
        if(!std::isfinite(v)) return std::string(26, '*');
        const double a = std::abs(v);
        if(a == 0.0) {
            auto s = std::format("{:.16f}", v);
            return std::string(21 - s.size(), ' ') + s + "     ";
        }
        if(a >= 0.1 && a < 1.0e17) {
            int decimals = 17;
            if(a >= 1.0) {
                const int int_digits = static_cast<int>(std::floor(std::log10(a))) + 1;
                decimals = std::max(0, 17 - int_digits);
            }
            auto s = std::format("{:.{}f}", v, decimals);
            return std::string(21 - s.size(), ' ') + s + "     ";
        }
        auto s = std::format("{:.16E}", v);
        const auto epos = s.find('E');
        const int ex = std::stoi(s.substr(epos + 1));
        s = s.substr(0, epos + 1) + (ex < 0 ? "-" : "+") + std::format("{:03d}", std::abs(ex));
        return std::string(26 - s.size(), ' ') + s;
    }

    /// Fortran CHARACTER*n semantics: blank padded, truncated when too long.
    inline std::string chars(std::string s, std::size_t n) {
        s.resize(n, ' ');
        return s;
    }

} // namespace pb3d
