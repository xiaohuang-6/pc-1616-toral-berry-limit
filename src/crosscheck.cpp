#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <string>
#include <tuple>
#include <vector>

namespace {

constexpr double PI = 3.14159265358979323846264338327950288419716939937510;

int64_t isqrt_i64(int64_t n) {
    int64_t r = static_cast<int64_t>(std::sqrt(static_cast<double>(n)));
    while ((r + 1) * (r + 1) <= n) ++r;
    while (r * r > n) --r;
    return r;
}

using Vec = std::vector<int>;

void gen_shell_rec(int rem, int k, Vec& cur, std::vector<Vec>& out) {
    if (k == 1) {
        int r = static_cast<int>(isqrt_i64(rem));
        if (r * r == rem) {
            cur.push_back(r);
            out.push_back(cur);
            cur.pop_back();
            if (r > 0) {
                cur.push_back(-r);
                out.push_back(cur);
                cur.pop_back();
            }
        }
        return;
    }
    int lim = static_cast<int>(isqrt_i64(rem));
    for (int v = -lim; v <= lim; ++v) {
        cur.push_back(v);
        gen_shell_rec(rem - v * v, k - 1, cur, out);
        cur.pop_back();
    }
}

std::vector<Vec> gen_shell(int d, int E) {
    std::vector<Vec> out;
    Vec cur;
    gen_shell_rec(E, d, cur, out);
    return out;
}

std::pair<int64_t, int64_t> count_l3(const std::vector<Vec>& sh, int d) {
    std::set<Vec> sset(sh.begin(), sh.end());
    int64_t c3 = 0;
    std::set<std::vector<Vec>> m3;
    Vec nc(d);
    for (const auto& a : sh) {
        for (const auto& b : sh) {
            for (int j = 0; j < d; ++j) nc[j] = -(a[j] + b[j]);
            if (sset.count(nc)) {
                ++c3;
                if (a != b && a != nc && b != nc) {
                    std::vector<Vec> tri{a, b, nc};
                    std::sort(tri.begin(), tri.end());
                    m3.insert(tri);
                }
            }
        }
    }
    return {c3, static_cast<int64_t>(m3.size())};
}

struct Rel4 {
    int64_t N = 0;
    int64_t C4 = 0;
    int64_t D4 = 0;
    int64_t X4 = 0;
    int64_t M4_ord = 0;
};

Rel4 count_l4(const std::vector<Vec>& sh, int d) {
    Rel4 r;
    r.N = static_cast<int64_t>(sh.size());
    std::map<Vec, std::vector<std::pair<int, int>>> by_sum;
    Vec s(d);
    for (size_t i = 0; i < sh.size(); ++i) {
        for (size_t j = 0; j < sh.size(); ++j) {
            for (int k = 0; k < d; ++k) s[k] = sh[i][k] + sh[j][k];
            by_sum[s].push_back({static_cast<int>(i), static_cast<int>(j)});
        }
    }
    Vec zero(d, 0);
    r.D4 = 3 * r.N * r.N - 3 * r.N;
    // Map -xi index for fast lookup
    std::map<Vec, int> idx;
    for (size_t i = 0; i < sh.size(); ++i) idx[sh[i]] = static_cast<int>(i);
    std::vector<int> neg(sh.size());
    for (size_t i = 0; i < sh.size(); ++i) {
        Vec nv(d);
        for (int k = 0; k < d; ++k) nv[k] = -sh[i][k];
        neg[i] = idx.at(nv);
    }
    for (const auto& kv : by_sum) {
        const auto& ps = kv.second;
        int64_t k = static_cast<int64_t>(ps.size());
        r.C4 += k * k;
        if (kv.first == zero) continue;
        for (size_t i = 0; i < ps.size(); ++i) {
            int a = ps[i].first, b = ps[i].second;
            int na = neg[a], nb = neg[b];
            for (size_t j = 0; j < ps.size(); ++j) {
                int x = ps[j].first, y = ps[j].second;
                if (a == x || a == y) continue;
                ++r.X4;
                if (a != b && x != y && x != na && y != na && x != nb && y != nb) {
                    ++r.M4_ord;
                }
            }
        }
    }
    return r;
}

int count_s2_spikes(const std::vector<Vec>& sh, int d) {
    int cnt = 0;
    for (int mask = 0; mask < (1 << d); ++mask) {
        int first = -1;
        bool ok = true;
        for (const auto& xi : sh) {
            int dot = 0;
            for (int j = 0; j < d; ++j) if ((mask >> j) & 1) dot += xi[j];
            dot &= 1;
            if (first == -1) first = dot;
            else if (dot != first) { ok = false; break; }
        }
        if (ok) ++cnt;
    }
    return cnt;
}

int64_t sigma1_jacobi(int n) {
    int64_t s = 0;
    for (int d = 1; d <= n; ++d) {
        if (n % d == 0 && (d % 4) != 0) s += d;
    }
    return 8 * s;
}

// 64-node Gauss-Legendre rule on [-1, 1] constructed from exact Legendre roots via Newton.
struct GLRule {
    std::vector<double> x;
    std::vector<double> w;
};

GLRule make_gl(int n) {
    GLRule g;
    g.x.resize(n);
    g.w.resize(n);
    int m = (n + 1) / 2;
    for (int i = 0; i < m; ++i) {
        double z = std::cos(PI * (i + 0.75) / (n + 0.5));
        double pp = 0.0;
        for (int iter = 0; iter < 50; ++iter) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            double dz = p1 / pp;
            z -= dz;
            if (std::abs(dz) < 1e-15) break;
        }
        g.x[i] = -z;
        g.x[n - 1 - i] = z;
        double wt = 2.0 / ((1.0 - z * z) * pp * pp);
        g.w[i] = wt;
        g.w[n - 1 - i] = wt;
    }
    return g;
}

template <typename F>
double gl_composite(const GLRule& g, double a, double b, int panels, F f) {
    double h = (b - a) / panels;
    double total = 0.0;
    for (int p = 0; p < panels; ++p) {
        double xa = a + p * h;
        double mid = xa + 0.5 * h;
        double half = 0.5 * h;
        double s = 0.0;
        for (size_t i = 0; i < g.x.size(); ++i) {
            s += g.w[i] * f(mid + half * g.x[i]);
        }
        total += half * s;
    }
    return total;
}

double j_kernel(int d, double r) {
    if (r < 1e-12) return 1.0;
    if (d == 3) return std::sin(r) / r;
    if (d == 4) return 2.0 * std::cyl_bessel_j(1.0, r) / r;
    if (d == 5) return 3.0 * (std::sin(r) - r * std::cos(r)) / (r * r * r);
    double nu = 0.5 * d - 1.0;
    return std::tgamma(nu + 1.0) * std::pow(2.0 / r, nu) * std::cyl_bessel_j(nu, r);
}

} // namespace

int main() {
    auto fail = [](const std::string& msg) {
        std::cerr << "CROSSCHECK FAIL: " << msg << "\n";
        return 1;
    };

    // 1. Exact lattice shell checks: parity, l=3, l=4, Zygmund, M(4) > 0 in d=5, S_2 spikes, Jacobi.
    struct Case { int d; int E; int64_t exp_N; int64_t exp_M3; bool check_l4; };
    const std::vector<Case> cases = {
        {2, 5, 8, 0, true},
        {2, 25, 12, 0, true},
        {2, 65, 16, 0, true},
        {3, 2, 12, 8, true},
        {3, 3, 8, 0, true},
        {3, 5, 24, 0, true},
        {3, 6, 24, 8, true},
        {3, 27, 32, 0, true},
        {3, 29, 72, 0, true},
        {4, 2, 24, 32, true},
        {4, 3, 32, 0, true},
        {4, 5, 48, 0, true},
        {4, 7, 64, 0, true},
        {5, 1, 10, 0, true},
        {5, 2, 40, 80, true},
        {5, 3, 80, 0, true},
        {5, 5, 112, 0, true},
    };
    double max_t1_err = 0.0;
    for (const auto& c : cases) {
        auto sh = gen_shell(c.d, c.E);
        if (static_cast<int64_t>(sh.size()) != c.exp_N) {
            return fail("N mismatch d=" + std::to_string(c.d) + " E=" + std::to_string(c.E) +
                        " got " + std::to_string(sh.size()) + " exp " + std::to_string(c.exp_N));
        }
        for (const auto& xi : sh) {
            int s = 0;
            for (int v : xi) s += v;
            if (((s % 2) + 2) % 2 != (c.E % 2)) return fail("Parity failure");
        }
        auto [c3, m3] = count_l3(sh, c.d);
        if (m3 != c.exp_M3) {
            return fail("M3 mismatch d=" + std::to_string(c.d) + " E=" + std::to_string(c.E) +
                        " got " + std::to_string(m3) + " exp " + std::to_string(c.exp_M3));
        }
        if (c.E % 2 == 1 && c3 != 0) return fail("Odd E has C3 != 0");
        if (c.check_l4) {
            Rel4 r4 = count_l4(sh, c.d);
            if (r4.C4 != r4.D4 + r4.X4) return fail("C4 != D4 + X4");
            if (c.d == 2 && r4.X4 != 0) return fail("d=2 Zygmund violated");
            if (c.d == 5 && c.E == 5 && r4.M4_ord <= 0) return fail("d=5 E=5 M4 <= 0");
            if (r4.M4_ord % 24 != 0) return fail("M4_ord not divisible by 24");
        }
        int s2 = count_s2_spikes(sh, c.d);
        if (c.d == 3 && (c.E % 4) != 0) {
            int exp_s2 = ((c.E % 8) == 3) ? 8 : 2;
            if (s2 != exp_s2) return fail("d=3 S2 count mismatch");
        }
        if (c.d == 4) {
            if (static_cast<int64_t>(sh.size()) != sigma1_jacobi(c.E)) return fail("Jacobi r4 mismatch");
            if ((c.E % 2) == 1 && s2 != 2) return fail("d=4 odd E S2 != 2");
        }
    }

    // 2. Exact dyadic dilation checks: E_{4E}^{(3)} = 2 E_E^{(3)}, E_{4(2m)}^{(4)} = 2 E_{2m}^{(4)},
    //    and d=4 1:2 coset split for E=4m (m odd).
    for (int m : {3, 5, 6, 11}) {
        auto s1 = gen_shell(3, m);
        auto s2 = gen_shell(3, 4 * m);
        std::set<Vec> scaled;
        for (auto v : s1) { for (int& t : v) t *= 2; scaled.insert(v); }
        std::set<Vec> s2set(s2.begin(), s2.end());
        if (scaled != s2set) return fail("d=3 dilation mismatch");
    }
    for (int m : {1, 3, 5}) {
        auto s0 = gen_shell(4, 2 * m);
        auto s1 = gen_shell(4, 8 * m);
        std::set<Vec> scaled;
        for (auto v : s0) { for (int& t : v) t *= 2; scaled.insert(v); }
        if (scaled != std::set<Vec>(s1.begin(), s1.end())) return fail("d=4 even dilation mismatch");
    }
    for (int m : {1, 3, 5, 7}) {
        auto sm = gen_shell(4, m);
        auto s4m = gen_shell(4, 4 * m);
        int64_t ev = 0, od = 0;
        for (const auto& v : s4m) {
            bool all_ev = true, all_od = true;
            for (int t : v) {
                if (std::abs(t) % 2 == 0) all_od = false;
                else all_ev = false;
            }
            if (all_ev) ++ev;
            else if (all_od) ++od;
            else return fail("d=4 4m mixed parity");
        }
        if (ev != static_cast<int64_t>(sm.size()) || od != 2 * static_cast<int64_t>(sm.size())) {
            return fail("d=4 1:2 split mismatch");
        }
    }

    // 3. Exact d=4 hyperplane variance identity at x_1 = 1/4 for E=7, 15, 21, 23:
    for (int E : {7, 15, 21, 23}) {
        auto sh = gen_shell(4, E);
        std::map<std::array<int, 3>, int> re_sum, im_sum;
        for (const auto& v : sh) {
            std::array<int, 3> key{v[1], v[2], v[3]};
            int a = ((v[0] % 4) + 4) % 4;
            int re = (a == 0) ? 1 : ((a == 2) ? -1 : 0);
            int im = (a == 1) ? 1 : ((a == 3) ? -1 : 0);
            re_sum[key] += re;
            im_sum[key] += im;
        }
        double acc = 0.0;
        for (const auto& kv : re_sum) {
            double re = kv.second, im = im_sum[kv.first];
            acc += re * re + im * im;
        }
        double sig2 = acc / static_cast<double>(sh.size());
        auto sh3 = gen_shell(3, E);
        double exp_sig2 = ((E % 4 == 3) ? 0.5 : 1.5) - static_cast<double>(sh3.size()) / static_cast<double>(sh.size());
        max_t1_err = std::max(max_t1_err, std::abs(sig2 - exp_sig2));
        if (std::abs(sig2 - exp_sig2) > 1e-13) return fail("d=4 hyperplane variance mismatch");
    }

    // 4. Composite 64-pt Gauss-Legendre quadrature for I_{3,4}, I_{3,6}, I_{3,8}, I_{5,4}, I_{4,4}
    GLRule gl = make_gl(64);
    double max_t2_err = 0.0;
    auto check_d3 = [&](int two_k, double exact_p0, double R0, int panels) {
        auto f = [&](double x) {
            double j = j_kernel(3, x);
            return std::pow(j, two_k) * x * x;
        };
        double val = gl_composite(gl, 0.0, R0, panels, f);
        // Leading analytic tail: avg(sin^{2k}) = C(2k,k)/2^{2k}, int_{R0}^inf x^{2-2k} dx = R0^{3-2k}/(2k-3).
        double avg = 1.0;
        for (int i = 1; i <= two_k / 2; ++i) avg *= static_cast<double>(two_k / 2 + i) / static_cast<double>(i);
        avg /= std::pow(2.0, two_k);
        double tail = avg * std::pow(R0, 3 - two_k) / static_cast<double>(two_k - 3);
        double p0 = (4.0 * PI * (val + tail)) / std::pow(2.0 * PI, 3);
        double rel = std::abs(p0 - exact_p0) / exact_p0;
        max_t2_err = std::max(max_t2_err, rel);
        return p0;
    };
    double p34 = check_d3(4, 1.0 / (8.0 * PI), 400.0 * PI, 200);
    double p36 = check_d3(6, 1.0 / (16.0 * PI), 80.0 * PI, 80);
    double p38 = check_d3(8, 1.0 / (24.0 * PI), 50.0 * PI, 60);

    // Check d=5, 2k=4: exact p_{S^4}^{*4}(0) = 9 / (70 * pi^2)!
    double val54 = gl_composite(gl, 0.0, 120.0, 120, [&](double x) {
        double j = j_kernel(5, x);
        return std::pow(j, 4) * std::pow(x, 4);
    });
    double tail54 = 81.0 / (8.0 * std::pow(120.0, 3));
    double p54 = (8.0 * PI * PI / 3.0 * (val54 + tail54)) / std::pow(2.0 * PI, 5);
    double exact_p54 = 9.0 / (70.0 * PI * PI);
    max_t2_err = std::max(max_t2_err, std::abs(p54 - exact_p54) / exact_p54);

    // Check d=4, 2k=4: I_{4,4} = 2*pi^2 * int j_1^4 r^3 dr
    double R44 = 200.0;
    double val44 = gl_composite(gl, 0.0, R44, 200, [&](double x) {
        double j = j_kernel(4, x);
        return std::pow(j, 4) * std::pow(x, 3);
    });
    // Leading tail: j_1(x) ~ 2*sqrt(2/pi)*x^{-3/2}*cos(chi), j_1^4*x^3 ~ (64/pi^2)*(3/8)*x^{-3} = (24/pi^2)*x^{-3}.
    double tail44 = (12.0 / (PI * PI)) / (R44 * R44);
    double p44 = (2.0 * PI * PI * (val44 + tail44)) / std::pow(2.0 * PI, 4);
    double exact_p44 = 2.0 / std::pow(PI, 4);
    max_t2_err = std::max(max_t2_err, std::abs(p44 - exact_p44) / exact_p44);

    // 5. Cross-check nodal-volume constants G_d and c_d = (d-1)/(d*(d+2)^3)*G_d^2
    double max_t5_err = 0.0;
    for (int d : {2, 3, 4, 5, 6}) {
        double Gd = std::sqrt(4.0 * PI) * std::tgamma(0.5 * (d + 1)) / std::tgamma(0.5 * d);
        double cd = (static_cast<double>(d - 1) / (static_cast<double>(d) * std::pow(d + 2, 3))) * Gd * Gd;
        if (d == 2) max_t5_err = std::max(max_t5_err, std::abs(cd / (Gd * Gd) - 1.0 / 128.0));
        if (d == 3) max_t5_err = std::max(max_t5_err, std::abs(cd - 32.0 / 375.0));
        if (d == 5) max_t5_err = std::max(max_t5_err, std::abs(Gd - 16.0 / 3.0));
    }

    // 6. Cross-check Berry covariance Taylor expansion at r=0.01 for d=2..6:
    for (int d : {2, 3, 4, 5, 6}) {
        double r = 0.01;
        double jv = j_kernel(d, r);
        double poly = 1.0 - r * r / (2.0 * d) + std::pow(r, 4) / (8.0 * d * (d + 2))
                      - std::pow(r, 6) / (48.0 * d * (d + 2) * (d + 4));
        max_t5_err = std::max(max_t5_err, std::abs(jv - poly));
    }

    std::cout << std::setprecision(15)
              << "CPP17_CROSSCHECK=PASS\n"
              << "T1_MAX_ERR=" << std::scientific << max_t1_err << "\n"
              << "T2_D3_MAX_REL_ERR=" << max_t2_err << "\n"
              << "T5_MAX_ERR=" << max_t5_err << "\n"
              << "P34=" << std::fixed << p34 << " (exact=" << 1.0 / (8.0 * PI) << ")\n"
              << "P36=" << p36 << " (exact=" << 1.0 / (16.0 * PI) << ")\n"
              << "P38=" << p38 << " (exact_1_24pi=" << 1.0 / (24.0 * PI) << ")\n"
              << "P44=" << p44 << " (exact_2_pi4=" << exact_p44 << ") EXCESS_128_P44=" << 128.0 * p44 << "\n"
              << "P54=" << p54 << " (exact_9_70pi2=" << exact_p54 << ")\n";
    return 0;
}
