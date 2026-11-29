// Native blocked computation of the radicand, endpoint and five radical moments.
// Tested with FLINT 3.6.0 and GNU MP 6.3.0.
// Build: g++ -O3 -std=c++17 radical_block.cpp -lflint -lgmpxx -lgmp -o radical_block
// Input lines: N p b c. Output and timing convention match radical_linear.cpp.
#include <gmpxx.h>
#include <flint/fmpz.h>
#include <flint/fmpz_mod.h>
#include <flint/fmpz_mod_poly.h>
#include <flint/fmpz_vec.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Z = mpz_class;
using Result = std::array<Z, 7>;
using Moments = std::array<Z, 5>;

struct Field {
    Z p;
    fmpz_mod_ctx_t ctx;
    explicit Field(const Z &prime) : p(prime) {
        fmpz_t t;
        fmpz_init(t);
        fmpz_set_mpz(t, p.get_mpz_t());
        fmpz_mod_ctx_init(ctx, t);
        fmpz_clear(t);
    }
    ~Field() {
        fmpz_mod_ctx_clear(ctx);
    }
    Z mod(const Z &a) const {
        Z t;
        mpz_mod(t.get_mpz_t(), a.get_mpz_t(), p.get_mpz_t());
        return t;
    }
    Z inv(const Z &a) const {
        Z t;
        if (!mpz_invert(t.get_mpz_t(), a.get_mpz_t(), p.get_mpz_t()))
            throw std::runtime_error("zero denominator");
        return t;
    }
    Z power(const Z &a, unsigned long k) const {
        Z t;
        mpz_powm_ui(t.get_mpz_t(), a.get_mpz_t(), k, p.get_mpz_t());
        return t;
    }
};
// All polynomials belong to the single field of the current fixture.
// The guard ensures context-dependent temporaries die before the context itself.
static thread_local const fmpz_mod_ctx_struct *ctx;
struct ContextGuard {
    explicit ContextGuard(const Field &F) {
        ctx = F.ctx;
    }
    ~ContextGuard() {
        ctx = nullptr;
    }
};
struct Poly {
    fmpz_mod_poly_t v;
    Poly() {
        fmpz_mod_poly_init(v, ctx);
    }
    Poly(std::initializer_list<Z> coeffs) : Poly() {
        fmpz_t f;
        fmpz_init(f);
        slong k = 0;
        for (const auto &z : coeffs) {
            fmpz_set_mpz(f, z.get_mpz_t());
            fmpz_mod_poly_set_coeff_fmpz(v, k++, f, ctx);
        }
        fmpz_clear(f);
    }
    Poly(const Poly &t) : Poly() {
        fmpz_mod_poly_set(v, t.v, ctx);
    }
    Poly(Poly &&t) noexcept : Poly() {
        fmpz_mod_poly_swap(v, t.v, ctx);
    }
    Poly &operator=(Poly t) noexcept {
        fmpz_mod_poly_swap(v, t.v, ctx);
        return *this;
    }
    ~Poly() {
        fmpz_mod_poly_clear(v, ctx);
    }
};
static Poly operator*(const Poly &a, const Poly &b) {
    Poly o;
    fmpz_mod_poly_mul(o.v, a.v, b.v, ctx);
    return o;
}
static Poly operator+(const Poly &a, const Poly &b) {
    Poly o;
    fmpz_mod_poly_add(o.v, a.v, b.v, ctx);
    return o;
}

struct EvalTree {
    slong n;
    fmpz_poly_struct **tree;
    explicit EvalTree(const std::vector<Z> &xs) : n(static_cast<slong>(xs.size())) {
        fmpz *raw = _fmpz_vec_init(n);
        for (slong i = 0; i < n; i++)
            fmpz_set_mpz(raw + i, xs[i].get_mpz_t());
        tree = _fmpz_mod_poly_tree_alloc(n);
        _fmpz_mod_poly_tree_build(tree, raw, n, ctx);
        _fmpz_vec_clear(raw, n);
    }
    ~EvalTree() {
        _fmpz_mod_poly_tree_free(tree, n);
    }
    std::vector<Z> values(const Poly &p) const {
        std::vector<Z> out(n);
        if (!p.v->length)
            return out;
        fmpz *raw = _fmpz_vec_init(n);
        _fmpz_mod_poly_evaluate_fmpz_vec_fast_precomp(raw, p.v->coeffs, p.v->length, tree, n, ctx);
        for (slong i = 0; i < n; i++)
            fmpz_get_mpz(out[i].get_mpz_t(), raw + i);
        _fmpz_vec_clear(raw, n);
        return out;
    }
};

struct Point {
    Z x, y;
};
struct Curve {
    const Field &F;
    Z a1, a2, a3;
    Point neg(const Point &q) const {
        return {q.x, F.mod(-q.y - a1 * q.x - a3)};
    }
    std::pair<Z, Z> chord(const Point &q, const Point &r) const {
        Z s;
        if (q.x == r.x) {
            if (q.y != r.y)
                throw std::runtime_error("vertical chord");
            s = F.mod((3 * q.x * q.x + 2 * a2 * q.x - a1 * q.y) * F.inv(2 * q.y + a1 * q.x + a3));
        } else
            s = F.mod((r.y - q.y) * F.inv(r.x - q.x));
        return {s, F.mod(q.y - s * q.x)};
    }
    Point add(const Point &q, const Point &r) const {
        auto [s, d] = chord(q, r);
        Z x = F.mod(s * s + a1 * s - a2 - q.x - r.x);
        return {x, F.mod(-(s + a1) * x - d - a3)};
    }
};

struct Baby {
    Z constant, slope, intercept, x;
    Z eval(const Curve &E, const Point &q) const {
        return E.F.mod(constant * (q.y + (E.a1 + slope) * q.x + E.a3 + intercept) *
                       E.F.inv(q.x * (q.x - x)));
    }
};
struct Numerator {
    Poly a, b;
};
struct Node {
    Numerator top;
    Poly left, right;
};
static Node merge(const Node &l, const Node &r) {
    return {{l.top.a * r.right + r.top.a * l.left, l.top.b * r.right + r.top.b * l.left},
            l.left * r.left,
            l.right * r.right};
}

static void add_boundary(Moments &mom, const std::vector<Z> &h, size_t start, size_t stop, size_t n,
                         const Field &F) {
    for (size_t i = start; i < stop; i++) {
        const auto j = i - start;
        const Z a = h[j], a2 = F.mod(a * a);
        mom[0] += a;
        mom[1] += a2;
        if (i < n - 2) {
            Z pair = F.mod(a * h[j + 1]);
            mom[2] += pair;
            mom[3] += a * pair;
            if (i < n - 3)
                mom[4] += pair * h[j + 2];
        }
    }
}

static Result blocked(unsigned long n, const Z &p, const Z &b, const Z &c, Z* selected_alpha = nullptr) {
    if (n < 37 || n % 2 == 0)
        throw std::runtime_error("native blocked implementation supports odd N >= 37");
    const Field F(p);
    ContextGuard guard(F);
    Curve E{F, F.mod(1 - c), F.mod(-b), F.mod(-b)};
    Point P{0, 0};
    const size_t m = static_cast<size_t>(std::sqrt(static_cast<long double>(n)));
    std::vector<size_t> heads;
    for (size_t d = 2 * m; d + m + 1 <= n - 2; d += m)
        heads.push_back(d);
    if (heads.empty())
        throw std::runtime_error("no full block");
    std::vector<Point> pts(2 * m + 2);
    pts[1] = P;
    for (size_t j = 2; j < pts.size(); j++)
        pts[j] = E.add(pts[j - 1], P);
    size_t last = heads.back() + m;
    std::vector<Point> giants{pts[2 * m]};
    for (size_t i = 0; i < heads.size(); i++)
        giants.push_back(E.add(giants.back(), pts[m]));
    std::vector<Baby> baby(m + 2);
    Z u = 1;
    const Point minusP = E.neg(P);
    for (size_t j = 1; j <= m + 1; j++) {
        const Z x = pts[j + 1].x;
        u = F.mod(u * x);
        auto [s, t] = E.chord(minusP, E.neg(pts[j]));
        baby[j] = {F.mod(u * t * F.inv(x)), s, t, pts[j].x};
    }
    u = 1;
    for (size_t j = 2; j <= 2 * m; j++)
        u = F.mod(u * pts[j].x);
    std::vector<Z> uheads{u}, xs;
    for (size_t i = 0; i < heads.size(); i++) {
        xs.push_back(giants[i].x);
        u = F.mod(u * baby[m].eval(E, giants[i]));
        uheads.push_back(u);
    }
    Point q = giants.back();
    std::vector<Z> xtail;
    for (size_t j = last + 1; j <= n - 2; j++) {
        q = E.add(q, P);
        xtail.push_back(q.x);
        u = F.mod(u * q.x);
    }
    Z rho = F.inv(u * b * b), exponent, n_big(n), order = p - 1, alpha;
    if (!mpz_invert(exponent.get_mpz_t(), n_big.get_mpz_t(), order.get_mpz_t()))
        throw std::runtime_error("no unique Nth-root exponent");
    mpz_powm(alpha.get_mpz_t(), rho.get_mpz_t(), exponent.get_mpz_t(), p.get_mpz_t());
    alpha = F.mod(-alpha);
    if (selected_alpha)
        *selected_alpha = alpha;
    const Z step = F.power(alpha, m);
    Z aj = F.mod(step * step);
    std::vector<Z> hheads;
    for (const Z &uh : uheads) {
        hheads.push_back(F.mod(uh * aj));
        aj = F.mod(aj * step);
    }
    std::vector<Z> hfront{alpha}, htail{hheads.back()};
    for (size_t j = 2; j <= 2 * m + 1; j++)
        hfront.push_back(F.mod(hfront.back() * alpha * pts[j].x));
    for (const auto &x : xtail)
        htail.push_back(F.mod(htail.back() * alpha * x));
    Moments moments{};
    add_boundary(moments, hfront, 1, 2 * m, n, F);
    add_boundary(moments, htail, last, n - 1, n, F);
    // j=0 differs from the other terms since F_0=1; add that offset on every full block.
    for (size_t i = 0; i < heads.size(); i++) {
        const Z h = hheads[i], h2 = F.mod(h * h);
        const Z next = F.mod(h * alpha * baby[1].eval(E, giants[i]));
        const Z next2 = F.mod(h * alpha * alpha * baby[2].eval(E, giants[i]));
        const Z pair = F.mod(h * next);
        moments[0] += h;
        moments[1] += h2;
        moments[2] += pair;
        moments[3] += pair * h;
        moments[4] += pair * next2;
    }
    const Poly y2a({0, 0, E.a2, 1}), y2b({-E.a3, -E.a1}), one({1});
    auto mul = [&](const Numerator &lhs, const Numerator &rhs) {
        Poly bv = lhs.b * rhs.b;
        return Numerator{lhs.a * rhs.a + bv * y2a, lhs.a * rhs.b + lhs.b * rhs.a + bv * y2b};
    };
    std::vector<Poly> factor(m + 2), square_factor(m + 2);
    std::vector<Numerator> terms(m + 2), squares(m + 1), pair(m + 1);
    aj = 1;
    for (size_t j = 1; j <= m + 1; j++) {
        aj = F.mod(aj * alpha);
        const auto &v = baby[j];
        Z k = F.mod(aj * v.constant);
        terms[j] = {Poly({k * (E.a3 + v.intercept), k * (E.a1 + v.slope)}), Poly({k})};
        factor[j] = Poly({-v.x, 1});
        square_factor[j] = factor[j] * factor[j];
    }
    for (size_t j = 1; j <= m; j++) {
        squares[j] = mul(terms[j], terms[j]);
        pair[j] = mul(terms[j], terms[j + 1]);
    }
    const size_t offset[] = {0, 0, 1, 1, 2}, degree[] = {1, 2, 2, 3, 3};
    EvalTree evaluations(xs);
    for (size_t pattern = 0; pattern < 5; pattern++) {
        const size_t r = offset[pattern], s = degree[pattern];
        const auto &factors = (pattern == 1 || pattern == 3) ? square_factor : factor;
        std::vector<Node> level;
        level.reserve(m - 1);
        for (size_t j = 1; j < m; j++) {
            Numerator top;
            switch (pattern) {
            case 0:
                top = terms[j];
                break;
            case 1:
                top = squares[j];
                break;
            case 2:
                top = pair[j];
                break;
            case 3:
                top = mul(squares[j], terms[j + 1]);
                top.a = top.a * factor[j + 1];
                top.b = top.b * factor[j + 1];
                break;
            case 4:
                top = mul(pair[j], terms[j + 2]);
                break;
            }
            level.push_back({std::move(top), factors[j], factors[j + r]});
        }
        // L(I) and R(I) use the unshifted interval and the interval shifted by r.
        // The common denominator also covers their gap for leaves when r=2.
        // Left numerator times R(right), right numerator times L(left) each clear
        // the new denominator without duplicating the r factors at the boundary.
        while (level.size() > 1) {
            std::vector<Node> up;
            up.reserve((level.size() + 1) / 2);
            for (size_t j = 0; j + 1 < level.size(); j += 2)
                up.push_back(merge(level[j], level[j + 1]));
            if (level.size() % 2)
                up.push_back(std::move(level.back()));
            level = std::move(up);
        }
        Node &root = level.front();
        Poly den = std::move(root.left);
        for (size_t j = m; j < m + r; j++)
            den = den * factors[j];
        const auto valsA = evaluations.values(root.top.a), valsB = evaluations.values(root.top.b),
                   valsD = evaluations.values(den);
        for (size_t i = 0; i < heads.size(); i++) {
            Z val = F.mod(valsA[i] + giants[i].y * valsB[i]);
            // Restores the x^s common denominator removed before merging leaves.
            Z scale = F.power(F.mod(hheads[i] * F.inv(xs[i])), s);
            moments[pattern] += F.mod(val * scale * F.inv(valsD[i]));
        }
    }
    Result out{rho, htail.back()};
    for (size_t k = 0; k < 5; k++)
        out[2 + k] = F.mod(moments[k]);
    return out;
}

#ifndef RADICAL_BLOCK_NO_MAIN
int main(int argc, char **argv) {
    try {
        const int repeat = argc == 2 ? std::stoi(argv[1]) : 3;
        if (argc > 2 || repeat < 1)
            throw std::runtime_error("usage: radical_block [repetitions]");
        unsigned long n;
        Z p, b, c;
        while (std::cin >> n >> p >> b >> c) {
            std::vector<double> times;
            Result out;
            for (int i = 0; i < repeat; i++) {
                auto start = std::chrono::steady_clock::now();
                out = blocked(n, p, b, c);
                times.push_back(
                    std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
                        .count());
            }
            std::sort(times.begin(), times.end());
            double median = (times[(repeat - 1) / 2] + times[repeat / 2]) / 2;
            std::cout << "{\"n\":" << n << ",\"p\":" << p << ",\"seconds\":" << std::setprecision(9)
                      << median << ",\"results\":[";
            for (size_t k = 0; k < out.size(); k++) {
                if (k)
                    std::cout << ',';
                std::cout << out[k];
            }
            std::cout << "]}" << std::endl;
        }
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
#endif
