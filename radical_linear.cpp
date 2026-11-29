// Native reference for the five radical moments on Tate normal form.
// Input lines: N p b c (decimal). Assumes odd N >= 7, gcd(N,p-1)=1.
// Output per line: a JSON object; result order matches radical_bench.py.
// Compile: g++ -std=c++17 -O3 radical_linear.cpp -lgmpxx -lgmp -o radical_linear
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <gmpxx.h>

using Integer = mpz_class;
using Result = std::array<Integer, 7>;

static Integer inverse(const Integer& a, const Integer& m) {
    Integer out;
    if (!mpz_invert(out.get_mpz_t(), a.get_mpz_t(), m.get_mpz_t()))
        throw std::runtime_error("noninvertible input (check fixture)");
    return out;
}

static Integer power(const Integer& a, const Integer& e, const Integer& p) {
    Integer out;
    mpz_powm(out.get_mpz_t(), a.get_mpz_t(), e.get_mpz_t(), p.get_mpz_t());
    return out;
}

static Result linear(unsigned long n, const Integer& p, const Integer& b,
                     const Integer& c) {
    if (!(n & 1) || n < 7)
        throw std::runtime_error("expected an odd degree of at least seven");
    const auto half = (n-1)/2;
    const Integer a1 = (1-c) % p;
    const Integer a3 = -b;

    // Projective x_k=X_k/D_k, using Algorithm 2 of ePrint 2026/2661
    // with scale C=1. Generate only one point of each +/- pair.
    std::vector<Integer> xs(half+1), ds(half+1), prefixes(half+1);
    xs[2]=b; xs[3]=c; ds[2]=1; ds[3]=1;
    Integer t, square, tmp;
    for (unsigned long k=4; k<=half; ++k) {
        t = (a3*ds[k-1]) % p;
        square = (xs[k-1]*xs[k-1]) % p;
        tmp = (t*(t+a1*xs[k-1])) % p;
        xs[k] = (tmp*ds[k-2] - xs[k-2]*square) % p;
        ds[k] = (square*ds[k-2]) % p;
    }

    // Montgomery batch inversion of all nontrivial denominators.
    Integer den = 1;
    for (unsigned long k=4; k<=half; ++k) {
        prefixes[k] = den;
        den = (den*ds[k]) % p;
    }
    den = inverse(den,p);
    for (unsigned long k=half; k>=4; --k) {
        tmp = (den*prefixes[k]) % p;
        xs[k] = (xs[k]*tmp) % p;
        den = (den*ds[k]) % p;
    }
    Integer half_product = b;
    for (unsigned long k=2; k<=half; ++k)
        half_product = (half_product*xs[k]) % p;
    Result out{};
    out[0] = inverse(half_product*half_product,p);
    const Integer exponent = inverse(Integer(n), p-1);
    const Integer alpha = p - power(out[0], exponent, p);
    for (unsigned long k=2; k<=half; ++k)
        xs[k] = (xs[k]*alpha) % p;

    // h_i updates and the five raw sums. GMP addmul accumulates unreduced
    // sums; final reduction is exact and saves one division per addition.
    Integer prev = alpha, current, pair = 0, old_pair = 0;
    out[2] = alpha;
    out[3] = alpha*alpha;
    for (unsigned long i=2; i<=n-2; ++i) {
        current = (prev*xs[std::min(i,n-i)]) % p;
        pair = (prev*current) % p;
        out[2] += current;
        mpz_addmul(out[3].get_mpz_t(), current.get_mpz_t(), current.get_mpz_t());
        out[4] += pair;
        mpz_addmul(out[5].get_mpz_t(), pair.get_mpz_t(), prev.get_mpz_t());
        if (i>=3)
            mpz_addmul(out[6].get_mpz_t(), old_pair.get_mpz_t(), current.get_mpz_t());
        mpz_swap(old_pair.get_mpz_t(), pair.get_mpz_t());
        mpz_swap(prev.get_mpz_t(), current.get_mpz_t());
    }
    out[1] = prev;
    for (auto& a: out)
        mpz_mod(a.get_mpz_t(), a.get_mpz_t(), p.get_mpz_t());
    return out;
}

int main(int argc, char** argv) {
    try {
        const int reps = argc == 2 ? std::stoi(argv[1]) : 3;
        if (reps<1 || argc>2)
            throw std::runtime_error("usage: radical_linear [positive-repeat-count]");
        unsigned long n;
        Integer p,b,c;
        while (std::cin>>n>>p>>b>>c) {
            std::vector<double> timings;
            Result result;
            for (int k=0; k<reps; ++k) {
                const auto start = std::chrono::steady_clock::now();
                result = linear(n,p,b,c);
                const auto end = std::chrono::steady_clock::now();
                timings.push_back(std::chrono::duration<double>(end-start).count());
            }
            std::sort(timings.begin(),timings.end());
            const auto median=(timings[(reps-1)/2]+timings[reps/2])/2;
            std::cout<<"{\"n\":"<<n<<",\"p\":"<<p<<",\"seconds\":"
                     <<std::setprecision(9)<<median<<",\"results\":[";
            for (size_t i=0; i<result.size(); ++i)
                std::cout<<(i?",":"")<<result[i];
            std::cout<<"]}\n";
        }
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<"\n";
        return EXIT_FAILURE;
    }
}
