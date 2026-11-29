// Native Tate-input specialization (C=1) of Decru, ePrint 2026/2661,
// Algorithm 2, lines 1-4, with Algorithm 1, lines 1-8, including reflection.
// Optional paired benchmark: compile with -DCOMPARE_BLOCKED and add -lflint.
// Input lines: N p b c. Requires a valid pointed Tate curve over F_p of
// exact odd order N >= 11 with gcd(N,p-1)=1. No extra points are pushed.
// Timing includes extraction of the radical and conversion of the outputs
// to affine coordinates; the projective algorithm itself needs no inversions.
// Build: g++ -O3 -std=c++17 radical_projective.cpp -lgmpxx -lgmp -o radical_projective
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

using Z = mpz_class;
static Z inv(const Z& x, const Z& m) {
    Z y;
    if(!mpz_invert(y.get_mpz_t(),x.get_mpz_t(),m.get_mpz_t()))
        throw std::runtime_error("noninvertible quantity in fixture");
    return y;
}
static Z powmod(const Z& x,const Z& e,const Z& m) {
    Z y;
    mpz_powm(y.get_mpz_t(),x.get_mpz_t(),e.get_mpz_t(),m.get_mpz_t());
    return y;
}
using Output = std::array<Z,7>; // b', c', r, t, u, s, signed root alpha
static Output projective(unsigned long n,const Z& p,const Z& b,const Z& c) {
    if(n < 11 || !(n&1)) throw std::runtime_error("expected odd N >= 11");
    const unsigned long h=(n-1)/2;
    const Z a1=1-c, a3=-b;
    auto red=[&](const Z& x) -> Z {
        Z y; mpz_mod(y.get_mpz_t(),x.get_mpz_t(),p.get_mpz_t()); return y;
    };
    Z gamma,mu,Gamma2;
    std::vector<Z> e(n-1); // first holds running products of eta in reverse index order
    {
        std::vector<Z> x(h+1), d(h+1);
        x[2]=b; x[3]=c; d[2]=d[3]=1;
        // Algorithm 2, line 2.
        for(unsigned long k=4;k<=h;k++) {
            const Z t=(a3*d[k-1])%p, sq=(x[k-1]*x[k-1])%p;
            const Z a=(t*(t+a1*x[k-1]))%p;
            x[k]=(a*d[k-2]-x[k-2]*sq)%p;
            d[k]=(sq*d[k-2])%p;
        }
        // Lemma 3.6(2) gives the input product at constant cost.
        const Z dd=(b*x[h])%p;
        const Z prod=(dd*dd%p)*(d[h-1]*d[h]%p)%p;
        mu=(a3*a3%p)*prod%p;
        for(unsigned long k=2;k<=h;k++) d[k]=(mu*d[k])%p;
        Z pref=1;
        e[n-2]=1;
        for(unsigned long k=2;k<=h;k++) {
            pref=(pref*d[k])%p;
            e[n-1-k]=pref;
        }
        const Z scaled=(mu*pref)%p;
        gamma=powmod(red(-scaled*scaled),inv(Z(n),p-1),p);
        for(unsigned long k=2;k<=h;k++) x[k]=(gamma*x[k])%p;
        Gamma2=x[2];
        for(unsigned long k=h+1;k<=n-2;k++) {
            pref=(pref*d[n-k])%p;
            e[n-1-k]=pref;
        }
        Z running=gamma;
        for(unsigned long i=1;i<=n-2;i++) {
            if(i!=1) running=(running*x[std::min(i,n-i)])%p;
            e[i]=(e[i]*running)%p;
        }
    }
    const Z lambda=(e[1]*e[n-2])%p;
    std::vector<Z> pairs(n-2);
    Z sum2=0;
    for(unsigned long i=1;i<=n-3;i++) {
        pairs[i]=(e[i]*e[i+1])%p;
        sum2+=pairs[i];
    }
    // Reflection (Lemma 3.1). Accumulate products exactly and reduce at end
    // as in the affine baseline. There is no arithmetic modulo 2^wordsize.
    Z sum1=e[h],sum11=0,sum12=0,sum3=0,sumU=0, sumSInterior=-e[h];
    for(unsigned long i=1;i<=h-1;i++) {
        const Z si=e[i]+e[n-1-i], ui=e[i]+e[n-2-i];
        sum1+=si;
        if(i>=2) sumSInterior+=si;
        sumU+=ui;
        mpz_addmul(sum11.get_mpz_t(),si.get_mpz_t(),si.get_mpz_t());
        Z pair_sum=pairs[i]+pairs[n-2-i];
        mpz_addmul(sum12.get_mpz_t(),ui.get_mpz_t(),pair_sum.get_mpz_t());
        if(i<=h-2) {
            const Z wi=e[i]+e[n-3-i];
            pair_sum=pairs[i+1]+pairs[n-2-i];
            mpz_addmul(sum3.get_mpz_t(),wi.get_mpz_t(),pair_sum.get_mpz_t());
        }
    }
    sum1%=p; sum2%=p;
    sum11=(sum11-(n-4)*lambda)%p;
    sum12=(sum12-lambda*sumU)%p;
    sum3=(sum3-lambda*sumSInterior)%p;
    const Z last=e[n-2], g=(mu*e[1])%p, g2=g*g%p, g3=g2*g%p,g5=g2*g3%p;
    const Z V=(mu*mu*sum3-mu*g*last*last-g2*last)%p;
    const Z ms2=mu*sum2%p;
    const Z T1=(g*(sum1-last)+ms2)%p, T2=(g3-mu*V)%p;
    const Z U=(T2+3*Gamma2*sum1*g2)%p;
    const Z S=Gamma2*(g*(2*sum1+last)-ms2)%p;
    const Z R=(2*Gamma2*T1*T2+Gamma2*Gamma2*g2*(3*(sum1*sum1-sum11)*g-2*mu*sum12))%p;
    // Algorithm 2, line 4, input scale C=1.
    const Z Bn=g*(2*b*g5+2*a1*S*g3+2*S*S*g-3*R)%p;
    const Z Cn=2*U*(U-g*(a1*g2+2*S))%p, scale=2*U*U%p;
    // Batch convert b',c',u,r,s and the scaled radical to affine output.
    const Z factor=inv(scale*g5*mu,p);
    const Z iscale=factor*g5%p*mu%p, ig5=factor*scale%p*mu%p;
    const Z imu=factor*scale%p*g5%p;
    const Z half=(p+1)/2, u=red(U*ig5*g2), s=red(S*ig5*g3), r=red(R*ig5*half);
    const Z t=red(half*(u*(3*r-b-a1*s-s*s)+b-a1*r));
    return {red(Bn*iscale),red(Cn*iscale),r,t,u,s,red(gamma*imu)};
}
#ifdef COMPARE_BLOCKED
#define RADICAL_BLOCK_NO_MAIN
#include "radical_block.cpp"

static Output blocked_pointed(unsigned long n,const Z& p,const Z& b,const Z& c) {
    Z alpha;
    Result v=blocked(n,p,b,c,&alpha);
    auto red=[&](const Z& x) -> Z {
        Z y; mpz_mod(y.get_mpz_t(),x.get_mpz_t(),p.get_mpz_t()); return y;
    };
    const Z ai=inv(alpha,p), ai2=ai*ai%p, a1=1-c, half=(p+1)/2;
    const Z last=v[1], S1=b*v[2]%p, S11=b*b*v[3]%p;
    const Z S2=(b*ai*v[4]-b*last)%p,S12=b*b*ai*v[5]%p;
    const Z S3=(ai2*ai*v[6]-ai2*last*last-ai*last)%p;
    const Z u=red(1+3*S1-S3), s=red(2*S1-S2);
    const Z r=red((S1+S2)*(1-S3)+3*half*(S1*S1-S11)-S12);
    const Z t=red(half*(u*(3*r-b-a1*s-s*s)+b-a1*r));
    const Z ui=inv(u,p);
    return {red((b+a1*s+s*s-3*r)*ui*ui),red(1-(a1+2*s)*ui),r,t,u,s,alpha};
}
#endif
int main(int argc,char** argv) {
    try {
        const int reps=argc>1 ? std::stoi(argv[1]) : 3;
        if(reps<1 || argc>2) throw std::runtime_error("usage: radical_projective [repetitions]");
        unsigned long n; Z p,b,c;
        while(std::cin>>n>>p>>b>>c) {
            Output out;
            std::vector<double> secs;
#ifdef COMPARE_BLOCKED
            std::vector<double> bs;
            for(int i=0;i<reps;i++) {
                Output block_out;
                for(int k=0;k<2;k++) {
                    bool do_block=((i+k)%2 != 0);
                    const auto start=std::chrono::steady_clock::now();
                    if(do_block) block_out=blocked_pointed(n,p,b,c); else out=projective(n,p,b,c);
                    const auto end=std::chrono::steady_clock::now();
                    (do_block ? bs : secs).push_back(std::chrono::duration<double>(end-start).count());
                }
                if(out!=block_out) throw std::runtime_error("pointed methods disagree");
            }
            auto samples=[&](const std::vector<double>& v) {
                std::cout<<"[";
                for(size_t k=0;k<v.size();k++) std::cout<<(k?",":"")<<std::setprecision(12)<<v[k];
                std::cout<<"]";
            };
            auto median=[](std::vector<double> a) {
                std::sort(a.begin(),a.end()); return (a[(a.size()-1)/2]+a[a.size()/2])/2;
            };
            std::cout<<"{\"n\":"<<n<<",\"p\":"<<p<<",\"b\":"<<b<<",\"c\":"<<c
                     <<",\"decru_samples_seconds\":";
            samples(secs);
            std::cout<<",\"block_samples_seconds\":";
            samples(bs);
            std::cout<<",\"decru_seconds\":"<<median(secs)<<",\"block_seconds\":"<<median(bs)
                     <<",\"decru_over_block\":"<<median(secs)/median(bs)<<",\"output\":[";
#else
            for(int i=0;i<reps;i++) {
                auto start=std::chrono::steady_clock::now();
                out=projective(n,p,b,c);
                secs.push_back(std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count());
            }
            std::sort(secs.begin(),secs.end());
            std::cout<<"{\"n\":"<<n<<",\"seconds\":"<<std::setprecision(9)
                     <<(secs[(reps-1)/2]+secs[reps/2])/2<<",\"output\":[";
#endif
            for(size_t i=0;i<out.size();i++) std::cout<<(i?",":"")<<out[i];
            std::cout<<"]}"<<std::endl;
        }
    } catch(const std::exception& ex) { std::cerr<<ex.what()<<"\n"; return 1; }
}
