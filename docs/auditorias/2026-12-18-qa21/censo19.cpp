// Independent finite enumeration. Compile with g++ -O3 -std=c++17.
#include <cstdint>
#include <iostream>
#include <numeric>
using U = std::uint64_t;
bool prime(U n) {
    if(n<2 || n%2==0) return n==2;
    for(U i=3;i*i<=n;i+=2) if(n%i==0) return false;
    return true;
}
U pow2(U e, U q) {
    // p>=7 after the order test, hence q<=10^10/7 and products fit uint64.
    U r=1;
    for(U x=2;e;e>>=1,x=x*x%q) if(e&1) r=r*x%q;
    return r;
}
int main(){
    constexpr U N=10000000000ULL;
    U eligible=0,total=0,hits=0;
    for(U p=3;p*p<=N;p+=2) {
        if(!prime(p)) continue;
        U t=1;
        for(U x=2;x!=1;x=2*x%p) ++t;
        if(t%2==0) continue;
        ++eligible;
        U q=2+t;
        if(q<=p) q+=2*t*((p-q)/(2*t)+1);
        for(;q<=N/p;q+=2*t) {
            ++total;
            if(pow2(p-2,q)!=1 || !prime(q)) continue;
            std::cout<<p<<' '<<q<<' '<<p*q<<'\n';
            ++hits;
        }
    }
    std::cout<<"eligible candidates hits "<<eligible<<' '<<total<<' '<<hits<<'\n';
}
