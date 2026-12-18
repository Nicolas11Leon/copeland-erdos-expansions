// Ascending Soddy reflections, sorted coordinates, exact duplicate detection.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>
using U = std::uint64_t;
template<int N, int bits>
void census(std::array<int,N> root,int fixed,int limit) {
    constexpr U size=1ULL<<24;
    std::vector<U> seen(size);
    std::vector<bool> hit(limit+1);
    std::vector<std::array<int,N>> stack;
    U count=0;
    auto add=[&](const auto &v) {
        U key=0;
        for(int x:v) key=(key<<bits)+x;
        U i=(key*11400714819323198485ULL)>>(64-24);
        while(seen[i] && seen[i]!=key) i=(i+1)%size;
        if(seen[i]) return;
        seen[i]=key;
        if(++count>=size) throw "table full";
        for(int x:v) hit[x]=true;
        stack.push_back(v);
    };
    add(root);
    while(!stack.empty()) {
        auto v=stack.back();
        stack.pop_back();
        int sum=fixed;
        for(int x:v) sum+=x;
        for(int i=0;i<N;++i) {
            if(i && v[i]==v[i-1]) continue;
            int x=sum-2*v[i];
            if(x<=v[i] || x>limit) continue;
            auto w=v;
            w[i]=x;
            std::sort(w.begin(),w.end());
            add(w);
        }
    }
    int found=0,missing=0;
    for(int k=1;k<=limit;++k) {
        if(k%3==2 && hit[k]) throw "bad residue";
        if(k%3!=2 && !hit[k]) ++missing;
        found+=hit[k];
    }
    std::cout<<N<<" coordinates, fixed="<<fixed<<" limit="<<limit
             <<" states="<<count<<" found="<<found<<" missing="<<missing<<std::endl;
}
int main(){
    census<5,12>({0,0,1,1,1},0,2500);
    census<4,14>({0,1,1,3},1,10000);
}
