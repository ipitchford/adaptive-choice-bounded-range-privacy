// Independent small-range limit experiment, integer arithmetic.
// g++ -O3 -std=c++20 blocks.cpp -o blocks && ./blocks
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <vector>
#include <cassert>
#include <cstdlib>
using namespace std;
using I = int64_t;
using X = __int128_t;
constexpr int N=1024, M=8192, K=4*32*M;
constexpr I D=I(1)<<40;
#ifdef NDEBUG
#error Keep checks enabled
#endif
struct Line{
    I a,b;
    int j;
    I operator()(int x) const{return a+b*x;}
};
bool bad(Line x,Line y,Line z) {
    return X(x.a-y.a)*(z.b-y.b)>=X(y.a-z.a)*(y.b-x.b);
}
int main(){
    vector<I> a(K+2*M+1),b(a.size());
    auto f=a.data()+M, g=b.data()+M;
    vector<Line> lines,st; lines.reserve(K+M+1); st.reserve(K+M+1);
    I slack=0;
    int prev=0;
    cout<<"k,M,last_index,twice_trap_sum,accumulated_ceiling\n";
    for(int k=1;k<=N;k++){
        int s=1; while(s*s<k)++s;
        int last=min(k,4*s)*M;
        for(int i=prev+1;i<=last+M;i++) f[i]=0;
        for(int i=1;i<=M;i++) f[-i]=f[i]+i*(D/M);
        lines.clear(); st.clear();
        for(int j=-M;j<=last;j++){
            assert(0<=f[j] && f[j]<=32*D);
            I slope=f[j+M]-f[j];
            assert(abs(slope)<=2*D);
            lines.push_back({M*f[j]-slope*j,slope,j});
        }
        auto cmp=[](Line x,Line y){return x.b<y.b;};
        if(!is_sorted(lines.begin(),lines.end(),cmp)) sort(lines.begin(),lines.end(),cmp);
        for(auto l:lines){
            if(!st.empty() && st.back().b==l.b){
                if(st.back().a>=l.a)continue;
                st.pop_back();
            }
            while(st.size()>=2 && bad(st[st.size()-2],st.back(),l))st.pop_back();
            st.push_back(l);
        }
        size_t z=0; I err=0,twice=0;
        for(int i=0;i<=last;i++){
            while(z+1<st.size() && st[z+1](i)>=st[z](i)) ++z;
            I win=st[z](i);
            I val=(st[z].j<=i && i<=st[z].j+M)?win:M*f[i];
            assert(val>=0 && win>=val);
            g[i]=val/M;
            err=max(err,(win-M*g[i]+M-1)/M);
            assert(0<=g[i] && g[i]<=31*D);
            twice+=g[i];
            assert(twice<4000000000000000000LL);
        }
        twice=twice*2-g[0]-g[last];
        slack+=err;
        assert(slack<1000000000000LL);
        if((k&(k-1))==0) cout<<k<<","<<M<<","<<last<<","<<twice<<","<<slack<<"\n"<<flush;
        prev=last;swap(f,g);
    }
}
