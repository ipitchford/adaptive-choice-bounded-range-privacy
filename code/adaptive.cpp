// Certified adaptive one-sided profile on x=i*h/m, h=p/q.
// g++ -O3 -std=c++20 -ffp-contract=off -fno-fast-math adaptive.cpp -lgmpxx -lgmp -o adaptive
#include <gmpxx.h>
#pragma STDC FP_CONTRACT OFF
#include <bit>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cassert>
#include <algorithm>
#include <vector>
#include <iostream>
#include <iomanip>
#include <limits>
#include <string>
#include <fstream>
using namespace std;
using I=int64_t;
static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
double up(double x) { // Nonnegative, bounded arguments only.
    if(x==0) return 0x1p-1074;
    return bit_cast<double>(bit_cast<uint64_t>(x)+1);
}
double dn(double x) {
    if(x<=0) return 0;
    return bit_cast<double>(bit_cast<uint64_t>(x)-1);
}
struct Range{ double l,u; };
// exp(P/Q), with P/Q <= 500 and P,Q exactly representable.
Range expo(I P, I Q) {
    if (!P) return {1,1};
    double h=double(P)/double(Q); int t=0;
    while(h>0.5){h*=0.5;t++;}
    double l=dn(h),r=up(h), a=1,b=1;
    for(int j=24;j>=1;j--){
        a=dn(1+dn(dn(l*a)/j));
        b=up(1+up(up(r*b)/j));
    }
    b=up(b+1e-24); // remainder <= 3/25!
    while(t--){a=dn(a*a); b=up(b*b);}
    return {a,b};
}
struct Line { double a,b; int i; }; // a-b*y
I fallbacks=0;
// Sign of (a-b)*(c-d)-(e-f)*(g-h). Filtered double precision, exact GMP fallback.
// Inputs nonnegative. Products below 10^226. Guard 32*machine epsilon + 1e-290.
int det(double a,double b,double c,double d,double e,double f,double g,double h){
    double v=(a-b)*(c-d), w=(e-f)*(g-h), z=v-w;
    #ifndef EXACT
    if(abs(z)>0x1p-47*(abs(v)+abs(w))+1e-290) return z>0?1:-1;
    #endif
    fallbacks++;
    return sgn((mpq_class(a)-mpq_class(b))*(mpq_class(c)-mpq_class(d))-
               (mpq_class(e)-mpq_class(f))*(mpq_class(g)-mpq_class(h)));
}
// Lines a,b,c with decreasing slope magnitudes. Retain b iff t(a,b)<t(b,c).
bool bad(Line a,Line b,Line c){
    return det(a.a,b.a,b.b,c.b,b.a,c.a,a.b,b.b)>=0;
}
bool next_wins(Line a,Line b,double y){
    return det(a.b,b.b,y,0,a.a,b.a,1,0)>=0;
}
struct Bounds {double low,high;};
int main(int argc,char **argv){
    #ifdef NDEBUG
    #error Assertions must be enabled
    #endif
    if(argc<5){cerr<<"usage: adaptive n p q m [prefix] [brute]\n";return 2;}
    auto n=stoi(argv[1]),p=stoi(argv[2]),q=stoi(argv[3]),m=stoi(argv[4]);
    string pref=(argc>5 ? argv[5]:""); bool brute=(argc>6);
    assert(1<=n&&n<=10000 && 1<=m&&m<=50000
        && 1<=p&&p<=1000000 && 1<=q&&q<=1000000 && p<=q);
    volatile double half=0.5; assert(fegetround()==FE_TONEAREST && 0x1p-1022*half>0);
    auto cap=[&](int j){
        I sj=1; while(sj*sj<j) sj++;
        return int(min<I>(I(j)*m,(I(j)*p*m+8*q-1)/(8*q)+5*sj*m));
    };
    int K=cap(n); I Q=I(q)*m;
    assert(K<=10000000 && I(K+m+1)*p<=500*Q);
    vector<Range> Y(K+m+2);
    for(int i=0;i<=K+m+1;i++) Y[i]=expo(I(i)*p,Q);
    for(int i=1;i<=K+m+1;i++) assert(Y[i-1].u<Y[i].l);
    Range r=Y[m];
    double dl=dn(r.l-1), dh=up(r.u-1);
    assert(dl>9e-7 && r.u<3);
    double C=up(up(r.u/dl)*up(double(p)/(4*Q)));
    vector<Range> pr(m+1);
    for(int i=0;i<=m;i++) pr[i]={
        dn(dn(r.l-Y[i].u)/dh),dn(dn(Y[i].l-1)/dh)}; // both lower probabilities
    pr[0]={1,0}; pr[m]={0,1};
    vector<Bounds> A(K+3*m+4),B(A.size()); auto *a=A.data()+m,*b=B.data()+m;
    int last=0;
    vector<Line> lines, hull;
    cout<<setprecision(17);
    for(int j=1;j<=n;j++){
        int k=cap(j);
        for(int i=last+1;i<=k+m+1;i++)
            a[i]={0,i>(j-1)*m?0:min(a[last].high,1e-20)};
        for(int i=1;i<=m;i++){
            a[-i]={dn(dn(Y[i].l-1+a[i].low)/Y[i].u),up(up(Y[i].u-1+a[i].high)/Y[i].l)};
            a[-i].high=max(a[-i].high,a[1-i].high);
        }
        lines.clear(); hull.clear(); double J=0;
        for(int i=-m;i<=k;i++){
            assert(a[i].high>=a[i+m].high);
            assert(a[i].high>=a[i+1].high && a[i+m].high>=a[i+m+1].high);
            double sl=up(a[i].high-a[i+1].high), sr=dn(dn(a[i+m].high-a[i+m+1].high)/r.u);
            double lift=up(C*up(max(0.,sl-sr)));
            double d=a[i].high-a[i+m].high;
            double al=up(up(a[i].high+up(up(d)/dl))+max(J,lift));
            double be=dn(dn(dn(d)/dh)*(i<0?Y[-i].l:dn(1/Y[i].u)));
            assert(al<1e7 && be<1e7 && al>=0 && be>=0);
            lines.push_back({al,be,i}); J=lift;
        }
        auto cmp=[](Line x,Line y){return x.b>y.b;};
        if(!is_sorted(lines.begin(),lines.end(),cmp)) sort(lines.begin(),lines.end(),cmp);
        for(auto t:lines){
            if(!hull.empty()&&hull.back().b==t.b){
                if(hull.back().a>=t.a) continue;
                hull.pop_back();
            }
            while(hull.size()>=2&&bad(hull[hull.size()-2],hull.back(),t)) hull.pop_back();
            hull.push_back(t);
        }
        size_t z=0;
        for(int i=0;i<=k;i++){
            double y=Y[i].l;
            while(z+1<hull.size()&&next_wins(hull[z],hull[z+1],y)) z++;
            Line t=hull[z];
            if(brute) for(auto s:lines) assert(!next_wins(t,s,y)||next_wins(s,t,y));
            int w=clamp(t.i,i-m,i);
            b[i].high=up(max(0.,t.a-dn(t.b*y)));
            b[i].high=min(b[i].high,i?b[i-1].high:1.);
            auto prob=pr[i-w];
            b[i].low=dn(dn(prob.l*a[w].low)+dn(prob.u*a[w+m].low));
            assert(b[i].low<=b[i].high);
        }
        swap(a,b);last=k;
        if(j==n||j==10||j==100||j==1000){
            int low=-1,high=last+1;
            for(int i=0;i<=last;i++){
                if(a[i].low>up(1e-6)) low=i;
                if(a[i].high<dn(1e-6)) high=min(i,high);
            }
            cout<<"n "<<j<<" h "<<p<<"/"<<q<<" m "<<m<<" nodes "<<last+1
                <<" eps1e-6 ["<<max(0,low)<<","<<high<<"]*"<<p<<"/"<<Q
                <<" approx "<<double(max(0,low))*p/Q<<" "<<double(high)*p/Q
                <<" at 0 "<<a[0].low<<" "<<a[0].high<<" fallbacks "<<fallbacks<<"\n"<<flush;
            if(!pref.empty()){
                ofstream out(pref+to_string(j)+".csv");
                assert(out.good());
                out<<"index,x_approx,low,high\n"<<setprecision(17);
                for(int i=0;i<=last;i++)out<<i<<","<<double(i)*p/Q<<","<<a[i].low<<","<<a[i].high<<"\n";
                out.close(); assert(out.good());
            }
        }
    }
}
