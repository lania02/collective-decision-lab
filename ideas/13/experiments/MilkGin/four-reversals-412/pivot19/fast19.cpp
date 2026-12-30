// Reliability with two omitted edges. Exact integer arithmetic, n<=19.
// Derived from PR #7 (raederhans 3a9f31a) pivot/fast.cpp.  Changes:
//   - N raised from 18 to 19;
//   - MinGW LLP64 bridge for 64-bit limb/weight conversions in gmpxx;
//   - OpenMP tasks over the first three recursion levels of branch (same exact integer sums);
//   - optional per-thread Windows heaps for global new/delete (avoid allocator contention).
// The serial arithmetic and output format are otherwise unchanged.
#include <algorithm>
#include <array>
#include <cassert>
#include <ctime>
#include <omp.h>
#include <string>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <iostream>
#include <memory>
#include <utility>
#include <vector>
#include <gmpxx.h>
#ifdef _WIN32
#include <windows.h>
namespace {
thread_local HANDLE tl_heap = nullptr;
void* pool_alloc(size_t n){
    if(!tl_heap) tl_heap = HeapCreate(0, 0, 0);
    void* p = HeapAlloc(tl_heap, 0, n + 16);
    if(!p) throw std::bad_alloc();
    *reinterpret_cast<HANDLE*>(p) = tl_heap;
    return static_cast<char*>(p) + 16;
}
void pool_free(void* q){
    if(!q) return;
    char* p = static_cast<char*>(q) - 16;
    HANDLE h = *reinterpret_cast<HANDLE*>(p);
    HeapFree(h, 0, p);
}
}
void* operator new(size_t n){ return pool_alloc(n); }
void* operator new[](size_t n){ return pool_alloc(n); }
void operator delete(void* p) noexcept { pool_free(p); }
void operator delete[](void* p) noexcept { pool_free(p); }
void operator delete(void* p, size_t) noexcept { pool_free(p); }
void operator delete[](void* p, size_t) noexcept { pool_free(p); }
#endif
#ifdef NDEBUG
#error Assertions must be enabled.
#endif
using namespace std;
using Z=mpz_class;
using I=int64_t;
// MinGW uses 32-bit long, while gmpxx only overloads long; bridge 64-bit limbs explicitly.
inline Z z_i64(I x){
    uint64_t u=x<0?(uint64_t)(-(x+1))+1:(uint64_t)x;
    Z r=(unsigned long)(u>>32);
    r<<=32;
    r+=(unsigned long)(u&0xffffffffULL);
    return x<0?-r:r;
}
inline void add_i64(Z& c,I x){c+=z_i64(x);}
constexpr int N=19, K=43, MAXD=N*(N-1)*(N-2)/2;
constexpr I BASE=I(1)<<K, HALF=BASE/2;
int n, binom[N+1][N+1], digits[N+1][N+1];
int bin(int i,int j){return i>=0&&j>=0&&i>=j?binom[i][j]:0;}
int C(int j){return j*(j-1)/2;}
int gain(int d,int k){return C(n-1-d)-C(n-1-d-k);}
int padded(int length){return (length+7)&~7;}
struct Val {
    int len=0;
    unique_ptr<I[]> a;
    void init(int l, int w, bool op, bool zero=false){
        len=padded(l);
        int size=len*w*(op?3:2);
        if(zero)a.reset(new I[size]());
        else a.reset(new I[size]);
    }
};
using Vec=vector<Val>;
Vec H[N];
int r;
array<omp_lock_t,4096> locks;
Z A,B;
struct Hist {int c[N+1]={},len=0;};
Hist plusone(Hist y,int d){
    ++y.c[d];++y.len;return y;
}
int rankof(const Hist& v){
    int rank=0,k=0;
    for(int j=0;j<=n-v.len;j++){
        int old=k;k+=v.c[j];
        if(j && old!=k)rank+=binom[j+k][j]-binom[j+old][j];
    }
    assert(k==v.len);
    return rank;
}
struct Move {int idx, count, shift, weight;};
using Moves=vector<Move>;
vector<Hist> rs;
vector<Moves> acts;
void getmoves(const Hist& h,Hist& v,int d,int k,int e,int w,Moves& a){
    if(d>n-1-r){
        a.push_back({rankof(v),k,e,w});return;
    }
    int m=h.c[d];
    for(int j=0;j<=m;j++){
        v.c[d]+=m-j;v.c[d+1]+=j;
        getmoves(h,v,d+1,k+j,e+j*(n-2-d),w*binom[m][j]*(j%2?-1:1),a);
        v.c[d]-=m-j;v.c[d+1]-=j;
    }
}
template<class F> void rows(Hist h,int start,int size,int limit,F& f){
    if(h.len==size){f(h);return;}
    for(int j=start;j<=limit;j++)rows(plusone(h,j),j,size,limit,f);
}
int topdegree(const Hist& y,const Hist& q){
    int m=y.len+q.len,e=0,extra=0,room=2;
    for(int j=0;j<=n-m;j++){
        e+=q.c[j]*gain(j,m-1)+y.c[j]*gain(j,q.len);
        int ct=min(room,y.c[j]);room-=ct;
        extra+=ct*max(n-2-j-q.len,0);
    }
    return e+extra;
}
// Every state stores signed base-2^K digits in separate coefficient arrays.
template<bool check> inline void normalize(I* __restrict dst,I* __restrict src,int len,int stride,int limbs){
    for(int j=0;j<limbs-1;j++){
        const int idx=j*stride;
        #pragma omp simd
        for(int i=0;i<len;i++){
            I x=src[i+idx]+HALF;
            src[i+idx+stride]+=x>>K;
            dst[i+j*len]=(x&(BASE-1))-HALF;
        }
    }
    auto* last=src+(limbs-1)*stride;
    if(check){
        for(int i=0;i<len;i++)assert(-HALF<=last[i]&&last[i]<HALF);
    }
    memcpy(dst+(limbs-1)*len,last,sizeof(I)*len);
}
Z packed(const Val& v,int tag,int limbs){
    const int jump=256;
    Z x=0;
    for(int i=v.len-1;i>=0;--i){
        x<<=jump;
        Z c=0;
        for(int j=limbs-1;j>=0;--j){
            c<<=K;
            add_i64(c,v.a[(tag*limbs+j)*v.len+i]);
        }
        x+=c;
    }
    return x;
}
void emit(int y,int inY,int inR,const Val& v,int limbs,Z& a,Z& b){
    if(inY>2)return;
    int k=inY+inR,shift=gain(0,k)+k*(n-2);
    for(int g=1;g<=2;g++){
        I w=I(bin(g,inY))*bin(n-1-g,k-g)*bin(n-1-k,y-inY);
        if(!w)continue;
        if((k-g)%2)w=-w;
        Z term=packed(v,g==1,limbs);
        term*=z_i64(w);
        term<<=(256*shift);
        if(g==1)a+=term; else b+=term;
    }
}
void contribute(const Hist& y,int i,const Val& v,int width,Z& a,Z& b){
    int m=r+y.len;
    const auto& q=rs[i];
    if(m==n-1)emit(y.len,y.c[1],q.c[1],v,width,a,b);
    int w=-1;
    Hist both;
    both.len=m;
    for(int j=0;j<=n-m;j++){
        both.c[j]=y.c[j]+q.c[j];
        w*=binom[both.c[j]][y.c[j]];
    }
    int rank=rankof(both);
    auto& dst=H[m][rank];
    auto* lock=&locks[rank%locks.size()];
    omp_set_lock(lock);
    int destwidth=digits[m][0];
    assert(width<=destwidth);
    if(!dst.a)dst.init(topdegree({},both)+1,destwidth,false,true);
    int len=min(dst.len,v.len);
    for(int c=0;c<2;c++)for(int j=0;j<width;j++){
        I* __restrict out=dst.a.get()+(c*destwidth+j)*dst.len;
        const I* __restrict in=v.a.get()+(c*width+j)*v.len;
        #pragma omp simd
        for(int k=0;k<len;k++)out[k]+=w*in[k];
        for(int k=len;k<v.len;k++)assert(!in[k]);
    }
    omp_unset_lock(lock);
}
template<bool useO,bool needO>
inline void step(I* __restrict x,I* __restrict z,I* __restrict o,
                 const I* __restrict a,const I* __restrict b,const I* __restrict h,
                 int len,int s,I w,I k){
    #pragma omp simd
    for(int i=0;i<len;i++){
        I ax=w*a[i];
        x[i]+=ax;
        z[i]+=w*b[i]-k*ax;
        if(useO && needO)o[i]+=w*h[i];
    }
    if(useO||needO){
        #pragma omp simd
        for(int i=0;i<len;i++){
            if(needO)o[i+s]+=w*a[i];
            if(useO)z[i+s]+=w*h[i];
        }
    }
}
template<bool useO,bool needO>
void extend(const Vec& prev,const Hist& y,int d,Vec& data,Z& a,Z& b){
    int m=y.len+r,cnt=binom[n-y.len][r];
    const int width=digits[r][y.len],old=digits[r][y.len-1];
    data.resize(cnt);
    int g[N],s[N];
    for(int k=0;k<=r;k++){g[k]=gain(d,k);s[k]=n-2-d-k;}
    static thread_local I buf[3*7*(MAXD+128)];
    for(int i=0;i<cnt;i++){
        Val& v=data[i];
        v.init(topdegree(y,rs[i])+1,width,needO);
        int len=v.len, stride=len+64;
        assert(width<=7 && old<=width && stride<=MAXD+128);
        int sz=stride*width;
        memset(buf,0,sizeof(I)*(needO?3:2)*sz);
        for(const Move& f:acts[i]){
            int k=f.count,sh=f.shift+g[k];
            const Val& u=prev[f.idx];
            assert(u.len+sh+max(s[k],0)<=stride);
            for(int j=0;j<old;j++){
                I *x=buf+sh+j*stride;
                const I* p=u.a.get()+j*u.len;
                step<useO,needO>(x,x+sz,needO?x+2*sz:nullptr,p,p+old*u.len,
                     useO?p+2*old*u.len:nullptr,u.len,s[k],f.weight,k);
            }
        }
        for(int t=0;t<(needO?3:2);t++){
            I* base=buf+t*sz;
            normalize<true>(v.a.get()+t*len*width,base,len,stride,width);
            for(int j=0;j<width;j++)
                for(int k=len;k<stride;k++)assert(base[j*stride+k]==0);
        }
        contribute(y,i,v,width,a,b);
    }
    (void)m;
}
void build(const Vec& prev,Hist y,int d,Vec& data,Z& a,Z& b){
    y=plusone(y,d);
    bool need=d<n-r-y.len;
    if(y.len==1){
        if(need)extend<false,true>(prev,y,d,data,a,b);
        else extend<false,false>(prev,y,d,data,a,b);
    }else{
        if(need)extend<true,true>(prev,y,d,data,a,b);
        else extend<true,false>(prev,y,d,data,a,b);
    }
}
void branch(const Vec& prev,Hist y,int d,Z& a,Z& b){
    Vec data;
    build(prev,y,d,data,a,b);
    y=plusone(y,d);
    for(int e=d;e<=n-r-y.len-1 && r+y.len<n-1;e++)
        branch(data,y,e,a,b);
}
struct Acc { Z a,b; };
void branch_task(const Vec& prev,Hist y,int d,Acc& acc,int depth){
    Vec data;
    build(prev,y,d,data,acc.a,acc.b);
    y=plusone(y,d);
    int last=n-r-y.len-1;
    if(r+y.len>=n-1 || last<d)return;
    int cnt=last-d+1;
    if(depth<3 && cnt>1){
        vector<Acc> kids(cnt);
        #pragma omp taskgroup
        {
            for(int idx=0;idx<cnt;idx++){
                int e=d+idx;
                #pragma omp task firstprivate(e,idx) shared(data,kids,y)
                branch_task(data,y,e,kids[idx],depth+1);
            }
        }
        for(auto& k:kids){acc.a+=k.a;acc.b+=k.b;}
    }else{
        for(int e=d;e<=last;e++) branch_task(data,y,e,acc,depth+1);
    }
}
void run(int rr){
    r=rr;
    int w=digits[r][0];
    if(r==n-1)assert(H[r].size()==size_t(n));
    for(auto& h:H[r]){
        Val temp;
        temp.init(h.len,w,false);
        for(int j=0;j<2;j++)normalize<true>(temp.a.get()+j*w*h.len,h.a.get()+j*w*h.len,h.len,h.len,w);
        h=move(temp);
    }
    if(r==n-1){for(int i=0;i<=r;i++)emit(0,0,i,H[r][i],w,A,B);return;}
    int cnt=binom[n-1][r];
    rs.clear(); rs.resize(cnt);
    acts.clear();acts.resize(cnt);
    auto f=[&](Hist h){
        Hist b;b.len=r;
        int i=rankof(h);
        rs[i]=h;
        getmoves(h,b,0,0,0,1,acts[i]);
    };
    rows({},0,r,n-1-r,f);
    for(int i=0;i<n-r;i++){
        Vec level;
        build(H[r],{},i,level,A,B);
        if(r>n-3)continue;
        #pragma omp parallel
        {
            #pragma omp for schedule(dynamic,1)
            for(int j=i;j<=n-r-2;j++){
                Acc acc;
                branch_task(level,plusone({},i),j,acc,0);
                #pragma omp critical
                {A+=acc.a; B+=acc.b;}
            }
        }
    }
    Vec().swap(H[r]);
}
void output(Z packed,int degree,int off,int div){
    Z base=Z(1)<<256,half=base/2,sum=0;
    cout<<"[";
    for(int i=-off;i<=degree;i++){
        Z d=((packed+half)&(base-1))-half;
        packed=(packed-d)>>256;
        assert(mpz_divisible_ui_p(d.get_mpz_t(),div));
        d/=div;
        if(i<0){assert(d==0); continue;}
        sum+=d;
        if(i)cout<<",";
        cout<<d;
    }
    assert(packed==0 && sum==1);
    cout<<"]";
}
int main(int argc,char** argv){
    if(argc!=2)return 1;
    n=stoi(argv[1]);if(n<4||n>N)return 1;
    static_assert(sizeof(I)>=8);
    binom[0][0]=1;
    Z fact=1;
    for(int j=1;j<=n;j++){
        binom[j][0]=binom[j][j]=1;
        for(int k=1;k<j;k++)binom[j][k]=binom[j-1][k]+binom[j-1][k-1];
    }
    for(int i=0;i<n;i++){
        if(i)fact*=i;
        for(int y=0;y<n-i;y++){
            int m=i+y;
            Z norm=(fact*max(1,max(C(m),y)))<<(C(i)+i*y);
            digits[i][y]=(mpz_sizeinbase(norm.get_mpz_t(),2)+1+K-1)/K;
        }
    }
    for(auto& l:locks)omp_init_lock(&l);
    for(int m=0;m<n;m++)H[m].resize(binom[n][m]);
    H[0][0].init(1,1,false,true);
    H[0][0].a[0]=1;
    double t0=omp_get_wtime();
    for(int j=0;j<n;j++){
        run(j);
        cerr<<n<<" r="<<j<<" wall "<<omp_get_wtime()-t0<<" cpu "<<double(clock())/CLOCKS_PER_SEC<<endl;
    }
    int num=n*C(n-1),s=4*(n-2);
    cout<<"[";output(A-(n-2)*B,num-s,s,C(n-2));cout<<",";
    output(B,num-s+1,s-1,1);cout<<"]\n";
}

