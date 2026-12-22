// Exact layered recurrence for adjacent shocks. C++17, clang.
#include <algorithm>
#include <cstring>
#include <sys/mman.h>
#include <memory>
#include <stdexcept>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <thread>
#include <atomic>
#include <string>
#include <vector>
using namespace std;
using U=uint64_t;
using V=__uint128_t;
using S=string;
constexpr int MAXD=2500;
int choose[20][20],N;
int width(int s){return s<=9?1:s<=13?2:s<=16?3:4;}
atomic<long long> used{0};
struct Pool{
    vector<pair<void*,size_t>> chunks;
    U *ptr=nullptr;
    int left=0;
    U* reserve(int len){
        if(!ptr || len>left){
            left=chunks.empty()?16384:131072;
            size_t size=left*sizeof(U);
            if((used+=size)>22000000000LL)throw runtime_error("memory guard");
            void* q=mmap(nullptr,size,PROT_READ|PROT_WRITE,MAP_PRIVATE|MAP_ANON,-1,0);
            if(q==MAP_FAILED)throw bad_alloc();
            chunks.emplace_back(q,size);ptr=(U*)q;
        }
        U* a=ptr;ptr+=len;left-=len;return a;
    }
    ~Pool(){for(auto [q,size]:chunks){munmap(q,size);used-=size;}}
};
thread_local Pool* pool;
struct Poly{
    int lo=0,len=0,w=1;
    const U *c=nullptr;
};
struct Sum{
    alignas(16) U data[4*MAXD];
    int w,top=0;
    bool narrow;
    explicit Sum(int s):w(width(s)),narrow(s<=12){}
    void add(const Poly& p,int shift,int mult){
        int pos=p.lo+shift;
        assert(shift>=0 && pos+p.len<=MAXD && p.w<=w);
        if(pos+p.len>top){
            fill(data+w*top,data+w*(pos+p.len),0);
            top=pos+p.len;
        }
        U *a=data+w*pos;
        const U *b=p.c;
        if(p.w==0){
            for(int i=0;i<p.len;i++){
                int32_t v;
                memcpy(&v,(const char*)b+4*i,4);
                if(w==1)a[i]+=U(mult)*U(v);
                else{
                    assert(w==2);
                    V z=V(a[2*i])+(V(a[2*i+1])<<64)+V(mult)*V(v);
                    a[2*i]=U(z);a[2*i+1]=U(z>>64);
                }
            }
        }else if(w==1){
            if(mult==1)for(int i=0;i<p.len;++i)a[i]+=b[i];
            else if(mult==-1)for(int i=0;i<p.len;++i)a[i]-=b[i];
            else for(int i=0;i<p.len;++i)a[i]+=U(mult)*b[i];
        }else if(w==2){
            for(int i=0;i<p.len;i++,a+=2,b+=p.w){
                U hi=p.w==1?0-(b[0]>>63):b[1];
                V x=V(b[0])+(V(hi)<<64);
                V z=V(a[0])+(V(a[1])<<64)+V(mult)*x;
                a[0]=U(z);a[1]=U(z>>64);
            }
        }else{
            for(int i=0;i<p.len;i++,a+=w,b+=p.w){
                U ext=0-(b[p.w-1]>>63);
                U x[4]={b[0],p.w>=2?b[1]:ext,p.w>=3?b[2]:ext,p.w>=4?b[3]:ext};
                V carry=0;
                for(int j=0;j<w;++j){
                    V z=V(mult<0?~x[j]:x[j])*abs(mult)+a[j]+carry;
                    if(!j && mult<0)z+=abs(mult);
                    a[j]=U(z);carry=z>>64;
                }
            }
        }
    }
    bool zero(int i){for(int j=0;j<w;++j)if(data[i*w+j])return false;return true;}
    void restore(const Poly& p){
        if(p.w>=0){add(p,0,1);return;}
        assert(w==-p.w);
        U raw[4*MAXD];
        auto u=(const unsigned char*)p.c;
        for(int i=0;i<p.len;i+=16){
            int b=*u++;
            assert(b>=1 && b<=8*w);
            for(int j=i;j<min(i+16,p.len);j++){
                memset(raw+j*w,(u[b-1]&128)?255:0,8*w);
                memcpy(raw+j*w,u,b);u+=b;
            }
        }
        add(Poly{p.lo,p.len,w,raw},0,1);
    }
    Poly finish(bool compact=false,bool pack=false){
        while(top&&zero(top-1))--top;
        int l=0;while(l<top&&zero(l))++l;
        if(pack){
            unsigned char buf[33*MAXD];
            int count=0;
            for(int i=l;i<top;i+=16){
                int b=1;
                for(int j=i;j<min(top,i+16);j++){
                    auto u=(const unsigned char*)(data+j*w);
                    int t=8*w;
                    while(t>b && (u[t-1]==((u[t-2]&128)?255:0)))--t;
                    b=t;
                }
                buf[count++]=b;
                for(int j=i;j<min(top,i+16);j++){
                    memcpy(buf+count,data+j*w,b);count+=b;
                }
            }
            auto dest=pool->reserve((count+7)/8);
            memcpy(dest,buf,count);
            return Poly{l,top-l,-w,dest};
        }
        int widthOut=w;
        if(compact && w==2){
            widthOut=1;
            for(int i=l;i<top;i++)if(data[2*i+1]!=0-(data[2*i]>>63)){widthOut=2;break;}
        }
        // An exact signed 32-bit representation is used only below layer 13.
        if(compact && widthOut==1 && narrow){
            U mx=0;
            for(int i=l;i<top;i++){
                U y=data[w*i];
                mx |= y^(0-(y>>63));
            }
            if(mx<(U(1)<<31)){
                U* buf=pool->reserve((top-l+1)/2);
                for(int i=l;i<top;i++){
                    uint32_t v=data[w*i];
                    memcpy((char*)buf+4*(i-l),&v,4);
                }
                return Poly{l,top-l,0,buf};
            }
        }
        static thread_local U tmp[5][4*MAXD];
        U* buf=compact?pool->reserve((top-l)*widthOut):tmp[w==1?0:w];
        if(widthOut==w)copy(data+w*l,data+w*top,buf);
        else for(int i=l;i<top;i++)buf[i-l]=data[2*i];
        return Poly{l,top-l,widthOut,buf};
    }
};
const U unity=1; const Poly one{0,1,1,&unity};
int tag(int v){return v>>5;}
int deg(int v){return v&31;}
void canon(S& a,S& b){
    int seen=0,keep=0;
    for(int v:a){keep|=seen&tag(v);seen|=tag(v);}
    for(int v:b){keep|=seen&tag(v);seen|=tag(v);}
    for(auto &v:a)v&=31+32*keep;
    for(auto &v:b)v&=31+32*keep;
    sort(a.begin(),a.end());sort(b.begin(),b.end());
}
// Split equal-value groups. All elements in first go to A, rest to B.
template<class Visit> void split(const S& src,int i,S& a,S& b,int mult,Visit& visit,int goal=-1){
    if(goal>=0 && (int(b.size())>goal || int(b.size()+src.size()-i)<goal))return;
    if(i==src.size()){visit(a,b,mult);return;}
    int j=i+1;
    while(j<src.size()&&src[j]==src[i])j++;
    int l=a.size(),r=b.size();
    b.append(j-i,src[i]);
    for(int k=0;k<=j-i;++k){
        split(src,j,a,b,mult*choose[j-i][k],visit,goal);
        if(k<j-i){a.push_back(src[i]);b.pop_back();}
    }
    a.resize(l); b.resize(r);
}
struct Table{
    vector<Poly> out;
    vector<unique_ptr<Pool>> pools;
    vector<S> aa,bb;
    int modes;
};
Table tbl[19][19][2],saved[19][19];
int phase, target;
int passId,passes=1;

bool keepMinimum(int z){
    if(passes==1)return true;
    int k=z<=9?0:z==10?1:z==11?2:z==12?3:z==13?4:5;
    return passId==k;
}
thread_local const Poly* prior=nullptr;
// Colexicographic ranking of multisets. Tagged vertices are sorted last.
int rankpart(const S& x,int low,int count){
    int v=0;
    for(int i=0;i<count;i++){
        int r=deg(x[i])-low+i;
        assert(r>=i && r<=17);
        v+=choose[r][i+1];
    }
    return v;
}
const Poly& solve(const S& a,const S& b,int mode);
Poly compute(const S& a,const S& b,int mode,bool compact=false){
    Sum sum(a.size()+b.size());
    if(a.empty()){
        // Pin a second block if the disjoint missing pair is still live.
        bool pin=tag(b.back())!=0;
        assert(!pin || !mode);
        S z=b,x,y;
        if(pin){x.push_back(z.back()); z.pop_back();}
        auto visit=[&](const S& f,const S& r,int mult){
            if(f.empty() || int(r.size())!=target)return;
            if(passes>1){
                int mn=100;
                for(int j=pin;j<f.size();j++)mn=min(mn,deg(f[j]));
                if(!keepMinimum(mn))return;
            }
            if(pin){
                S g=f;sort(g.begin(),g.end());
                sum.add(solve(g,r,1),0,-mult);
            }else{
                sum.add(solve(f,r,mode),0,-mult);

            }
        };
        split(z,0,x,y,1,visit,target);
        if(!target && mode)sum.add(solve(a,b,0),0,1);
        if(target)sum.restore(*prior);
    }else{
        int v=a.back();
        S f=a,z,cut,rest;
        f.pop_back();
        for(int x:b) if(tag(x)&tag(v))rest.push_back(x);else z.push_back(x);
        auto visit=[&](const S& c,const S& r,int mult){
            int j=c.size(),shift=j*deg(v)-j*(j+1)/2;
            S g=f,t=r;
            for(int u:c){assert(deg(u)); t.push_back(u-1);shift+=deg(u)-1;}
            if(tag(v))canon(g,t);else sort(t.begin(),t.end());
            sum.add(solve(g,t,mode),shift,(j&1)?-mult:mult);
        };
        split(z,0,cut,rest,1,visit);
    }
    return sum.finish(compact,phase && a.empty() && target+1<int(b.size()));
}
const Poly& solve(const S& a,const S& b,int mode){
    if(b.empty())return one;
    int s=a.size()+b.size(),l=a.size();
    if(l&&tag(a.back())){
        static thread_local Poly transient[19];
        transient[s]=compute(a,b,mode);return transient[s];
    }
    int t=tag(b.back())!=0;
    const auto& h=(!t && !mode && phase)?saved[s][l]:tbl[s][l][t];
    int i,j;
    if(t){
        assert(b.size()>=2 && tag(b[b.size()-2])==2 && mode==0);
        i=!a.empty() && a[0]==N-1;
        assert(!l || (a[0]>=N-2 && a.back()<=N-1 && (l==1 || a[1]==N-1)));
        int z=b.size()-2;
        int u=deg(b[z])-(s-2),v=deg(b[z+1])-(s-2);
        assert(0<=u&&u<=v&&v<=N-s);
        j=rankpart(b,s-1,z)*choose[N-s+2][2]+u+choose[v+1][2];
    }else{
        i=rankpart(a,s-1,l);
        j=rankpart(b,s-1,b.size());
    }
    size_t at=(i*h.bb.size()+j)*h.modes;
    assert(i<h.aa.size() && j<h.bb.size() && at<h.out.size());
    return h.out[at];
}
void lists(vector<S>& vec,int low,int count,S suffix=""){
    if(!count){vec.push_back(suffix);return;}
    for(int hi=low;hi<N;hi++){
        if(count==1)vec.push_back(S(1,hi)+suffix);
        else{
            // Enumerate prefixes in colex order with upper bound hi.
            auto rec=[&](auto&& self,int left,int limit,S z)->void{
                if(!left){vec.push_back(z);return;}
                for(int p=low;p<=limit;p++)self(self,left-1,p,S(1,p)+z);
            };
            rec(rec,count-1,hi,S(1,hi)+suffix);
        }
    }
}
void build(int s,int l,int t){
    int r=s-l;
    if(t&&(r<2||!phase))return;
    auto& h=tbl[s][l][t];
    Table prev=std::move(h);
    h=Table{};
    h.modes=1;
    if(!t){
        lists(h.aa,s-1,l);lists(h.bb,s-1,r);
    }else{
        if(l)h.aa.push_back(S(1,N-2)+S(l-1,N-1));
        h.aa.push_back(S(l,N-1));
        vector<S> ord;lists(ord,s-1,r-2);
        for(auto& z:ord)for(int v=s-2;v<=N-2;v++)for(int u=s-2;u<=v;u++)
            h.bb.push_back(z+char(64+u)+char(64+v));
    }
    size_t len=h.aa.size()*h.bb.size();
    h.out.resize(len*h.modes);
    atomic<size_t> cur{0};
    for(int i=0;i<18;i++)h.pools.emplace_back(new Pool);
    auto worker=[&](int id){
        pool=h.pools[id].get();
        while(true){
            auto i=cur.fetch_add(16);
            if(i>=len)return;
            for(auto j=i;j<min(i+16,len);j++)
                for(int m=0;m<h.modes;m++){
                    if(!t && l && !keepMinimum(h.aa[j/h.bb.size()][0]))continue;
                    bool drop=phase && !t && l && h.aa[j/h.bb.size()][0]==s-1;
                    pool=h.pools[id+9*drop].get();
                    if(!l && target)prior=&prev.out.at(j);
                    h.out[j*h.modes+m]=compute(h.aa[j/h.bb.size()],h.bb[j%h.bb.size()],t?0:phase,true);}
        }
    };
    vector<thread> jobs;
    for(int j=1;j<9&&j*32<len;j++)jobs.emplace_back(worker,j);
    worker(0);
    for(auto& job:jobs)job.join();
}
void graph(int n,bool left){
    S q=left?S{1,1,2,2}:S{3,1,2};
    q.resize(n,0);
    S a,b,z;
    int degree=0;
    for(int i=0;i<n;i++){
        int d=n-1-__builtin_popcount(q[i]);
        degree+=d*(d-1)/2;
        (i?z:a).push_back(32*q[i]+d);
    }
    sort(z.begin(),z.end());
    Sum total(n);
    auto visit=[&](const S& g,const S& r,int mult){
        S f=g;sort(f.begin(),f.end());
        total.add(solve(f,r,0),0,mult);
    };
    split(z,0,a,b,1,visit);
    auto ans=total.finish();
    cout<<left<<" "<<degree<<" "<<ans.w<<" "<<ans.lo;
    for(int i=0;i<ans.len*ans.w;i++)cout<<" "<<ans.c[i];
    cout<<endl;
}
int main(int argc,char**argv){
    static_assert(__BYTE_ORDER__==__ORDER_LITTLE_ENDIAN__);
    if(argc!=2)return 1;
    N=stoi(argv[1]);assert(N>=5&&N<=18);
    for(int i=0;i<=18;i++){
        choose[i][0]=choose[i][i]=1;
        for(int j=1;j<i;j++)choose[i][j]=choose[i-1][j]+choose[i-1][j-1];
    }
    for(phase=0;phase<2;phase++){
        for(int r=0;r<N;r++){
            target=r;
            // At r, empty tables of size r are final. Consume the tagged one.
            if(phase && r>=2){
                for(int l=1;l+r<N;l++){
                    build(r+l,l,1);
                    tbl[r+l-1][l-1][1]=Table{};
                }
            }
            passes=(phase && r>=5 && r<=8)?6:1;
            for(passId=0;passId<passes;passId++){
            for(int l=1;l+r<N;l++){
                int s=l+r;
                // Pinned first vertex reduces to the unmarked (l-1,r) table.
                build(s,0,1);
                if(phase && r && l>1)tbl[s-1][l-1][0].pools.resize(9);
                if(phase)cerr<<"pre "<<r<<" "<<l<<" "<<used.load()<<endl;
                if(r)build(s,l,0);
                build(s,0,0);
                if(r){
                    if(!phase && (l==1||s>=N-1))
                        saved[s-1][l-1]=std::move(tbl[s-1][l-1][0]);
                    if(l!=1 || passId+1==passes)tbl[s-1][l-1][0]=Table{};
                }
            }
            if(phase && r)tbl[N-1][N-1-r][0]=Table{};
            }
            passes=1;

            if(!phase && r){
                saved[N-1][N-1-r]=std::move(tbl[N-1][N-1-r][0]);
                tbl[N-1][N-1-r][0]=Table{};
            }
            if(phase && r==0)for(int s=1;s<N-2;s++)saved[s][0]=Table{};
            cerr<<"phase "<<phase<<" r "<<r<<" pool "<<used.load()<<endl;
        }
    }
    phase=1;graph(N,true);graph(N,false);
}
