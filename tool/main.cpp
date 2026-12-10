#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <queue>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <filesystem>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>
#include <omp.h>
using namespace std;
using Clock=chrono::steady_clock;
auto started=Clock::now();
void logmsg(const string&s){cerr<<fixed<<setprecision(3)<<chrono::duration<double>(Clock::now()-started).count()<<"s "<<s<<'\n';}
double envd(const char*k,double v){const char*x=getenv(k);return x?stod(x):v;}
int envi(const char*k,int v){return int(envd(k,v));}
#include "sequence.hpp"
struct DSU {
    vector<int>parent,size;
    explicit DSU(int n):parent(n),size(n,1){iota(parent.begin(),parent.end(),0);}
    int find(int a) {
        while(a!=parent[a]){parent[a]=parent[parent[a]];a=parent[a];}
        return a;
    }
    void join(int a,int b) {
        a=find(a);b=find(b);if(a==b)return;
        if(size[a]<size[b]||(size[a]==size[b]&&a>b))swap(a,b);
        parent[b]=a;size[a]+=size[b];
    }
};
constexpr uint32_t KSPACE=2985984, NKEY=2*KSPACE+248832;
const int shapes[3][6]={{0,1,2,3,4,5},{0,1,3,4,6,7},{0,1,2,3,4,4}};
struct Seed {uint32_t key,pos;};
uint64_t mix(uint64_t x) {
    x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;
    x^=x>>27;x*=0x94d049bb133111ebULL;
    return x^(x>>31);
}
vector<Seed> seeds(const Protein&p,int cap=0) {
    vector<Seed>result;
    int n=p.seq.size();
    for(int shape=0;shape<3;shape++)for(int i=0;i+shapes[shape][5]<n;i++) {
        uint32_t key=0,mask=0;
        int counts[12]={},max_count=0;
        bool valid=true;
        for(int j=0;j<(shape==2?5:6);j++) {
            int a=red[p.seq[i+shapes[shape][j]]];
            if(a>=12){valid=false;break;}
            key=key*12+a;mask|=1<<a;
            max_count=max(max_count,++counts[a]);
        }
        if(valid&&max_count<=3&&__builtin_popcount(mask)>=3)
            result.push_back({key+shape*KSPACE,uint32_t(i)});
    }
    if(cap>0&&int(result.size())>cap) {
        nth_element(result.begin(),result.begin()+cap,result.end(),[](auto a,auto b){
            auto x=mix(a.key),y=mix(b.key);
            return x==y?a.pos<b.pos:x<y;
        });
        result.resize(cap);result.shrink_to_fit();
    }
    sort(result.begin(),result.end(),[](auto a,auto b){return tie(a.key,a.pos)<tie(b.key,b.pos);});
    return result;
}
struct Index {
    vector<uint32_t> start;
    vector<uint64_t> posts;
    vector<vector<Seed>> cached;
    int cap;
    Index(const vector<Protein>&p,int cap_):start(NKEY+1),cached(p.size()),cap(cap_) {
        #pragma omp parallel for schedule(dynamic,16)
        for(size_t i=0;i<p.size();i++) cached[i]=seeds(p[i],cap);
        for(auto&v:cached) for(auto s:v) start[s.key+1]++;
        for(uint32_t i=1;i<=NKEY;i++) {
            uint64_t v=uint64_t(start[i])+start[i-1];
            if(v>UINT32_MAX) throw runtime_error("Seed index exceeds 32-bit capacity");
            start[i]=v;
        }
        posts.resize(start.back());
        vector<uint32_t>at=start;
        for(uint32_t i=0;i<p.size();i++)
            for(auto s:cached[i]) posts[at[s.key]++]=(uint64_t(i)<<32)|s.pos;
    }
};
struct Aln {int score=0,qi=0,qj=0,ti=0,tj=0;};
// Row-wise affine-gap local dynamic programming, restricted to a seed-derived band.
Aln alignpair(const Protein&a,const Protein&b,int diag,int band,int bias=0) {
    int n=a.seq.size(),m=b.seq.size();
    vector<int>h(m+1,0),v(m+1,-1000000),si(m+1),sj(m+1),vi(m+1),vj(m+1);
    Aln best;
    int prevlo=1,prevhi=0;
    for(int i=1;i<=n;i++) {
        int lo=max(1,i+diag-band),hi=min(m,i+diag+band);
        if(lo>hi)continue;
        int d=(lo-1>=prevlo&&lo-1<=prevhi)?h[lo-1]:0;
        int di=si[lo-1],dj=sj[lo-1];
        int left=0,lefti=i,leftj=lo-1,e=-1000000,ei=0,ej=0;
        for(int j=lo;j<=hi;j++) {
            int up=(j>=prevlo&&j<=prevhi)?h[j]:0;
            int upi=si[j],upj=sj[j];
            int oldv=(j>=prevlo&&j<=prevhi)?v[j]:-1000000;
            if(up-11>=oldv-1){v[j]=up-11;vi[j]=upi;vj[j]=upj;}
            else v[j]=oldv-1;
            if(left-11>=e-1){e=left-11;ei=lefti;ej=leftj;}
            else e--;
            int val=d+subst[a.seq[i-1]][b.seq[j-1]]-bias,ii=di,jj=dj;
            if(d==0){ii=i-1;jj=j-1;}
            if(v[j]>val){val=v[j];ii=vi[j];jj=vj[j];}
            if(e>val){val=e;ii=ei;jj=ej;}
            if(val<=0){val=0;ii=i;jj=j;}
            h[j]=val;si[j]=ii;sj[j]=jj;
            if(val>best.score)best={val,ii,i,jj,j};
            d=up;di=upi;dj=upj;left=val;lefti=ii;leftj=jj;
        }
        prevlo=lo;prevhi=hi;
    }
    return best;
}
struct Edge {int a,b;float score,cov;};
vector<vector<int>> candidates(const vector<Protein>&p,const Index&idx,int ns,const vector<char>*wanted=nullptr) {
    int n=p.size();bool rescue=wanted!=nullptr;
    int maxpost=envi("CEDAR_MAX_POST",max(200,min(1200,n/3)))*(rescue?3:1);
    int top=rescue?480:envi("CEDAR_CANDIDATES",max(80,min(128,ns*4)));
    vector<vector<int>>result(n);
    int landmarks=min(ns,24);
    vector<int>landmark(ns,-1);
    for(int i=0;i<landmarks;i++)landmark[(int64_t(i)*ns)/landmarks]=i;
    #pragma omp parallel
    {
        vector<int>stamp(n,-1),touched;
        vector<float>votes(n);
        vector<pair<float,int>>rank;
        vector<pair<float,int>>per_species(landmarks);
        #pragma omp for schedule(dynamic,8)
        for(int a=0;a<n;a++) {
            if(wanted&&!(*wanted)[a])continue;
            touched.clear();rank.clear();
            auto dense_seeds=rescue?seeds(p[a],0):vector<Seed>{};
            const auto&ss=rescue?dense_seeds:idx.cached[a];
            uint32_t lastkey=UINT32_MAX;
            for(auto s:ss) {
                if(s.key==lastkey)continue;
                lastkey=s.key;
                uint32_t lo=idx.start[s.key],hi=idx.start[s.key+1],freq=hi-lo;
                if(freq==0)continue;
                uint32_t step=1;
                if(freq>uint32_t(maxpost)) {
                    // Recurrent words can belong to genuine ubiquitous gene
                    // families. Keep a bounded, genome-spanning sample, while
                    // still suppressing words widespread across unrelated genes.
                    if(freq>uint32_t(n/8))continue;
                    uint32_t keep=rescue?192:64;
                    step=max(1u,(freq+keep-1)/keep);
                    lo+=mix(s.key)%step;
                }
                float wt=(s.key>=2*KSPACE?0.3f:1.f)/sqrt(1.f+freq/16.f);
                int prev=-1;
                for(uint32_t z=lo;z<hi;z+=step) {
                    int b=idx.posts[z]>>32;
                    if(b==a||b==prev)continue;
                    prev=b;
                    if(stamp[b]!=a){stamp[b]=a;votes[b]=0;touched.push_back(b);}
                    votes[b]+=wt;
                }
            }
            fill(per_species.begin(),per_species.end(),make_pair(-1.f,-1));
            for(int b:touched) {
                float v=votes[b]/pow(double(min(p[a].seq.size(),p[b].seq.size())+50),0.35);
                rank.push_back({v,b});
                int sp=landmark[p[b].sp];
                if(sp>=0) {
                    auto&best=per_species[sp];
                    if(v>best.first||(v==best.first&&b<best.second))best={v,b};
                }
            }
            auto order=[](auto a,auto b){return a.first==b.first?a.second<b.second:a.first>b.first;};
            if(int(rank.size())>top){nth_element(rank.begin(),rank.begin()+top,rank.end(),order);rank.resize(top);}
            auto&out=result[a];out.reserve(rank.size()+24);
            for(auto [v,b]:rank)out.push_back(b);
            for(auto [v,b]:per_species)if(b>=0)out.push_back(b);
            sort(out.begin(),out.end());
            out.erase(unique(out.begin(),out.end()),out.end());
            out.shrink_to_fit();
        }
    }
    return result;
}
// Place the alignment band using coherent seed diagonals, then reject chance matches
// with a substitution-scored ungapped pass before doing dynamic programming.
struct Pre {int score=0,diag=0,band=48;};
Pre prescreen(const Protein&a,const Protein&b,const vector<Seed>&as,const vector<Seed>&bs,int bias=0) {
    vector<int>diags;
    size_t i=0,j=0;
    while(i<as.size()&&j<bs.size()) {
        if(as[i].key<bs[j].key) {i++;continue;}
        if(bs[j].key<as[i].key) {j++;continue;}
        size_t ii=i+1,jj=j+1;
        while(ii<as.size()&&as[ii].key==as[i].key)ii++;
        while(jj<bs.size()&&bs[jj].key==bs[j].key)jj++;
        if((ii-i)*(jj-j)<=64)
            for(size_t x=i;x<ii;x++)for(size_t y=j;y<jj;y++)
                diags.push_back(int(bs[y].pos)-int(as[x].pos));
        i=ii;j=jj;
    }
    Pre out;
    if(diags.empty())return out;
    sort(diags.begin(),diags.end());
    vector<pair<int,int>>freq;
    for(int d:diags) {
        if(freq.empty()||freq.back().second!=d)freq.push_back({1,d});
        else freq.back().first++;
    }
    sort(freq.begin(),freq.end(),[](auto a,auto b){return a.first==b.first?a.second<b.second:a.first>b.first;});
    int n=a.seq.size(),m=b.seq.size();
    vector<int>tested;
    for(auto [count,d]:freq) {
        if(tested.size()>=12)break;
        tested.push_back(d);
        int v=0,best=0;
        for(int x=max(0,-d);x<n&&x+d<m;x++) {
            v=max(0,v+subst[a.seq[x]][b.seq[x+d]]-bias);
            best=max(best,v);
        }
        if(best>out.score){out.score=best;out.diag=d;}
    }
    // Cover dense neighboring anchors and moderate indels without following
    // unrelated repeats to a distant diagonal.
    int lo=out.diag,hi=out.diag;
    for(auto [cnt,d]:freq)if(abs(d-out.diag)<160&&cnt>=2){lo=min(lo,d);hi=max(hi,d);}
    out.diag=(lo+hi)/2;
    out.band=max(40,(hi-lo)/2+32);
    return out;
}
#include "simd.hpp"
vector<Edge> search(const vector<Protein>&p,int ns) {
    if(ns==1)return {};
    int cap=envi("CEDAR_SEEDS",p.size()<20000?0:320);
    Index idx(p,cap);
    logmsg("index "+to_string(idx.posts.size())+" postings");
    auto cs=candidates(p,idx,ns);
    size_t nc=0;for(auto&v:cs)nc+=v.size();
    logmsg("directed candidates "+to_string(nc));
    vector<vector<Edge>>lists(omp_get_max_threads());
    double mincov=envd("CEDAR_COVERAGE",0.30);
    int full=envi("CEDAR_FULL",0),ungap=envi("CEDAR_UNGAPPED",35),aligned=0;
    bool simd=have_simd();
    auto run_jobs=[&](vector<AlignJob>&jobs,bool rescue) {
        sort(jobs.begin(),jobs.end(),[](auto a,auto b){return tie(a.band,a.b)<tie(b.band,b.b);});
        for(size_t off=0;off<jobs.size();off+=8) {
            int count=min(size_t(8),jobs.size()-off);
            array<Aln,8>aln{};
            if(simd&&count>=4)aln=align_eight(p,jobs.data()+off,count);
            else for(int k=0;k<count;k++){auto j=jobs[off+k];aln[k]=alignpair(p[j.a],p[j.b],j.diag,j.band,j.bias);}
            for(int k=0;k<count;k++) {
                auto j=jobs[off+k];auto x=aln[k];const auto&a=p[j.a];const auto&b=p[j.b];
                float acov=float(x.qj-x.qi)/max(size_t(1),a.seq.size());
                float bcov=float(x.tj-x.ti)/max(size_t(1),b.seq.size());
                float cov=min(acov,bcov);
                float norm=x.score/sqrt(double(a.seq.size())*b.seq.size());
                double floor=max(rescue?60.0:45.0,40.0+6.0*log2(max(1.0,double(a.seq.size())*b.seq.size()/2500.0)));
                if(x.score>=floor&&((cov>=mincov)||(max(acov,bcov)>=0.8&&x.score>=60))&&norm>=0.22)
                    lists[omp_get_thread_num()].push_back({min(j.a,j.b),max(j.a,j.b),norm,cov});
            }
        }
    };
    auto nominate=[&](int a,int b,vector<AlignJob>&jobs,const vector<Seed>*dense=nullptr) {
        int bias=composition_bias(p[a],p[b]);
        auto pre=prescreen(p[a],p[b],idx.cached[a],idx.cached[b],bias);
        if(dense&&pre.score>=20){auto bs=seeds(p[b],0);pre=prescreen(p[a],p[b],*dense,bs,bias);}
        if(pre.score<ungap)return;
        int band=full?max(p[a].seq.size(),p[b].seq.size())+abs(pre.diag):pre.band;
        jobs.push_back({a,b,pre.diag,band,bias});
    };
    #pragma omp parallel for schedule(dynamic,1) reduction(+:aligned)
    for(size_t a=0;a<p.size();a++) {
        vector<AlignJob>jobs;
        for(int b:cs[a]) {
            if(int(a)>b&&binary_search(cs[b].begin(),cs[b].end(),int(a)))continue;
            nominate(a,b,jobs);
        }
        aligned+=jobs.size();run_jobs(jobs,false);
    }
    vector<Edge>e;
    for(auto&v:lists){e.insert(e.end(),v.begin(),v.end());vector<Edge>().swap(v);}
    vector<char>wanted(p.size(),1);
    for(auto&x:e)if(p[x.a].sp!=p[x.b].sp&&x.cov>=mincov)wanted[x.a]=wanted[x.b]=0;
    int orphans=accumulate(wanted.begin(),wanted.end(),0);
    if(orphans&&ns>1&&envi("CEDAR_RESCUE",1)) {
        logmsg("sensitive search for "+to_string(orphans)+" proteins without a full-length cross-genome hit");
        auto rescue=candidates(p,idx,ns,&wanted);
        #pragma omp parallel for schedule(dynamic,1) reduction(+:aligned)
        for(size_t a=0;a<p.size();a++)if(wanted[a]) {
            vector<AlignJob>jobs;
            auto dense=idx.cap>0?seeds(p[a],0):vector<Seed>{};
            for(int b:rescue[a]) {
                if(idx.cap==0&&(binary_search(cs[a].begin(),cs[a].end(),b)||binary_search(cs[b].begin(),cs[b].end(),int(a))))continue;
                if(int(a)>b&&wanted[b]&&binary_search(rescue[b].begin(),rescue[b].end(),int(a)))continue;
                nominate(a,b,jobs,idx.cap>0?&dense:nullptr);
            }
            aligned+=jobs.size();run_jobs(jobs,true);
        }
        for(auto&v:lists)e.insert(e.end(),v.begin(),v.end());
    }
    logmsg("gapped alignments "+to_string(aligned));
    sort(e.begin(),e.end(),[](auto a,auto b){return tie(a.a,a.b)<tie(b.a,b.b);});
    size_t used=0;
    for(auto x:e) {
        if(used&&e[used-1].a==x.a&&e[used-1].b==x.b) {
            auto&old=e[used-1];if(tie(x.score,x.cov)>tie(old.score,old.cov))old=x;
        } else e[used++]=x;
    }
    e.resize(used);
    return e;
}
#include "partition.hpp"
int main(int argc,char**argv) {
    try {
        if(argc!=4)throw runtime_error("Usage: cedar archive output threads");
        size_t end=0;int threads=stoi(argv[3],&end);
        if(argv[3][end]!='\0'||threads<1)throw runtime_error("Thread count must be a positive integer");
        omp_set_dynamic(0);omp_set_num_threads(threads);
        init();int ns;auto p=readtar(argv[1],ns);
        logmsg("loaded "+to_string(p.size())+" proteins, "+to_string(ns)+" genomes");
        auto edges=search(p,ns);
        logmsg("aligned homolog pairs "+to_string(edges.size()));
        const char*dump=getenv("CEDAR_DUMP");
        if(dump) {
            ofstream f(dump);
            for(auto&x:edges)f<<x.a<<'\t'<<x.b<<'\t'<<setprecision(8)<<x.score<<'\t'<<x.cov<<'\n';
            ofstream ids(string(dump)+".ids");
            for(auto&x:p)ids<<x.id<<'\t'<<x.sp<<'\t'<<x.seq.size()<<'\n';
        }
        auto labels=partition(p,edges,ns);
        filesystem::path path(argv[2]);
        if(path.has_parent_path())filesystem::create_directories(path.parent_path());
        ofstream out(path);
        if(!out)throw runtime_error("Cannot open output");
        vector<int>group(p.size(),0);int ng=0;
        for(size_t i=0;i<p.size();i++) {
            int r=labels[i];
            if(r<0||r>=int(p.size()))throw runtime_error("Internal partition error");
            if(!group[r])group[r]=++ng;
            out<<"CG"<<setw(8)<<setfill('0')<<group[r]<<'\t'<<p[i].id<<'\n';
        }
        out.close();if(!out)throw runtime_error("Cannot finish output");
        logmsg("wrote "+to_string(ng)+" groups");
        return 0;
    } catch(const exception&e) {
        cerr<<"CedarGrove: "<<e.what()<<'\n';return 1;
    }
}
