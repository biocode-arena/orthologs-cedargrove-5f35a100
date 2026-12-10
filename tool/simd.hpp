// Eight independent banded affine-gap local alignments run in AVX2 lanes.
// The recurrence and start-coordinate propagation match the scalar routine.
struct AlignJob {int a,b,diag,band,bias=0;};
#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>
struct alignas(32) VRow {__m256i v;};
__attribute__((target("avx2")))
array<Aln,8> align_eight(const vector<Protein>&p,const AlignJob*job,int count) {
    array<Aln,8>result{};
    int width=0,n=0;
    alignas(32) int lens[8]={},diags[8]={},bands[8]={},penalties[8]={};
    const uint8_t*seq[8]={};
    for(int lane=0;lane<count;lane++) {
        width=max(width,job[lane].band);n=max(n,int(p[job[lane].a].seq.size()));
        lens[lane]=p[job[lane].b].seq.size();diags[lane]=job[lane].diag;bands[lane]=job[lane].band;
        seq[lane]=p[job[lane].b].seq.data();penalties[lane]=job[lane].bias;
    }
    int w=2*width+1;
    const __m256i zero=_mm256_setzero_si256(),one=_mm256_set1_epi32(1),open=_mm256_set1_epi32(11),neg=_mm256_set1_epi32(-1000000);
    vector<VRow>h(w+2),h2(w+2),v(w+2),v2(w+2),si(w+2),si2(w+2),sj(w+2),sj2(w+2),vi(w+2),vi2(w+2),vj(w+2),vj2(w+2);
    for(int k=0;k<w+2;k++){h[k].v=h2[k].v=si[k].v=si2[k].v=sj[k].v=sj2[k].v=vi[k].v=vi2[k].v=vj[k].v=vj2[k].v=zero;v[k].v=v2[k].v=neg;}
    __m256i best=zero,bi=zero,bj=zero,bei=zero,bej=zero;
    __m256i diagv=_mm256_load_si256(reinterpret_cast<const __m256i*>(diags));
    __m256i lenv=_mm256_load_si256(reinterpret_cast<const __m256i*>(lens));
    __m256i bandv=_mm256_load_si256(reinterpret_cast<const __m256i*>(bands));
    __m256i biasv=_mm256_load_si256(reinterpret_cast<const __m256i*>(penalties));
    alignas(32) int qbase[8],validq[8],indices[8];
    for(int i=1;i<=n;i++) {
        for(int lane=0;lane<8;lane++) {
            bool valid=lane<count&&i<=int(p[job[lane].a].seq.size());
            validq[lane]=valid?-1:0;
            qbase[lane]=valid?21*int(p[job[lane].a].seq[i-1]):420;
        }
        __m256i qmask=_mm256_load_si256(reinterpret_cast<const __m256i*>(validq));
        __m256i iv=_mm256_set1_epi32(i),istart=_mm256_set1_epi32(i-1);
        __m256i left=zero,lefti=iv,leftj=zero,e=neg,ei=zero,ej=zero;
        for(int k=1;k<=w;k++) {
            int offset=k-width-1;
            for(int lane=0;lane<8;lane++) {
                int j=i+diags[lane]+offset;
                indices[lane]=qbase[lane]+((j>0&&j<=lens[lane])?seq[lane][j-1]:20);
            }
            __m256i jv=_mm256_add_epi32(diagv,_mm256_set1_epi32(i+offset));
            __m256i valid=_mm256_and_si256(qmask,_mm256_and_si256(_mm256_cmpgt_epi32(jv,zero),_mm256_cmpgt_epi32(_mm256_add_epi32(lenv,one),jv)));
            valid=_mm256_and_si256(valid,_mm256_cmpgt_epi32(bandv,_mm256_set1_epi32(abs(offset)-1)));
            __m256i subs=_mm256_i32gather_epi32(&subst[0][0],_mm256_load_si256(reinterpret_cast<const __m256i*>(indices)),4);
            subs=_mm256_sub_epi32(subs,biasv);
            __m256i up=h[k+1].v,oldv=v[k+1].v;
            __m256i openv=_mm256_sub_epi32(up,open),extendv=_mm256_sub_epi32(oldv,one);
            __m256i extendmask=_mm256_cmpgt_epi32(extendv,openv);
            __m256i vv=_mm256_max_epi32(openv,extendv);
            __m256i vii=_mm256_blendv_epi8(si[k+1].v,vi[k+1].v,extendmask);
            __m256i vjj=_mm256_blendv_epi8(sj[k+1].v,vj[k+1].v,extendmask);
            __m256i opene=_mm256_sub_epi32(left,open),extende=_mm256_sub_epi32(e,one);
            extendmask=_mm256_cmpgt_epi32(extende,opene);
            ei=_mm256_blendv_epi8(lefti,ei,extendmask);ej=_mm256_blendv_epi8(leftj,ej,extendmask);
            e=_mm256_max_epi32(opene,extende);
            __m256i nonzero=_mm256_cmpgt_epi32(h[k].v,zero);
            __m256i val=_mm256_add_epi32(h[k].v,subs);
            __m256i ii=_mm256_blendv_epi8(istart,si[k].v,nonzero);
            __m256i jj=_mm256_blendv_epi8(_mm256_sub_epi32(jv,one),sj[k].v,nonzero);
            __m256i choose=_mm256_cmpgt_epi32(vv,val);
            ii=_mm256_blendv_epi8(ii,vii,choose);jj=_mm256_blendv_epi8(jj,vjj,choose);val=_mm256_max_epi32(val,vv);
            choose=_mm256_cmpgt_epi32(e,val);
            ii=_mm256_blendv_epi8(ii,ei,choose);jj=_mm256_blendv_epi8(jj,ej,choose);val=_mm256_max_epi32(val,e);
            nonzero=_mm256_and_si256(valid,_mm256_cmpgt_epi32(val,zero));
            val=_mm256_and_si256(val,nonzero);
            ii=_mm256_blendv_epi8(iv,ii,nonzero);jj=_mm256_blendv_epi8(jv,jj,nonzero);
            v2[k].v=_mm256_blendv_epi8(neg,vv,valid);vi2[k].v=vii;vj2[k].v=vjj;
            h2[k].v=val;si2[k].v=ii;sj2[k].v=jj;
            choose=_mm256_cmpgt_epi32(val,best);
            bi=_mm256_blendv_epi8(bi,ii,choose);bj=_mm256_blendv_epi8(bj,jj,choose);
            bei=_mm256_blendv_epi8(bei,iv,choose);bej=_mm256_blendv_epi8(bej,jv,choose);
            best=_mm256_max_epi32(best,val);
            left=val;lefti=ii;leftj=jj;
            e=_mm256_blendv_epi8(neg,e,valid);
        }
        h.swap(h2);v.swap(v2);si.swap(si2);sj.swap(sj2);vi.swap(vi2);vj.swap(vj2);
    }
    alignas(32) int scores[8],starts_i[8],starts_j[8],ends_i[8],ends_j[8];
    _mm256_store_si256(reinterpret_cast<__m256i*>(scores),best);
    _mm256_store_si256(reinterpret_cast<__m256i*>(starts_i),bi);_mm256_store_si256(reinterpret_cast<__m256i*>(starts_j),bj);
    _mm256_store_si256(reinterpret_cast<__m256i*>(ends_i),bei);_mm256_store_si256(reinterpret_cast<__m256i*>(ends_j),bej);
    for(int lane=0;lane<count;lane++)result[lane]={scores[lane],starts_i[lane],ends_i[lane],starts_j[lane],ends_j[lane]};
    return result;
}
bool have_simd(){return __builtin_cpu_supports("avx2")&&envi("CEDAR_SIMD",1);}
#else
bool have_simd(){return false;}
array<Aln,8> align_eight(const vector<Protein>&p,const AlignJob*job,int count) {
    array<Aln,8>r{};for(int i=0;i<count;i++)r[i]=alignpair(p[job[i].a],p[job[i].b],job[i].diag,job[i].band,job[i].bias);return r;
}
#endif
