#define main cedar_main
#include "main.cpp"
#undef main
int main(int argc,char**argv) {
    if(argc!=2){std::cerr<<"Usage: check_align proteomes.tar\n";return 2;}
    init();int ns;auto p=readtar(argv[1],ns);
    if(!have_simd()){std::cout<<"AVX2 unavailable; comparison skipped\n";return 0;}
    int tested=0;
    for(int block=0;block<256;block++) {
        AlignJob jobs[8];
        for(int k=0;k<8;k++) {
            int a=mix(12345+block*8+k)%p.size();
            int b=mix(67890+block*8+k)%p.size();
            auto as=seeds(p[a],320),bs=seeds(p[b],320);
            auto pre=prescreen(p[a],p[b],as,bs);
            int bands[]={4,9,23,40,96};
            jobs[k]={a,b,pre.diag,bands[(block+k)%5],composition_bias(p[a],p[b])};
        }
        int count=1+block%8;
        auto actual=align_eight(p,jobs,count);
        for(int k=0;k<count;k++) {
            auto j=jobs[k];auto expected=alignpair(p[j.a],p[j.b],j.diag,j.band,j.bias);auto a=actual[k];
            if(std::tie(a.score,a.qi,a.qj,a.ti,a.tj)!=std::tie(expected.score,expected.qi,expected.qj,expected.ti,expected.tj)) {
                std::cerr<<"Mismatch "<<block<<" "<<k<<" proteins "<<j.a<<" "<<j.b<<"\n";return 1;
            }
            tested++;
        }
    }
    std::cout<<tested<<" real-protein alignments agree in score and all four coordinates\n";
}
