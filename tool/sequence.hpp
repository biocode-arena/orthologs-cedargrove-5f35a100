// BLOSUM62 matrix data in ARNDCQEGHILKMFPSTWYV order.
static const int B[20][20]={
{4,-1,-2,-2,0,-1,-1,0,-2,-1,-1,-1,-1,-2,-1,1,0,-3,-2,0},
{-1,5,0,-2,-3,1,0,-2,0,-3,-2,2,-1,-3,-2,-1,-1,-3,-2,-3},
{-2,0,6,1,-3,0,0,0,1,-3,-3,0,-2,-3,-2,1,0,-4,-2,-3},
{-2,-2,1,6,-3,0,2,-1,-1,-3,-4,-1,-3,-3,-1,0,-1,-4,-3,-3},
{0,-3,-3,-3,9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1},
{-1,1,0,0,-3,5,2,-2,0,-3,-2,1,0,-3,-1,0,-1,-2,-1,-2},
{-1,0,0,2,-4,2,5,-2,0,-3,-3,1,-2,-3,-1,0,-1,-3,-2,-2},
{0,-2,0,-1,-3,-2,-2,6,-2,-4,-4,-2,-3,-3,-2,0,-2,-2,-3,-3},
{-2,0,1,-1,-3,0,0,-2,8,-3,-3,-1,-2,-1,-2,-1,-2,-2,2,-3},
{-1,-3,-3,-3,-1,-3,-3,-4,-3,4,2,-3,1,0,-3,-2,-1,-3,-1,3},
{-1,-2,-3,-4,-1,-2,-3,-4,-3,2,4,-2,2,0,-3,-2,-1,-2,-1,1},
{-1,2,0,-1,-3,1,1,-2,-1,-3,-2,5,-1,-3,-1,0,-1,-3,-2,-2},
{-1,-1,-2,-3,-1,0,-2,-3,-2,1,2,-1,5,0,-2,-1,-1,-1,-1,1},
{-2,-3,-3,-3,-2,-3,-3,-3,-1,0,0,-3,0,6,-4,-2,-2,1,3,-1},
{-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4,7,-1,-1,-4,-3,-2},
{1,-1,1,0,-1,0,0,0,-1,-2,-2,0,-1,-2,-1,4,1,-3,-2,-2},
{0,-1,0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1,1,5,-2,-2,0},
{-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1,1,-4,-3,-2,11,2,-3},
{-2,-2,-2,-3,-2,-1,-2,-3,2,-1,-1,-2,-1,3,-3,-2,-2,2,7,-1},
{0,-3,-3,-3,-1,-2,-2,-3,-3,3,1,-2,1,-1,-2,-2,0,-3,-1,4}};
int subst[21][21];
int enc[256], red[21];
void init() {
    fill(enc,enc+256,20);
    string aa="ARNDCQEGHILKMFPSTWYV";
    vector<string>groups={"A","C","DE","FWY","G","H","ILMV","KR","NQ","P","S","T"};
    for(int i=0;i<20;i++) {
        enc[int(aa[i])]=enc[tolower(aa[i])]=i;
        for(int g=0;g<12;g++)if(groups[g].find(aa[i])!=string::npos)red[i]=g;
    }
    enc['U']=enc['u']=4;enc['O']=enc['o']=11;red[20]=12;
    for(int i=0;i<21;i++)for(int j=0;j<21;j++)subst[i][j]=(i<20&&j<20)?B[i][j]:-2;
}

struct Protein {
    string id;
    vector<uint8_t> seq;
    int sp;
    float self=0;
    array<float,20>freq{},background{};
};
int composition_bias(const Protein&a,const Protein&b) {
    static const bool active=envi("CEDAR_COMPOSITION",1);
    if(!active)return 0;
    float expected=0;
    for(int i=0;i<20;i++)expected+=a.freq[i]*b.background[i];
    // A modest integer correction only when biased compositions would give
    // nonnegative expected substitution scores to unrelated residues.
    return max(0,int(floor(expected+0.9f)));
}
uint64_t tar_number(const char*data,int n) {
    uint64_t x=0;
    if(static_cast<unsigned char>(data[0])&0x80) {
        if(static_cast<unsigned char>(data[0])&0x40)throw runtime_error("Negative tar size");
        for(int i=0;i<n;i++) {
            unsigned char c=data[i];if(i==0)c&=0x7f;
            if(x>(numeric_limits<uint64_t>::max()>>8))throw runtime_error("Oversized tar member");
            x=(x<<8)|c;
        }
    } else {
        for(int i=0;i<n;i++)if(data[i]>='0'&&data[i]<='7') {
            if(x>(numeric_limits<uint64_t>::max()>>3))throw runtime_error("Oversized tar member");
            x=x*8+data[i]-'0';
        }
    }
    return x;
}
vector<Protein> readtar(const string&fn,int&ns) {
    ifstream f(fn,ios::binary);
    if(!f)throw runtime_error("Cannot open input archive");
    vector<Protein>p;char header[512];ns=0;
    string extended_name;
    while(f.read(header,512)) {
        if(!header[0])break;
        string name(header,strnlen(header,100));
        string prefix(header+345,strnlen(header+345,155));
        if(!prefix.empty())name=prefix+"/"+name;
        uint64_t size=tar_number(header+124,12);
        char type=header[156];
        if(type=='L'||type=='x'||type=='g') {
            if(size>16*1024*1024)throw runtime_error("Oversized tar metadata");
            string data(size,'\0');
            if(!f.read(data.data(),size))throw runtime_error("Truncated tar metadata");
            f.seekg((512-size%512)%512,ios::cur);
            if(type=='L')extended_name=data.substr(0,data.find('\0'));
            if(type=='x') {
                size_t pos=0;
                while(pos<data.size()) {
                    size_t space=data.find(' ',pos);if(space==string::npos)break;
                    uint64_t len=stoull(data.substr(pos,space-pos));
                    if(len<=space-pos+1||len>data.size()-pos)break;
                    string field=data.substr(space+1,pos+len-space-2);
                    if(field.rfind("path=",0)==0)extended_name=field.substr(5);
                    pos+=len;
                }
            }
            continue;
        }
        if(!extended_name.empty()){name=extended_name;extended_name.clear();}
        bool regular=type=='0'||type=='\0';
        bool faa=name.size()>=4&&name.substr(name.size()-4)==".faa";
        if(!regular||!faa) {
            if(size>uint64_t(numeric_limits<streamoff>::max())-512)throw runtime_error("Oversized tar member");
            f.seekg(((size+511)/512)*512,ios::cur);continue;
        }
        if(size>uint64_t(numeric_limits<streamsize>::max()))throw runtime_error("Oversized FASTA file");
        string data(size,'\0');
        if(!f.read(data.data(),size))throw runtime_error("Truncated FASTA tar member");
        f.seekg((512-size%512)%512,ios::cur);
        int active=-1;
        size_t at=0;
        while(at<data.size()) {
            size_t stop=data.find('\n',at);if(stop==string::npos)stop=data.size();
            if(data[at]=='>') {
                size_t first=at+1;while(first<stop&&isspace(static_cast<unsigned char>(data[first])))first++;
                size_t end=first;while(end<stop&&!isspace(static_cast<unsigned char>(data[end])))end++;
                if(first==end)throw runtime_error("Empty protein ID");
                p.push_back({data.substr(first,end-first),{},ns,0,{},{}});active=int(p.size())-1;
            } else if(active>=0) {
                for(size_t k=at;k<stop;k++) {
                    unsigned char c=data[k];
                    if((c>='A'&&c<='Z')||(c>='a'&&c<='z'))p[active].seq.push_back(enc[c]);
                }
            }
            at=stop+1;
        }
        ns++;
    }
    if(p.empty())throw runtime_error("Archive contains no proteins");
    if(p.size()>uint64_t(numeric_limits<int>::max()))throw runtime_error("Too many proteins");
    unordered_set<string_view>ids;ids.reserve(p.size());
    for(auto&x:p) {
        if(!ids.insert(x.id).second)throw runtime_error("Duplicate protein ID");
        if(x.seq.size()>uint64_t(numeric_limits<int>::max()))throw runtime_error("Protein too long");
        x.seq.shrink_to_fit();float known=0;
        for(int a:x.seq) {
            if(a<20){x.freq[a]++;known++;}
            x.self+=a<20?subst[a][a]:4;
        }
        for(int i=0;i<20;i++)x.freq[i]/=max(1.f,known);
        for(int i=0;i<20;i++)for(int j=0;j<20;j++)x.background[i]+=x.freq[j]*B[i][j];
    }
    return p;
}
