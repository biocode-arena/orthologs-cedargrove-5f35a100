// Genome-aware partitioning. All graph and tree routines are implemented here.
// The species guide is a distance summary, not an externally supplied taxonomy.
struct Sample {
    uint64_t seen=0;
    vector<float> x;
    void add(float v,uint64_t h) {
        ++seen;
        if(x.size()<128)x.push_back(v);
        else {uint64_t j=mix(h)%seen;if(j<128)x[j]=v;}
    }
    float median() {
        if(x.empty())return 2;
        size_t k=x.size()/2;
        nth_element(x.begin(),x.begin()+k,x.end());
        return x[k];
    }
};
struct Guide {
    vector<int>left,right,parent,depth,leaf;
    vector<float>height;
    int root=-1;
    bool informed=false;
    int lca(int a,int b)const {
        while(depth[a]>depth[b])a=parent[a];
        while(depth[b]>depth[a])b=parent[b];
        while(a!=b){a=parent[a];b=parent[b];}
        return a;
    }
    int ancestor(const vector<int>&sp)const {
        int r=leaf[sp[0]];
        for(int s:sp)r=lca(r,leaf[s]);
        return r;
    }
    int side(int sp,int ancestor)const {
        int a=leaf[sp];
        if(a==ancestor)return 0;
        while(parent[a]!=ancestor)a=parent[a];
        return a==left[ancestor]?0:1;
    }
};
struct GuidePair {float d;int a,b;bool operator>(const GuidePair&o)const{return tie(d,a,b)>tie(o.d,o.a,o.b);}};
Guide makeguide(int ns,map<uint64_t,Sample>&samples) {
    Guide g;
    // Keep guide construction bounded, including inputs with thousands of genomes.
    int k=min(ns,max(2,envi("CEDAR_GUIDE_LIMIT",512)));
    vector<int>anchors(k),which(ns,-1);
    for(int i=0;i<k;i++){anchors[i]=(int64_t(i)*ns)/k;which[anchors[i]]=i;}
    int cap=2*ns+2;
    g.left.assign(cap,-1);g.right.assign(cap,-1);g.parent.assign(cap,-1);
    g.depth.assign(cap,0);g.height.assign(cap,0);g.leaf.resize(ns);
    iota(g.leaf.begin(),g.leaf.end(),0);
    vector<vector<float>>d(2*k,vector<float>(2*k,2.0f));
    vector<tuple<int,int,float>>observed;
    for(auto&kv:samples) {
        int a=kv.first>>32,b=uint32_t(kv.first);
        float v=kv.second.median();
        observed.push_back({a,b,v});
        if(which[a]>=0&&which[b]>=0){d[which[a]][which[b]]=d[which[b]][which[a]]=v;g.informed=true;}
    }
    // Unknown genome pairs receive a conservative large distance. Avoid a dense
    // all-genome search solely to fill guide entries.
    vector<int>size(2*k,1),active(2*k,0),node(2*k,-1);
    priority_queue<GuidePair,vector<GuidePair>,greater<GuidePair>>pq;
    for(int i=0;i<k;i++){active[i]=1;node[i]=anchors[i];for(int j=0;j<i;j++)pq.push({d[i][j],j,i});}
    int next=ns,used=k;
    while(used<2*k-1) {
        while(!pq.empty()&&(!active[pq.top().a]||!active[pq.top().b]))pq.pop();
        if(pq.empty())break;
        auto z=pq.top();pq.pop();int a=z.a,b=z.b,c=used++;
        active[a]=active[b]=0;active[c]=1;size[c]=size[a]+size[b];
        int nn=next++;node[c]=nn;g.left[nn]=node[a];g.right[nn]=node[b];
        g.parent[node[a]]=g.parent[node[b]]=nn;g.height[nn]=z.d/2;
        for(int j=0;j<c;j++)if(active[j]) {
            float v=(d[a][j]*size[a]+d[b][j]*size[b])/size[c];
            d[c][j]=d[j][c]=v;pq.push({v,j,c});
        }
    }
    g.root=node[used-1];
    // Attach non-landmark genomes beside their closest observed landmark.
    vector<pair<float,int>>near(ns,{numeric_limits<float>::max(),anchors[0]});
    for(auto [a,b,v]:observed) {
        if(which[a]<0&&which[b]>=0)near[a]=min(near[a],{v,b});
        if(which[b]<0&&which[a]>=0)near[b]=min(near[b],{v,a});
    }
    for(int s=0;s<ns;s++)if(which[s]<0) {
        int a=near[s].second,par=g.parent[a],nn=next++;
        g.left[nn]=a;g.right[nn]=s;g.parent[nn]=par;
        g.parent[a]=g.parent[s]=nn;g.height[nn]=g.height[a];
        if(par<0)g.root=nn;
        else if(g.left[par]==a)g.left[par]=nn;else g.right[par]=nn;
    }
    vector<int>stack={g.root};
    while(!stack.empty()){int a=stack.back();stack.pop_back();for(int b:{g.left[a],g.right[a]})if(b>=0){g.depth[b]=g.depth[a]+1;stack.push_back(b);}}
    return g;
}
struct Tree {
    vector<vector<int>>adj;
    int leaves;
};
Tree neighbor_tree(vector<vector<float>>d) {
    int n=d.size();
    for(auto&v:d)v.resize(2*n);
    d.resize(2*n,vector<float>(2*n));
    Tree t{vector<vector<int>>(2*n),n};
    vector<int>active(n);iota(active.begin(),active.end(),0);
    int next=n;
    while(active.size()>2) {
        vector<double>sums(next,0);
        for(int a:active)for(int b:active)sums[a]+=d[a][b];
        double best=numeric_limits<double>::infinity();int a=-1,b=-1;
        for(size_t i=0;i<active.size();i++)for(size_t j=i+1;j<active.size();j++) {
            int x=active[i],y=active[j];
            double q=(active.size()-2)*double(d[x][y])-sums[x]-sums[y];
            if(q<best){best=q;a=x;b=y;}
        }
        int c=next++;
        t.adj[c]={a,b};t.adj[a].push_back(c);t.adj[b].push_back(c);
        for(int x:active)d[c][x]=d[x][c]=max(0.f,(d[a][x]+d[b][x]-d[a][b])/2);
        vector<int>keep;for(int x:active)if(x!=a&&x!=b)keep.push_back(x);
        keep.push_back(c);active.swap(keep);
    }
    if(active.size()==2){int a=active[0],b=active[1];t.adj[a].push_back(b);t.adj[b].push_back(a);}
    t.adj.resize(next);
    return t;
}
// A cut needs duplicated genome witnesses on both sides of the inferred
// ancestral split. This guards against treating accelerated lineage-specific
// copies as ancestral duplications when the distance tree is uncertain.
vector<int> cut_tree(const Tree&t,const vector<int>&genes,const vector<Protein>&p,const Guide&guide) {
    int m=genes.size(),nt=t.adj.size();
    vector<int>label(m,-1),species;
    for(int a:genes)species.push_back(p[a].sp);
    sort(species.begin(),species.end());species.erase(unique(species.begin(),species.end()),species.end());
    if(species.size()<2||!guide.informed){iota(label.begin(),label.end(),0);return label;}
    int ancestor=guide.ancestor(species);
    vector<int>spidx(m),color(species.size());
    for(int i=0;i<m;i++)spidx[i]=lower_bound(species.begin(),species.end(),p[genes[i]].sp)-species.begin();
    for(size_t i=0;i<species.size();i++)color[i]=guide.side(species[i],ancestor);
    vector<vector<int>>pending(1);pending[0].resize(nt);iota(pending[0].begin(),pending[0].end(),0);
    int nextlabel=0;
    while(!pending.empty()) {
        vector<int>nodes=move(pending.back());pending.pop_back();
        vector<char>inside(nt,0);for(int a:nodes)inside[a]=1;
        vector<int>total(species.size(),0);int ng=0;
        for(int a:nodes)if(a<m){total[spidx[a]]++;ng++;}
        if(ng==0)continue;
        // Orient this remaining tree once, and obtain every edge's species counts
        // in a bottom-up pass. This avoids repeated graph traversals per edge.
        vector<int>parent(nt,-2),order;int origin=nodes[0];parent[origin]=-1;order.push_back(origin);
        for(size_t i=0;i<order.size();i++){int a=order[i];for(int b:t.adj[a])if(inside[b]&&parent[b]==-2){parent[b]=a;order.push_back(b);}}
        vector<vector<uint16_t>>cnt(nt,vector<uint16_t>(species.size()));
        vector<int>sizes(nt);
        for(auto it=order.rbegin();it!=order.rend();++it){int a=*it;if(a<m){cnt[a][spidx[a]]++;sizes[a]++;}if(parent[a]>=0){int b=parent[a];sizes[b]+=sizes[a];for(size_t s=0;s<species.size();s++)cnt[b][s]+=cnt[a][s];}}
        tuple<int,int,int,int>best={0,0,0,-1};int chosen=-1;
        for(int a:order)if(parent[a]>=0&&sizes[a]&&sizes[a]<ng) {
            int overlap=0,nleft=0,nright=0,lmask=0,rmask=0,overlapmask=0;
            for(size_t s=0;s<species.size();s++) {
                bool l=cnt[a][s]>0,r=total[s]>cnt[a][s];
                if(l){nleft++;lmask|=1<<color[s];}
                if(r){nright++;rmask|=1<<color[s];}
                overlap+=l&&r;
                if(l&&r)overlapmask|=1<<color[s];
            }
            if(overlapmask==3&&lmask==3&&rmask==3) {
                auto merit=make_tuple(overlap,min(nleft,nright),min(sizes[a],ng-sizes[a]),a);
                if(merit>best){best=merit;chosen=a;}
            }
        }
        if(chosen<0) {for(int a:nodes)if(a<m)label[a]=nextlabel;nextlabel++;continue;}
        vector<int>one,other,stack={chosen};vector<char>side(nt,0);
        while(!stack.empty()){int a=stack.back();stack.pop_back();side[a]=1;one.push_back(a);for(int b:t.adj[a])if(inside[b]&&parent[b]==a)stack.push_back(b);}
        for(int a:nodes)if(!side[a])other.push_back(a);
        pending.push_back(move(one));pending.push_back(move(other));
    }
    return label;
}
vector<int> partition(const vector<Protein>&p,vector<Edge>&edges,int ns) {
    int n=p.size();
    if(ns==1){vector<int>single(n);iota(single.begin(),single.end(),0);return single;}
    vector<vector<pair<int,float>>>best(n),adj(n);
    vector<vector<int>>edge_ids(n);
    vector<float>threshold(n,0);
    double maincov=envd("CEDAR_CORE_COVERAGE",0.30);
    for(size_t i=0;i<edges.size();i++) {
        auto&e=edges[i];edge_ids[e.a].push_back(i);edge_ids[e.b].push_back(i);
        if(e.cov<maincov)continue;
        adj[e.a].push_back({e.b,e.score});adj[e.b].push_back({e.a,e.score});
    }
    for(int a=0;a<n;a++) {
        vector<pair<int,float>>v;
        for(auto[b,s]:adj[a])if(p[a].sp!=p[b].sp)v.push_back({p[b].sp,s});
        sort(v.begin(),v.end());
        for(auto x:v)if(!best[a].empty()&&best[a].back().first==x.first)best[a].back().second=max(best[a].back().second,x.second);else best[a].push_back(x);
    }
    auto get=[&](int a,int sp){auto&v=best[a];auto i=lower_bound(v.begin(),v.end(),make_pair(sp,0.f));return i!=v.end()&&i->first==sp?i->second:0.f;};
    map<uint64_t,Sample>samples;
    for(auto&e:edges)if(e.cov>=maincov&&p[e.a].sp!=p[e.b].sp) {
        float x=get(e.a,p[e.b].sp),y=get(e.b,p[e.a].sp);
        if(e.score>=x*.999&&e.score>=y*.999) {
            for(int a:{e.a,e.b})threshold[a]=threshold[a]==0?e.score:min(threshold[a],e.score);
            int s=min(p[e.a].sp,p[e.b].sp),t=max(p[e.a].sp,p[e.b].sp);
            float self=sqrt((p[e.a].self/max(size_t(1),p[e.a].seq.size()))*(p[e.b].self/max(size_t(1),p[e.b].seq.size())));
            float d=-log(max(0.00001f,min(0.99999f,e.score/max(1.f,self))));
            samples[(uint64_t(s)<<32)|uint32_t(t)].add(d,(uint64_t(e.a)<<32)|e.b);
        }
    }
    Guide guide=makeguide(ns,samples);
    if(getenv("CEDAR_GUIDE")) {
        cerr<<"guide root sides:";
        for(int sp=0;sp<ns;sp++)cerr<<" "<<sp<<":"<<guide.side(sp,guide.root);
        cerr<<"\n";
        for(auto&kv:samples)cerr<<(kv.first>>32)<<" "<<uint32_t(kv.first)<<" "<<kv.second.median()<<"\n";
    }
    DSU core(n),hom(n);double ratio=envd("CEDAR_RATIO",0.90);
    for(auto&e:edges)if(e.cov>=maincov) {
        int a=e.a,b=e.b;bool pass;
        hom.join(a,b);
        if(p[a].sp!=p[b].sp)pass=e.score>=ratio*max(get(a,p[b].sp),get(b,p[a].sp));
        else {float x=threshold[a],y=threshold[b],t=x>0&&y>0?min(x,y):max(x,y);pass=t>0&&e.score>=t;}
        if(pass)core.join(a,b);
    }
    vector<int>core_label(n);
    for(int i=0;i<n;i++)core_label[i]=core.find(i);
    vector<vector<int>>components(n);
    for(int i=0;i<n;i++)components[hom.find(i)].push_back(i);
    vector<int>tasks;
    for(int i=0;i<n;i++)if(!components[i].empty())tasks.push_back(i);
    vector<int>label(n,-1);
    int exact_limit=envi("CEDAR_TREE_LIMIT",192),rep_limit=envi("CEDAR_REP_LIMIT",192);
    int trees=0,large=0,fallback=0;
    #pragma omp parallel for schedule(dynamic,1) reduction(+:trees,large,fallback)
    for(size_t z=0;z<tasks.size();z++) {
        auto&mem=components[tasks[z]];
        if(mem.size()<3){for(int a:mem)label[a]=mem[0];continue;}
        set<int>species;map<int,vector<int>>cores;
        for(int a:mem){species.insert(p[a].sp);cores[core_label[a]].push_back(a);}
        if(species.size()==1||!guide.informed){for(int a:mem)label[a]=core_label[a];continue;}
        vector<int>reps;
        if(int(mem.size())<=exact_limit)reps=mem;
        else {
            large++;
            if(int(cores.size())>rep_limit/3){for(int a:mem)label[a]=core_label[a];fallback++;continue;}
            int per=max(3,rep_limit/int(cores.size()));
            vector<int>spvec(species.begin(),species.end());int ancestor=guide.ancestor(spvec);
            vector<int>support(ns,0),last_core(ns,-1);
            for(auto&kv:cores)for(int a:kv.second)if(last_core[p[a].sp]!=kv.first) {
                support[p[a].sp]++;last_core[p[a].sp]=kv.first;
            }
            for(auto&kv:cores) {
                map<int,vector<int>>by_species;
                for(int a:kv.second)by_species[p[a].sp].push_back(a);
                vector<int>order[2];
                for(auto&sv:by_species) {
                    auto&v=sv.second;
                    sort(v.begin(),v.end(),[&](int a,int b){
                        if(p[a].seq.size()!=p[b].seq.size())return p[a].seq.size()>p[b].seq.size();
                        return a<b;
                    });
                    order[guide.side(sv.first,ancestor)].push_back(sv.first);
                }
                for(auto&v:order)sort(v.begin(),v.end(),[&](int a,int b){
                    return support[a]==support[b]?a<b:support[a]>support[b];
                });
                vector<int>sp_order;size_t at[2]={0,0};
                while(at[0]<order[0].size()||at[1]<order[1].size())
                    for(int side=0;side<2;side++)if(at[side]<order[side].size())sp_order.push_back(order[side][at[side]++]);
                // Sample multiple copies in shared genomes before broadening the
                // genome sample. Otherwise one representative per genome could
                // hide an ancient duplication inside a connected core group.
                int landmarks=min(int(sp_order.size()),max(2,min(12,per/4)));
                unordered_set<int>selected;
                for(int copy=0;int(selected.size())<per;copy++) {
                    bool more=false;
                    for(int j=0;j<landmarks&&int(selected.size())<per;j++) {
                        auto&v=by_species[sp_order[j]];
                        if(copy<int(v.size())){selected.insert(v[copy]);more=true;}
                    }
                    if(!more)break;
                }
                for(int sp:sp_order)for(int a:by_species[sp])if(int(selected.size())<per)selected.insert(a);
                for(int a:selected)reps.push_back(a);
            }
            sort(reps.begin(),reps.end());
        }
        int m=reps.size();
        unordered_map<int,int>index;for(int i=0;i<m;i++)index[reps[i]]=i;
        vector<vector<float>>d(m,vector<float>(m,5.f));
        vector<vector<char>>known(m,vector<char>(m,0));
        for(int i=0;i<m;i++) {
            d[i][i]=0;known[i][i]=1;
            for(auto [b,s]:adj[reps[i]]) {
                auto it=index.find(b);if(it==index.end())continue;int j=it->second;
                float self=sqrt((p[reps[i]].self/max(size_t(1),p[reps[i]].seq.size()))*(p[b].self/max(size_t(1),p[b].seq.size())));
                d[i][j]=-log(max(.00001f,min(.99999f,s/max(1.f,self))));known[i][j]=1;
            }
        }
        // Sparse search can omit distant pair comparisons. Fill these distances
        // from the shortest available chain, leaving measured distances intact.
        if(m>32) {
            auto paths=d;
            for(int k=0;k<m;k++)for(int i=0;i<m;i++)if(paths[i][k]<5)
                for(int j=0;j<m;j++)paths[i][j]=min(paths[i][j],paths[i][k]+paths[k][j]);
            for(int i=0;i<m;i++)for(int j=0;j<m;j++)if(!known[i][j])d[i][j]=paths[i][j];
        }
        auto tree=neighbor_tree(move(d));
        auto groups=cut_tree(tree,reps,p,guide);trees++;
        map<int,int>group_id;
        for(int i=0;i<m;i++) {
            auto it=group_id.find(groups[i]);
            if(it==group_id.end())group_id[groups[i]]=reps[i];else it->second=min(it->second,reps[i]);
        }
        if(reps.size()==mem.size()) {
            for(int i=0;i<m;i++)label[reps[i]]=group_id[groups[i]];
        } else {
            map<int,map<int,int>>votes;
            for(int i=0;i<m;i++) {
                int group=group_id[groups[i]];
                votes[core_label[reps[i]]][group]++;
                label[reps[i]]=group;
            }
            map<int,int>choice;
            for(auto&kv:votes) {
                pair<int,int>best={-1,0};
                for(auto[g,c]:kv.second)best=max(best,{c,-g});
                choice[kv.first]=-best.second;
            }
            for(int a:mem)if(votes[core_label[a]].size()==1)label[a]=choice[core_label[a]];
            // Keep each sampled tree partition intact, including when a strict
            // core contains more than one tree group. Unsampled members follow
            // the strongest bottleneck path to compatible labelled members.
            priority_queue<tuple<float,int,int>>front;
            for(int a:mem)if(label[a]>=0)for(auto [b,s]:adj[a])
                if(label[b]<0&&votes[core_label[b]].count(label[a]))front.push({s,-b,-label[a]});
            while(!front.empty()) {
                auto [strength,minus_a,minus_g]=front.top();front.pop();
                int a=-minus_a,g=-minus_g;if(label[a]>=0)continue;
                label[a]=g;
                for(auto [b,s]:adj[a])if(label[b]<0&&votes[core_label[b]].count(g))front.push({min(strength,s),-b,-g});
            }
            for(int a:mem)if(label[a]<0)label[a]=choice[core_label[a]];

        }
    }
    logmsg("gene trees "+to_string(trees)+", sampled components "+to_string(large)+", graph fallbacks "+to_string(fallback));
    // Attach a singleton only after the core groups are fixed. It can never
    // bridge two established groups. Its best family must be clearly preferred.
    vector<int>sizes(n,0);for(int a=0;a<n;a++)sizes[label[a]]++;
    vector<pair<int,int>>attach;
    for(int a=0;a<n;a++)if(sizes[label[a]]==1) {
        map<int,pair<float,set<int>>>hits;
        for(int ei:edge_ids[a]) {
            auto&e=edges[ei];int b=e.a==a?e.b:e.a,g=label[b];
            if(sizes[g]<2||g==label[a])continue;
            float score=e.score*sqrt(double(max(p[a].seq.size(),p[b].seq.size()))/max(size_t(1),min(p[a].seq.size(),p[b].seq.size())));
            auto&h=hits[g];h.first=max(h.first,score);h.second.insert(p[b].sp);
        }
        vector<pair<float,int>>rank;
        for(auto&kv:hits)rank.push_back({kv.second.first,kv.first});
        sort(rank.begin(),rank.end(),greater<pair<float,int>>());
        if(rank.empty())continue;
        auto [s,g]=rank[0];float runner=rank.size()>1?rank[1].first:0;
        if(s>=0.55&&s>=runner*1.25&&int(hits[g].second.size())>=min(2,ns-1))attach.push_back({a,g});
    }
    for(auto [a,g]:attach)label[a]=g;
    logmsg("singleton attachments "+to_string(attach.size()));
    return label;
}
