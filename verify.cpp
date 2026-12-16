// PC-90100. Deterministic exclusion through physical weight 24.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {
using U = __uint128_t;
using W = std::uint64_t;
using Mask = unsigned;

void require(bool ok) {
    if (!ok) throw std::runtime_error("audit failed");
}
int pop(Mask s) {return std::popcount(s);}
Mask bit(int i) {return 1u << i;}
int center(int g) {return (g+6)%12;}
Mask translate(Mask s) {
    Mask out=0;
    for (int i=0;i<12;++i) if (s&bit(i)) out |= bit(center(i));
    return out;
}
bool representative(Mask s) {return translate(s)>=s;}

struct Edge {int u,v,a,b,tag;};
struct Row {
    U syn=0;
    W x=0,y=0,z=0,last=0;
    unsigned tag=0;
    Row operator+(Row r) const {
        return {syn^r.syn,x^r.x,y^r.y,z^r.z,last^r.last,tag^r.tag};
    }
    int weight() const {
        return std::popcount(x)+std::popcount(y)+std::popcount(z)+std::popcount(last);
    }
};
struct Word {Row r; int w; Mask sources;};

// The first stage eliminates one source at a time. Only the target equations
// remain after a vector is accepted by the local (source) elimination.
struct Solver {
    std::array<Row,96> pivot{};
    std::vector<Row> nulls;
    unsigned reachable=0;
    int width;
    explicit Solver(int width_):width(width_) {require(width<=96);}
    void insert(Row r) {
        for (int k=width-1;k>=0;--k) if ((r.syn>>k)&1) {
            if (!pivot[k].syn) {pivot[k]=r; return;}
            r=r+pivot[k];
        }
        require(!r.syn);
        reachable|=r.tag;
        nulls.push_back(r);
    }
    void source(const std::vector<Edge>& edges,int b,int slot) {
        std::array<int,16> basis{};
        std::array<Row,16> data{};
        require(edges.size()<=56 && slot<4);
        for (unsigned i=0;i<edges.size();++i) {
            auto e=edges[i];
            int a=e.a;
            Row r;
            r.syn=U(e.b)<<(b*e.v);
            r.tag=e.tag;
            // The physical masks use one slot per unrestricted source.
            if (slot==0) r.x=W(1)<<i;
            if (slot==1) r.y=W(1)<<i;
            if (slot==2) r.z=W(1)<<i;
            if (slot==3) r.last=W(1)<<i;
            bool independent=false;
            for (int k=b-1;k>=0;--k) if ((a>>k)&1) {
                if (!basis[k]) {
                    basis[k]=a; data[k]=r; independent=true; break;
                }
                a^=basis[k]; r=r+data[k];
            }
            if (!independent) {require(a==0); insert(r);}
        }
    }
    Row project(Row r) const {
        for (int k=width-1;k>=0;--k) if ((r.syn>>k)&1) r=r+pivot[k];
        return r;
    }
};

struct Stats {
    W systems=0, fits=0, assignments=0, skipped=0, logical=0, hits25=0;
    int dim=0;
    void test(const Solver& s,Row r,int cost) {
        if (r.syn) return;
        ++fits;
        require(s.nulls.size()<48);
        W n=W(1)<<s.nulls.size();
        require(assignments<=std::numeric_limits<W>::max()-n);
        assignments+=n;
        if (!(r.tag|s.reachable)) {skipped+=n; return;}
        for (W i=0;i<n;++i) {
            if (i) r=r+s.nulls[std::countr_zero(i)];
            if (r.tag) {
                int weight=cost+r.weight();
                if (weight<=24) ++logical;
                if (weight==25) ++hits25;
            }
        }
    }
};

void words(const std::vector<Edge>& a,int b,int i,int lim,int w,
           int syn,Word p,std::vector<Word>& out) {
    if (w && !syn) {
        require(w>=(b==16 ? 4 : 3));
        p.w=w;
        out.push_back(p);
    }
    if (w==lim) return;
    for (int j=i;j<int(a.size());++j) {
        auto e=a[j];
        auto q=p;
        q.r.syn^=U(e.b)<<(b*e.v);
        q.r.tag^=e.tag;
        words(a,b,j+1,lim,w+1,syn^e.a,q,out);
    }
}

struct Table {
    // Hashing only indexes the lists. Matching always compares the full residue.
    static constexpr int H=1<<16;
    struct Node {Word val; int prev;};
    std::vector<int> head;
    std::vector<Node> pool;
    Table():head(H,-1) {}
    void clear() {std::fill(head.begin(),head.end(),-1);pool.clear();}
    static int hash(U key) {
        W x= W(key) * 0x9e3779b97f4a7c15ULL + W(key>>64) * 0xd1b54a32d192ed03ULL;
        return int(x>>(64-16));
    }
    void put(Word p) {
        int k=hash(p.r.syn);
        require(pool.size()<std::size_t(std::numeric_limits<int>::max()));
        pool.push_back({p,head[k]}); head[k]=int(pool.size()-1);
    }
    void query(Word p,const Solver& s,Stats& st) const {
        for (int i=head[hash(p.r.syn)];i>=0;i=pool[i].prev) {
            const auto& q=pool[i].val;
            if (!(q.sources&p.sources) && q.r.syn==p.r.syn)
                st.test(s,q.r+p.r,p.w+q.w);
        }
    }
};

using Lists = std::array<std::vector<Word>,12>;
template<class Fun>
void groups(const Lists& a,int n,int cap,Fun emit) {
    for (int i=0;i<12;++i) for (const auto& u:a[i]) {
        if (n==1) {if (u.w<=cap) emit(u); continue;}
        for (int j=i+1;j<12;++j) for (const auto& v:a[j]) {
            int w=u.w+v.w;
            if (w>cap) continue;
            Word p{u.r+v.r,w,u.sources|v.sources};
            if (n==2) {emit(p); continue;}
            for (int k=j+1;k<12;++k) for (const auto& t:a[k]) {
                if (w+t.w<=cap) emit(Word{p.r+t.r,w+t.w,p.sources|t.sources});
            }
        }
    }
}

// The four group parameters are (number of sources, weight cap) twice.
struct Plan {
    int size,free,limit,n1,c1,n2,c2;
};

void run(const std::vector<Edge>& edges,int b,Plan p, bool flip) {
    std::vector<Mask> targets,free_sets;
    // For eight sources the first two used labels are both below six.
    for (Mask m=0;m<4096;++m) {
        if (pop(m)==p.size && representative(m)) targets.push_back(m);
        if (pop(m)==p.free && (p.size!=8 || m<64)) free_sets.push_back(m);
    }
    Stats total;
    #pragma omp parallel
    {
        Stats st;
        Table table;
        Lists a1,a2;
        #pragma omp for schedule(dynamic)
        for (int it=0;it<int(targets.size());++it) {
            Mask t=targets[it];
            std::array<std::vector<Edge>,12> allowed;
            for (auto e:edges) if (t&bit(e.v)) {
                e.v=pop(t&(bit(e.v)-1));
                allowed[e.u].push_back(e);
            }
            Lists raw;
            for (int i=0;i<12;++i)
                words(allowed[i],b,0,p.limit,0,0,Word{{},0,bit(i)},raw[i]);
            for (Mask f:free_sets) {
                ++st.systems;
                Solver s(p.size*b);
                int slot=0;
                for (int i=0;i<12;++i) if (f&bit(i)) s.source(allowed[i],b,slot++);
                st.dim=std::max(st.dim,int(s.nulls.size()));
                if (!p.n1) {
                    st.test(s,{},0);
                    continue;
                }
                // The size-seven case needs the group of three to use only triples.
                // For the other plans there is a split in vertex-index order.
                const bool ordered = p.size!=7;
                const int begin=p.size==8 ? int(std::bit_width(f)) : 0;
                const int unused=12-p.size-(begin ? begin-2:0);
                int pos=0;
                for (int i=0;i<12;++i) {
                    a1[i].clear(); a2[i].clear();
                    if ((f&bit(i)) || i<begin) continue;
                    bool left=!ordered || pos<p.n1+unused;
                    bool right=!ordered || pos>=p.n1;
                    ++pos;
                    for (auto x:raw[i]) {
                        bool u=left && x.w<=p.c1-(p.n1-1)*(b==16?4:3);
                        bool v=right && x.w<=p.c2-(p.n2-1)*(b==16?4:3);
                        if (!(u||v)) continue;
                        x.r=s.project(x.r);
                        if (u) a1[i].push_back(x);
                        if (v) a2[i].push_back(x);
                    }
                }
                table.clear();
                groups(a1,p.n1,p.c1,[&](Word x){table.put(x);});
                groups(a2,p.n2,p.c2,[&](Word x){table.query(x,s,st);});
            }
        }
        #pragma omp critical
        {
            total.systems+=st.systems;
            total.fits+=st.fits;
            require(total.assignments<=std::numeric_limits<W>::max()-st.assignments);
            total.assignments+=st.assignments;
            total.skipped+=st.skipped;
            total.logical+=st.logical;
            total.hits25+=st.hits25;
            total.dim=std::max(total.dim,st.dim);
        }
    }
    const Stats& st=total;
    require(st.systems==targets.size()*free_sets.size());
    std::cout<<(b==16?'X':'Z')<<" "<<p.size<<" "<<(flip?'R':'L')<<" "
             <<st.systems<<" "<<st.dim<<" "<<st.fits<<" "<<st.assignments<<" "
             <<st.skipped<<" "<<st.logical<<" "<<st.hits25<<std::endl;
    require(st.logical==0);
    if (b==12 && p.size==6) require(st.hits25>0);
}

void audit(const std::vector<Edge>& edges,int b) {
    for (const Edge& e:edges) {
        require(0<=e.u && e.u<12 && 0<=e.v && e.v<12);
        require(0<e.a && e.a<(1<<b) && 0<e.b && e.b<(1<<b));
        require(0<=e.tag && e.tag<16);
        if (b==16) require(pop(e.a)%2 && pop(e.b)%2);
    }
    for (int i=0;i<12;++i) {
        std::array<bool,65536> a{},c{};
        int na=0,nc=0;
        for (auto e:edges) {
            if (e.u==i) {require(!a[e.a]);a[e.a]=true;++na;}
            if (e.v==i) {require(!c[e.b]);c[e.b]=true;++nc;}
        }
        require(na==56 && nc==56);
    }
    for (int i=0;i<672;++i) {
        auto e=edges[i], f=edges[i-i%12+center(i%12)];
        require(f.u==center(e.u) && f.v==center(e.v) && e.a==f.a && e.b==f.b);
    }
}
} // namespace

int main() {
    std::ifstream in("graph.txt");
    std::cout<<"sector size src systems max_dim matches assignments trivial logical_le24 hits25\n";
    for (int b : {16,12}) {
        std::vector<Edge> edges(672);
        for (auto& e:edges) require(bool(in>>e.u>>e.v>>e.a>>e.b>>e.tag));
        audit(edges,b);
        run(edges,b,{4,4,0,0,0,0,0},false);
        for (bool flip:{false,true}) {
            if (flip) for (auto& e:edges) {std::swap(e.u,e.v);std::swap(e.a,e.b);}
            if (b==16) {
                run(edges,b,{5,3,4,1,4,1,4},flip);
                run(edges,b,{6,3,4,1,4,2,8},flip);
            } else {
                run(edges,b,{5,3,5,1,5,1,5},flip);
                run(edges,b,{6,2,5,2,8,2,8},flip);
                run(edges,b,{7,2,4,2,7,3,9},flip);
                run(edges,b,{8,2,3,3,9,3,9},flip);
            }
        }
    }
    in>>std::ws; require(in.eof());
    std::cout<<"PASS, no logical of weight at most 24 in either sector\n";
}
