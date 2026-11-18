#pragma once
#include "common.hpp"

constexpr int gapOpen=9, gapExt=2;
struct OrientedRead {
    string seq[2];
    vector<uint8_t> penalty[2], quality[2];
    void assign(const Read& r) {
        seq[0]=r.seq; revcomp(r.seq,seq[1]);
        int n=int(r.seq.size());
        penalty[0].resize(n); penalty[1].resize(n);
        quality[0].resize(n); quality[1].resize(n);
        for(int i=0;i<n;++i) {
            int q=r.qual[i]-33;
            quality[0][i]=quality[1][n-1-i]=std::clamp(q/5,0,8);
            int cost=q>=23?6:q>=17?5:q>=12?4:q>=7?3:2;
            penalty[0][i]=penalty[1][n-1-i]=uint8_t(cost);
        }
    }
};
inline int ungapped(const char* q,const char* r,const uint8_t* penalty,int n) {
    int cost=0, i=0;
#if defined(__SSE2__)
    for(;i+16<=n;i+=16) {
        auto a=_mm_loadu_si128((const __m128i*)(q+i));
        auto b=_mm_loadu_si128((const __m128i*)(r+i));
        auto p=_mm_loadu_si128((const __m128i*)(penalty+i));
        auto mismatch=_mm_andnot_si128(_mm_cmpeq_epi8(a,b),p);
        auto sum=_mm_sad_epu8(mismatch,_mm_setzero_si128());
        cost+=_mm_cvtsi128_si32(sum)+_mm_cvtsi128_si32(_mm_srli_si128(sum,8));
    }
#endif
    for(;i<n;++i) cost+=(q[i]!=r[i])*penalty[i];
    return cost;
}

// Fit the full query to a reference strip. Lane d holds cell (i, i+d).
inline int stripScore(const char* q,const char* r,const uint8_t* penalty,int n) {
#if defined(__SSE2__)
    __m128i h=_mm_set1_epi8(char(255)), ins=_mm_setzero_si128();
    const auto go=_mm_set1_epi8(gapOpen), ge=_mm_set1_epi8(gapExt);
    for(int i=0;i<n;++i) {
        auto bases=_mm_loadu_si128((const __m128i*)(r+i-7));
        auto eq=_mm_cmpeq_epi8(bases,_mm_set1_epi8(q[i]));
        ins=_mm_srli_si128(_mm_max_epu8(_mm_subs_epu8(h,go),_mm_subs_epu8(ins,ge)),1);
        h=_mm_max_epu8(ins,_mm_subs_epu8(h,_mm_andnot_si128(eq,_mm_set1_epi8(penalty[i]))));
        auto d=_mm_slli_si128(_mm_subs_epu8(h,go),1);
        d=_mm_max_epu8(d,_mm_slli_si128(_mm_subs_epu8(d,ge),1));
        d=_mm_max_epu8(d,_mm_slli_si128(_mm_subs_epu8(d,_mm_set1_epi8(2*gapExt)),2));
        d=_mm_max_epu8(d,_mm_slli_si128(_mm_subs_epu8(d,_mm_set1_epi8(4*gapExt)),4));
        d=_mm_max_epu8(d,_mm_slli_si128(_mm_subs_epu8(d,_mm_set1_epi8(8*gapExt)),8));
        h=_mm_max_epu8(h,d);
    }
    h=_mm_max_epu8(h,_mm_srli_si128(h,8)); h=_mm_max_epu8(h,_mm_srli_si128(h,4));
    h=_mm_max_epu8(h,_mm_srli_si128(h,2)); h=_mm_max_epu8(h,_mm_srli_si128(h,1));
    return 255-(_mm_cvtsi128_si32(h)&255);
#else
    int h[16]={}, ins[17]; std::fill(ins,ins+17,INF);
    for(int i=0;i<n;++i) {
        int del=INF;
        for(int d=0;d<16;++d) {
            ins[d]=d==15?INF:std::min(h[d+1]+gapOpen,ins[d+1]+gapExt);
            h[d]=std::min({ins[d],del,h[d]+(q[i]!=r[i+d-7])*penalty[i]});
            del=std::min(h[d]+gapOpen,del+gapExt);
        }
    }
    return *std::min_element(h,h+16);
#endif
}

inline unsigned contextSlot(const char* seq,int n,int rev) {
    u64 first,middle,last;
    memcpy(&first,seq,8); memcpy(&middle,seq+(n-8)/2,8); memcpy(&last,seq+n-8,8);
    u64 h=(first^(middle*0x9e3779b185ebca87ULL)^(last>>3)^u64(rev))*0x94d049bb133111ebULL;
    return h>>58;
}
struct ShortCandidate {
    int start, rev, cid, support, cost=INF, ham=INF;
    double nll=INF;
    bool wide=false,scored=false;
};
struct ShortSearch {
    OrientedRead read;
    vector<QuerySeed> seeds;
    size_t coarseSeeds=0;
    vector<u64> hits;
    vector<ShortCandidate> prelim, cand;
    vector<int> order;
    vector<float> joint;
    bool limited=false, truncated=false, sampled=false;
    struct Memo {u32 epoch=0; int start=0,rev=0,cost=0,ham=0;};
    mutable std::array<Memo,64> memo{};
    u32 epoch=1;
    bool reuse=false;
    static u64 hitKey(int start,int rev,int q) {
        return (u64(rev)<<63)|(u64(u32(start)^0x80000000u)<<16)|u32(q);
    }
    static int diagonal(u64 word) { return int(u32(word>>16)^0x80000000u); }
    void cluster(const Reference& ref,int k) {
        std::sort(hits.begin(),hits.end());
        hits.erase(std::unique(hits.begin(),hits.end()),hits.end());
        prelim.clear();
        for(size_t i=0;i<hits.size();) {
            size_t j=i;
            int rev=int(hits[i]>>63), first=diagonal(hits[i]), mode=first;
            int bestCount=0, lo=INF, hi=-1, prev=first, run=0;
            u64 covered[5]={};
            for(;j<hits.size() && int(hits[j]>>63)==rev && diagonal(hits[j])-first<=7;++j) {
                int q=int(hits[j]&65535),d=diagonal(hits[j]);
                lo=std::min(lo,q); hi=std::max(hi,q);
                if(q<256) {
                    u64 mask=(1ULL<<k)-1;
                    covered[q>>6]|=mask<<(q&63);
                    if((q&63)+k>64) covered[(q>>6)+1]|=mask>>(64-(q&63));
                }
                if (d!=prev) { run=0; prev=d; }
                if (++run>bestCount) { bestCount=run; mode=d; }
            }
            int bases=0; for(u64 mask:covered) bases+=__builtin_popcountll(mask);
            int score=2*bases+std::min(int(j-i),60)*2+std::min(hi-lo,160)/3+std::min(bestCount,32);
            prelim.push_back({mode,rev,ref.chrom(mode+lo),score});
            i=j;
        }
    }
    void evaluate(const Reference& ref, ShortCandidate& c) const {
        const auto& q=read.seq[c.rev]; int n=int(q.size());
        if(c.start<8 || c.start+n+16>=int(ref.dna.size())) return;
        const char* r=ref.dna.data()+c.start;
        const uint8_t* p=read.penalty[c.rev].data();
        Memo* saved=nullptr;
        if(reuse && n>=8) {
            saved=&memo[contextSlot(r,n,c.rev)];
            if(saved->epoch==epoch && saved->rev==c.rev &&
               !memcmp(r-7,ref.dna.data()+saved->start-7,n+15)) {
                c.cost=saved->cost;c.ham=saved->ham;c.nll=c.cost;return;
            }
        }
        c.ham=ungapped(q.data(),r,p,n);
        c.cost=c.ham<gapOpen?c.ham:stripScore(q.data(),r,p,n);
        c.nll=c.cost;
        if(saved) *saved={epoch,c.start,c.rev,c.cost,c.ham};
    }
    void find(const Read& input,const Reference& ref,const Index& ix) {
        ++epoch;reuse=false;
        read.assign(input); querySeeds(ix,input.seq,seeds);
        hits.clear(); cand.clear(); limited=truncated=sampled=false;
        int n=int(input.seq.size()), k=ix.k;
        size_t original=seeds.size();coarseSeeds=original;
        for(size_t i=0;i<original;++i) {
            auto qseed=seeds[i];
            if(qseed.hits.count<Index::flankMin) continue;
            for(int side=0;side<2;++side) {
                int length;
                u32 word=flankWord(input.seq.data(),qseed.q,n,k,qseed.flip,side,length);
                auto list=ix.refine(qseed.hits,side,word,length);
                if(list.count) seeds.push_back({qseed.q,qseed.flip,list});
            }
        }
        int counts[8]={}, minFreq=INF;
        for(auto& s:seeds) {
            minFreq=std::min(minFreq,s.hits.count);
            int b=0; while(b<7 && s.hits.count>(4<<(b*1))) ++b;
            ++counts[b];
        }
        int cap=32, usable=counts[0]+counts[1]+counts[2]+counts[3];
        while(cap<512 && usable<4) {cap*=2; usable+=counts[std::min(7, __builtin_ctz(unsigned(cap))-2)];}
        cap=std::max(cap,std::min(2048,minFreq));
        auto addHits=[&](const QuerySeed& s) {
            for(int j=0;j<s.hits.count;++j) {
                u32 loc=s.hits.begin[j].loc;
                int rev=(loc&1)^s.flip, q=rev?n-k-s.q:s.q;
                hits.push_back(hitKey(int(loc>>1)-q,rev,q));
            }
        };
        const QuerySeed* reserve[2]={};
        for(size_t i=0;i<seeds.size();++i) {
            const auto& s=seeds[i];
            if(s.hits.count<=cap) {addHits(s);continue;}
            limited=true;
            if(i>=original || s.hits.count>1536) continue;
            auto& pick=reserve[2*s.q+k>=n];
            if(!pick || s.hits.count<pick->hits.count) pick=&s;
        }
        // Several rare words can all cover one donor substitution. Check a
        // common reference word on each half before accepting an apparently unique locus.
        for(auto s:reserve) if(s) addHits(*s);
        if(hits.empty() && !seeds.empty()) {
            sampled=true;
            int tried=0;
            for(const auto& s:seeds) if(s.hits.count==minFreq && tried++<4) {
                int stride=(s.hits.count+767)/768;
                for(int j=0;j<s.hits.count;j+=stride) {
                    u32 loc=s.hits.begin[j].loc;
                    int rev=(loc&1)^s.flip, q=rev?n-k-s.q:s.q;
                    hits.push_back(hitKey(int(loc>>1)-q,rev,q));
                }
            }
        }
        cluster(ref,k);reuse=prelim.size()>8;
        int keep=std::min(72,int(prelim.size()));
        order.resize(prelim.size()); std::iota(order.begin(),order.end(),0);
        auto better=[&](int i,int j) {
            const auto& a=prelim[i]; const auto& b=prelim[j];
            return a.support!=b.support?a.support>b.support:i<j;
        };
        if(keep<int(order.size())) {
            std::nth_element(order.begin(),order.begin()+keep,order.end(),better);
            limited=truncated=true;
        }
        std::sort(order.begin(),order.begin()+keep,better);
        int best=INF;
        for(int i=0;i<keep;++i) {
            auto& c=prelim[order[i]];
            if(i>=8 && c.support*3<prelim[order[0]].support && best<15) break;
            evaluate(ref,c);
            best=std::min(best,c.cost);
            if(c.cost<=std::max(70,n*4/5)) cand.push_back(c);
        }

    }
};

// Scalar traceback uses the same coordinates and affine costs as the score strip.
template<bool Trace>
inline int affineStrip(const OrientedRead& read,int rev,const Reference& ref,
                       int& start,int width,Cigar* cigar) {
    const auto& q=read.seq[rev]; int n=int(q.size()),left=width/2-1;
    thread_local vector<uint8_t> trace;
    if constexpr(Trace) trace.resize(n*width);
    int h[64]={},ins[64]; std::fill(ins,ins+width,INF);
    const char* r=ref.dna.data()+start;
    for(int i=0;i<n;++i) {
        int del=INF; bool priorD=false;
        for(int d=0;d<width;++d) {
            bool contI=d+1<width && ins[d+1]+gapExt<h[d+1]+gapOpen;
            ins[d]=d+1==width?INF:(contI?ins[d+1]+gapExt:h[d+1]+gapOpen);
            int m=h[d]+(q[i]!=r[i+d-left])*read.penalty[rev][i];
            int state=0, best=m;
            if(ins[d]<best) { best=ins[d]; state=1; }
            if(del<best) { best=del; state=2; }
            h[d]=best;
            bool contD=del+gapExt<best+gapOpen;
            if constexpr(Trace) trace[i*width+d]=uint8_t(state|(contI?4:0)|(priorD?8:0));
            priorD=contD;
            del=contD?del+gapExt:best+gapOpen;
        }
    }
    int d=left;
    for(int j=0;j<width;++j) if(h[j]<h[d]) d=j;
    int best=h[d];
    if constexpr(Trace) {
        int i=n,state=0;
        thread_local vector<char> back;
        back.clear();
        while(i>0) {
            uint8_t t=trace[(i-1)*width+d];
            if(state==0) state=t&3;
            if(state==1) {back.push_back('I');--i;++d;state=(t&4)?1:0;}
            else if(state==2) {back.push_back('D');--d;state=(t&8)?2:0;}
            else {back.push_back('M');--i;}
        }
        start+=d-left;
        for(auto it=back.rbegin();it!=back.rend();++it) cigar->add(*it,1);
    }
    return best;
}
inline void clipToContig(Placement& p,Cigar& cigar,const Reference& ref) {
    const Contig& c=ref.ctg[p.cid];
    int x=p.start, left=0, right=0;
    Cigar kept;
    for(auto [op,len]:cigar.ops) {
        bool query=op!='D', reference=op!='I' && op!='S';
        if(!reference) {
            if(x<c.beg) left+=len;
            else if(x>=c.end) right+=len;
            else kept.add(op,len);
        } else {
            int before=std::clamp(c.beg-x,0,len),after=std::clamp(x+len-c.end,0,len);
            if(query) {left+=before; right+=after;}
            kept.add(op,len-before-after); x+=len;
        }
    }
    p.span=std::min(x,c.end)-std::max(p.start,c.beg); p.start=std::max(p.start,c.beg);
    if (p.span<=0) { p=Placement{}; return; }
    Cigar final; final.add('S',left);
    for(auto [op,len]:kept.ops) final.add(op,len);
    final.add('S',right); p.cigar=final.str();
}
inline Placement placed(const ShortSearch& a,int index,int mq,const Reference& ref) {
    if(index<0) return {};
    auto c=a.cand[index];
    Placement p{c.cid,c.start,int(a.read.seq[0].size()),c.rev,mq,{}};
    if(c.ham==c.cost && p.start>=ref.ctg[p.cid].beg && p.start+p.span<=ref.ctg[p.cid].end) {
        number(p.cigar,p.span); p.cigar+='M'; return p;
    }
    Cigar cigar;
    if(c.cost<c.ham) affineStrip<true>(a.read,c.rev,ref,p.start,c.wide?48:16,&cigar);
    else cigar.add('M',p.span);
    clipToContig(p,cigar,ref);
    return p;
}

struct Library {
    double mean=350, sd=65;
    vector<double> kernel;
    int maxFragment() const { return int(mean+6*sd); }
    void tabulate() {
        kernel.resize(maxFragment()+1);
        for(int i=0;i<int(kernel.size());++i) kernel[i]=std::exp(-penalty(i));
    }
    double penalty(int len) const {
        double z=(len-mean)/sd;
        return z*z*0.5;
    }
};
inline int fragment(const ShortCandidate& a,int alen,const ShortCandidate& b,int blen) {
    if(a.cid!=b.cid || a.rev==b.rev) return -1;
    return a.rev ? a.start+alen-b.start : b.start+blen-a.start;
}
struct Choice { int a=-1,b=-1,qa=0,qb=0; bool proper=false; double alternativeRatio=0; };
inline int bestSingle(const ShortSearch& s,double& alt) {
    int best=-1; alt=INF;
    for(int i=0;i<int(s.cand.size());++i) {
        int cost=s.cand[i].cost;
        if(best<0 || cost<s.cand[best].cost) {
            if(best>=0) alt=s.cand[best].cost;
            best=i;
        } else alt=std::min(alt,double(cost));
    }
    return best;
}
inline int posteriorQ(double p) {
    if(p>=0.999999) return 60;
    return std::clamp(int(-4.343*std::log1p(-std::max(0.0,p))+.5),0,60);
}
struct MateWeights {
    vector<double> prior,marginal;
    vector<int> order;
    double sum=0;
    int top=0;
    void assign(const ShortSearch& s) {
        // Both the fitting cost and the donor likelihood use integer units of
        // 1/256 or coarser. Reuse their exponential when marginalizing pairs.
        static const vector<double> weights=[] {
            vector<double> result(128*256+1);
            for(size_t i=0;i<result.size();++i) result[i]=std::exp(-double(i)/256.);
            return result;
        }();
        size_t n=s.cand.size(); prior.resize(n); marginal.resize(n);
        top=0; sum=0;
        for(size_t i=1;i<n;++i) if(s.cand[i].nll<s.cand[top].nll) top=int(i);
        for(size_t i=0;i<n;++i) {
            double delta=s.cand[top].nll-s.cand[i].nll;
            prior[i]=delta>=-128.?weights[size_t(-delta*256.)]:std::exp(delta);
            sum+=prior[i];
        }
    }
    void choice(const ShortSearch& s,int pairedMode,int& selected,int& mq) {
        if(s.cand.empty()) {selected=-1;mq=0;return;}
        selected=int(std::max_element(marginal.begin(),marginal.end())-marginal.begin());
        if(pairedMode>=0 && marginal[pairedMode]>=marginal[selected]*(1.-1e-12)) selected=pairedMode;
        auto& c=s.cand[selected]; double target=0,total=0;
        int radius=std::max(8,int(s.read.seq[0].size())/4);
        for(size_t i=0;i<marginal.size();++i) {
            total+=marginal[i];
            if(s.cand[i].rev==c.rev && std::abs(s.cand[i].start-c.start)<=radius) target+=marginal[i];
        }
        // Multiple seed diagonals may support the same local interval. Select the
        // largest neighbourhood mass when no single neighbourhood has a majority.
        if(s.cand.size()>2 && target<total*.5) {
            auto key=[&](int i){return (int64_t(s.cand[i].rev)<<40)+s.cand[i].start;};
            order.resize(s.cand.size());std::iota(order.begin(),order.end(),0);
            std::sort(order.begin(),order.end(),[&](int i,int j){return key(i)<key(j);});
            double mass=0,tolerance=total*1e-12; size_t left=0,right=0;
            for(int i:order) {
                int64_t x=key(i);
                while(right<order.size() && key(order[right])<=x+radius) mass+=marginal[order[right++]];
                while(left<right && key(order[left])<x-radius) mass-=marginal[order[left++]];
                if(mass>target+tolerance || (std::abs(mass-target)<=tolerance &&
                   marginal[i]>marginal[selected]+tolerance)) {target=mass;selected=i;}
            }
        }
        mq=posteriorQ(target/total);
    }
};
inline Choice choosePair(const ShortSearch& a,const ShortSearch& b,const Library& lib) {
    Choice out;
    int na=int(a.cand.size()),nb=int(b.cand.size());
    int la=int(a.read.seq[0].size()),lb=int(b.read.seq[0].size());
    if(na==1 && nb==1) {
        int len=fragment(a.cand[0],la,b.cand[0],lb);
        return {0,0,60,60,len>=std::min(la,lb)-16 && len<=lib.maxFragment() && lib.penalty(len)<17};
    }
    thread_local MateWeights wa,wb;
    wa.assign(a); wb.assign(b);
    constexpr double unpaired=4.1399377188e-8; // exp(-17)
    for(int i=0;i<na;++i) wa.marginal[i]=wa.prior[i]*(nb?unpaired*wb.sum:1.);
    for(int j=0;j<nb;++j) wb.marginal[j]=wb.prior[j]*(na?unpaired*wa.sum:1.);
    double best=0,runner=0; int ai=-1,bi=-1;
    auto pair=[&](int i,int j,int len) {
        double w=wa.prior[i]*wb.prior[j]*lib.kernel[len];
        wa.marginal[i]+=w; wb.marginal[j]+=w;
        if(w<=runner) return;
        bool distinct=ai<0 || a.cand[i].rev!=a.cand[ai].rev ||
                      std::abs(a.cand[i].start-a.cand[ai].start)>la/4 ||
                      std::abs(b.cand[j].start-b.cand[bi].start)>lb/4;
        if(w>best) {
            if(distinct) runner=best;
            best=w;ai=i;bi=j;
        } else if(distinct) runner=w;
    };
    int least=std::min(la,lb)-16,most=lib.maxFragment();
    if(na*nb<=256) {
        for(int i=0;i<na;++i) for(int j=0;j<nb;++j) {
            int len=fragment(a.cand[i],la,b.cand[j],lb);
            if(len>=std::max(0,least) && len<=most) pair(i,j,len);
        }
    } else {
        auto code=[&](int j){return (int64_t(b.cand[j].rev)<<40)+b.cand[j].start;};
        auto& order=wb.order;
        order.resize(nb); std::iota(order.begin(),order.end(),0);
        std::sort(order.begin(),order.end(),[&](int i,int j){return code(i)<code(j);});
        for(int i=0;i<na;++i) {
            auto& x=a.cand[i];
            int64_t strand=int64_t(1-x.rev)<<40;
            int64_t lo=strand+(x.rev?x.start+la-most:x.start+least-lb);
            int64_t hi=strand+(x.rev?x.start+la-least:x.start+most-lb);
            auto it=std::lower_bound(order.begin(),order.end(),lo,[&](int j,int64_t bound){return code(j)<bound;});
            for(;it!=order.end() && code(*it)<=hi;++it) {
                int len=fragment(x,la,b.cand[*it],lb);
                if(len>=std::max(0,least) && len<=most) pair(i,*it,len);
            }
        }
    }
    wa.choice(a,ai,out.a,out.qa); wb.choice(b,bi,out.b,out.qb);
    if(ai>=0) {
        out.alternativeRatio=runner/best;
        int len=fragment(a.cand[out.a],la,b.cand[out.b],lb);
        out.proper=len>=std::min(la,lb)-16 && len<=lib.maxFragment() && lib.penalty(len)<17;
    }
    return out;
}

// Distances from the entire query to every reference suffix in a mate window.
// Multiple machine words form one bit vector, including carries in the addition.
template<int Words>
void windowDistances(const string& q,const char* r,int m,vector<int>& scores) {
    std::array<std::array<u64,Words>,5> eq{};
    int n=int(q.size());
    for(int i=0;i<n;++i) {
        unsigned b=baseCode[(uint8_t)q[i]];
        if(b<4) eq[b][i>>6]|=1ULL<<(i&63);
    }
    std::array<u64,Words> plus,minus{};
    plus.fill(~0ULL);
    const u64 high=1ULL<<((n-1)&63);
    int distance=n;
    scores.resize(m);
    for(int j=0;j<m;++j) {
        unsigned code=baseCode[(uint8_t)r[j]];
        const auto& bits=eq[code];
        u64 carry=0,phCarry=0,mhCarry=0;
        for(int k=0;k<Words;++k) {
            u64 p=plus[k],v=minus[k],e=bits[k],xx=e|v;
            u64 add=e&p, sum=p+add+carry;
            carry=(sum<p || (carry && sum==p));
            const u64 horizontal=(sum^p)|e;
            u64 ph=v|~(horizontal|p),mh=p&horizontal;
            if(k==Words-1) distance+=int(bool(ph&high))-int(bool(mh&high));
            u64 nextPh=ph>>63,nextMh=mh>>63;
            ph=(ph<<1)|phCarry; mh=(mh<<1)|mhCarry;
            phCarry=nextPh; mhCarry=nextMh;
            plus[k]=mh|~(ph|xx); minus[k]=ph&xx;
        }
        scores[j]=distance;
    }
}
inline bool rescueAt(ShortSearch& s,const ShortCandidate& anchor,int mateLen,
                     const Reference& ref,const Library& lib) {
    int rev=1-anchor.rev,n=int(s.read.seq[0].size());
    const auto& contig=ref.ctg[anchor.cid];
    int minLen=std::max(std::min(n,mateLen)-20,int(lib.mean-6*lib.sd)),maxLen=lib.maxFragment();
    int lo=anchor.rev?anchor.start+mateLen-maxLen:anchor.start+minLen-n;
    int hi=anchor.rev?anchor.start+mateLen-minLen:anchor.start+maxLen-n;
    lo=std::max(contig.beg,lo-16); hi=std::min(contig.end,hi+n+16);
    if(hi<=lo || !n) return false;
    thread_local vector<int> scores;
    const auto& query=s.read.seq[rev];
    const char* target=ref.dna.data()+lo;
    if(n<=64) windowDistances<1>(query,target,hi-lo,scores);
    else if(n<=128) windowDistances<2>(query,target,hi-lo,scores);
    else if(n<=192) windowDistances<3>(query,target,hi-lo,scores);
    else if(n<=256) windowDistances<4>(query,target,hi-lo,scores);
    else return false;
    int cutoff=n*3/10+2; bool added=false;
    for(int attempt=0;attempt<5;++attempt) {
        auto it=std::min_element(scores.begin(),scores.end());
        int d=*it, at=int(it-scores.begin());
        if(d>cutoff) break;
        cutoff=std::min(cutoff,d+5);
        std::fill(scores.begin()+std::max(0,at-12),scores.begin()+std::min(int(scores.size()),at+13),INF);
        ShortCandidate c{lo+at+1-n,rev,anchor.cid,0};
        bool seen=false;
        for(auto& old:s.cand) {
            if(old.rev==rev && std::abs(old.start-c.start)<=3) {seen=true;break;}
        }
        if(seen) continue;
        s.evaluate(ref,c);
        if(c.cost>std::max(42,n*2/5) && c.start>=24 && c.start+n+25<=int(ref.dna.size())) {
            int at=c.start;
            c.cost=affineStrip<false>(s.read,c.rev,ref,at,48,nullptr);
            c.nll=c.cost; c.wide=true;
        }
        if(c.cost>std::max(115,n*3/2)) continue;
        auto near=std::find_if(s.cand.begin(),s.cand.end(),[&](const ShortCandidate& old){
            return old.rev==rev && std::abs(old.start-c.start)<10;
        });
        if(near==s.cand.end()) {s.cand.push_back(c); added=true;}
        else if(c.cost<near->cost) {*near=c; added=true;}
    }
    return added;
}
// The individually strongest diagonals need not contain the best pair in
// high-copy sequence. Join all surviving seed clusters by fragment geometry.
inline void linkShortlists(ShortSearch& a,ShortSearch& b,const Reference& ref,const Library& lib) {
    if((!a.truncated && !b.truncated) || a.prelim.empty() || b.prelim.empty()) return;
    a.joint.assign(a.prelim.size(),-1e8f); b.joint.assign(b.prelim.size(),-1e8f);
    int la=int(a.read.seq[0].size()),lb=int(b.read.seq[0].size());
    int least=std::min(la,lb)-16,most=lib.maxFragment();
    size_t left[2]={0,0};
    for(size_t i=0;i<a.prelim.size();++i) {
        const auto& x=a.prelim[i];
        int rev=1-x.rev,lo=x.rev?x.start+la-most:x.start+least-lb;
        int hi=x.rev?x.start+la-least:x.start+most-lb;
        size_t& first=left[rev];
        while(first<b.prelim.size() && (b.prelim[first].rev<rev ||
              (b.prelim[first].rev==rev && b.prelim[first].start<lo))) ++first;
        for(size_t j=first;j<b.prelim.size();++j) {
            const auto& y=b.prelim[j];
            if(y.rev!=rev || y.start>hi) break;
            if(x.cid!=y.cid) continue;
            int length=x.rev?x.start+la-y.start:y.start+lb-x.start;
            float value=float(x.support+y.support-3*lib.penalty(length));
            a.joint[i]=std::max(a.joint[i],value);b.joint[j]=std::max(b.joint[j],value);
        }
    }
    auto extend=[&](ShortSearch& s) {
        auto better=[&](int i,int j){return s.joint[i]!=s.joint[j]?s.joint[i]>s.joint[j]:i<j;};
        size_t keep=std::min(size_t(128),s.order.size());
        if(keep<s.order.size()) std::nth_element(s.order.begin(),s.order.begin()+keep,s.order.end(),better);
        float top=*std::max_element(s.joint.begin(),s.joint.end());
        for(size_t j=0;j<keep;++j) {
            int i=s.order[j]; auto& c=s.prelim[i];
            if(c.cost!=INF || s.joint[i]<std::max(0.f,top*.52f)) continue;
            s.evaluate(ref,c);
            if(c.cost<=int(s.read.seq[0].size())) s.cand.push_back(c);
        }
    };
    extend(a);extend(b);
}
inline Choice mapPair(ShortSearch& a,ShortSearch& b,const Reference& ref,const Library& lib) {
    linkShortlists(a,b,ref,lib);
    Choice pick=choosePair(a,b,lib);
    if(pick.proper) return pick;
    auto rescue=[&](ShortSearch& poor,const ShortSearch& guide) {
        if(guide.cand.empty()) return false;
        thread_local vector<int> order;
        order.resize(guide.cand.size()); std::iota(order.begin(),order.end(),0);
        size_t keep=std::min(order.size(),size_t(8));
        std::partial_sort(order.begin(),order.begin()+keep,order.end(),[&](int x,int y){
            return guide.cand[x].cost<guide.cand[y].cost;
        });
        bool changed=false;
        for(size_t i=0;i<keep;++i) {
            const auto& v=guide.cand[order[i]];
            if(v.cost>guide.cand[order[0]].cost+12) break;
            changed|=rescueAt(poor,v,int(guide.read.seq[0].size()),ref,lib);
        }
        return changed;
    };
    bool changed=rescue(a,b);
    changed|=rescue(b,a);
    return changed?choosePair(a,b,lib):pick;
}

// Search one-substitution neighbours of short words when full-pair recovery
// has failed. Mutating a word by XOR updates its reverse complement as well.
inline bool nearbyWords(ShortSearch& s,const Reference& ref,const Index& ix) {
    s.hits.clear();
    auto& seq=s.read.seq[0]; int n=int(seq.size()),k=ix.k,run=0;
    u64 f=0,r=0,mask=(1ULL<<(2*k))-1;
    for(int i=0;i<n;++i) {
        unsigned base=baseCode[(uint8_t)seq[i]];
        if(base>=4) {f=r=0;run=0;continue;}
        f=((f<<2)|base)&mask;r=(r>>2)|(u64(3-base)<<(2*k-2));
        if(++run<k || (i-k+1)%3) continue;
        int pos=i-k+1;
        for(int j=0;j<k;++j) for(u64 delta=1;delta<=3;++delta) {
            u64 a=f^(delta<<(2*(k-j-1))),b=r^(delta<<(2*j));
            u32 rank=seed_rank(std::min(a,b));
            auto list=ix.find((rank<<16)|(rank>>16));
            if(list.count>32) continue;
            for(int l=0;l<list.count;++l) {
                u32 loc=list.begin[l].loc;
                int rev=(loc&1)^int(b<a),q=rev?n-k-pos:pos;
                s.hits.push_back(ShortSearch::hitKey(int(loc>>1)-q,rev,q));
            }
        }
    }
    s.cluster(ref,k); s.truncated=false;
    s.order.resize(s.prelim.size());std::iota(s.order.begin(),s.order.end(),0);
    size_t keep=std::min(size_t(40),s.order.size());
    auto stronger=[&](int a,int b){return s.prelim[a].support>s.prelim[b].support;};
    std::partial_sort(s.order.begin(),s.order.begin()+keep,s.order.end(),stronger);
    bool added=false;
    for(size_t j=0;j<keep;++j) {
        auto& c=s.prelim[s.order[j]];
        bool seen=false;
        for(auto& old:s.cand) if(old.rev==c.rev && std::abs(old.start-c.start)<=7) {seen=true;break;}
        if(seen) continue;
        s.evaluate(ref,c);
        if(c.cost>n) continue;
        s.cand.push_back(c); added=true;
    }
    return added;
}
// Even individually saturated words can have very few compatible mate hits.
// Join two distinct words per mate at their full posting-list coordinates.
inline bool saturatedPair(ShortSearch& a,ShortSearch& b,const Reference& ref,const Index& ix,
                          const Library& lib) {
    auto chooseWords=[&](const ShortSearch& s) {
        std::array<const QuerySeed*,2> out{};
        for(auto& e:s.seeds) if(!out[0] || e.hits.count<out[0]->hits.count) out[0]=&e;
        if(out[0]) for(auto& e:s.seeds) {
            if(std::abs(e.q-out[0]->q)>=ix.k && (!out[1] || e.hits.count<out[1]->hits.count)) out[1]=&e;
        }
        return out;
    };
    auto first=chooseWords(a),second=chooseWords(b);
    if(!first[0] || !second[0] || first[0]->hits.count+second[0]->hits.count>100000) return false;
    struct PairSeed {int x,y,rev;};
    thread_local vector<PairSeed> combinations;
    thread_local vector<int> positions[2];
    combinations.clear();
    int la=int(a.read.seq[0].size()),lb=int(b.read.seq[0].size()),least=std::min(la,lb)-16,most=lib.maxFragment();
    for(auto* sb:second) if(sb && sb->hits.count<=60000) {
        positions[0].clear();positions[1].clear();
        for(int j=0;j<sb->hits.count;++j) {
            u32 loc=sb->hits.begin[j].loc;int rev=(loc&1)^sb->flip;
            positions[rev].push_back(int(loc>>1)-(rev?lb-ix.k-sb->q:sb->q));
        }
        for(auto& group:positions) if(!std::is_sorted(group.begin(),group.end())) std::sort(group.begin(),group.end());
        for(auto* sa:first) if(sa && sa->hits.count<=60000) {
            for(int i=0;i<sa->hits.count;++i) {
                u32 loc=sa->hits.begin[i].loc;int rev=(loc&1)^sa->flip;
                int x=int(loc>>1)-(rev?la-ix.k-sa->q:sa->q);
                int lo=rev?x+la-most:x+least-lb,hi=rev?x+la-least:x+most-lb;
                const auto& ys=positions[1-rev];
                auto it=std::lower_bound(ys.begin(),ys.end(),lo);
                for(;it!=ys.end() && *it<=hi;++it) {
                    if(combinations.size()>=4096) return false;
                    combinations.push_back({x,*it,rev});
                }
            }
        }
    }
    if(combinations.empty()) return false;
    // Bucket coordinates only for ranking. Retain an actual seed diagonal for fitting.
    auto code=[](PairSeed h) {
        return (u64(h.rev)<<63)|(u64(u32(h.x/8))<<31)|u32(h.y/8);
    };
    std::sort(combinations.begin(),combinations.end(),[&](auto x,auto y){return code(x)<code(y);});
    struct Ranked {double support;PairSeed h;};
    thread_local vector<Ranked> ranked;
    ranked.clear();
    for(size_t i=0;i<combinations.size();) {
        size_t j=i+1;u64 key=code(combinations[i]);
        while(j<combinations.size() && code(combinations[j])==key) ++j;
        auto h=combinations[i];
        int length=h.rev?h.x+la-h.y:h.y+lb-h.x;
        ranked.push_back({6.*std::min<size_t>(4,j-i)-lib.penalty(length),h});
        i=j;
    }
    size_t keep=std::min(size_t(128),ranked.size());
    if(keep<ranked.size()) std::nth_element(ranked.begin(),ranked.begin()+keep,ranked.end(),[](auto& x,auto& y){
        return x.support>y.support;
    });
    bool changed=false;
    auto extend=[&](ShortSearch& s,int x,int rev,int n) {
        for(auto& c:s.cand) if(c.rev==rev && std::abs(c.start-x)<=7) return;
        ShortCandidate c{x,rev,ref.chrom(x+n/2),0};
        s.evaluate(ref,c); if(c.cost>n) return;
        s.cand.push_back(c);changed=true;
    };
    for(size_t i=0;i<keep;++i) {
        auto h=ranked[i].h; extend(a,h.x,h.rev,la);extend(b,h.y,1-h.rev,lb);
    }
    if(ranked.size()<=32 && first[1] && second[1]) a.sampled=b.sampled=false;
    return changed;
}
inline int independentUniqueSeeds(const ShortSearch& s,int index,int k) {
    if(index<0) return 0;
    auto& c=s.cand[index];int n=int(s.read.seq[0].size()),last=-k,count=0;
    for(size_t i=0;i<s.coarseSeeds;++i) {
        auto& seed=s.seeds[i];
        if(seed.hits.count!=1 || seed.q-last<k) continue;
        u32 loc=seed.hits.begin->loc; int offset=c.rev?n-k-seed.q:seed.q;
        if(int((loc&1)^seed.flip)!=c.rev || std::abs(int(loc>>1)-c.start-offset)>8) continue;
        last=seed.q;if(++count==2) break;
    }
    return count;
}
inline Choice checkFragmentCopies(ShortSearch& a,ShortSearch& b,Choice pick,const Reference& ref,
                                  const Index& ix,const Library& lib) {
    if(!pick.proper || std::max(pick.qa,pick.qb)<2) return pick;
    // A unique reference minimizer internal to either mapped arm rules out
    // equal copies of that arm. Check the expected diagonal and strand.
    auto uniqueInside=[&](const ShortSearch& s,int index) {
        auto& c=s.cand[index];int n=int(s.read.seq[0].size());
        int margin=ix.w+(c.wide?24:8);
        for(size_t i=0;i<s.coarseSeeds;++i) if(s.seeds[i].hits.count==1) {
            auto& seed=s.seeds[i];u32 loc=seed.hits.begin->loc;
            int d=int(loc>>1)-c.start,q=c.rev?n-ix.k-seed.q:seed.q;
            if(int((loc&1)^seed.flip)==c.rev && std::abs(q-d)<=8 &&
               d>=margin && d+ix.k+margin<=n) return true;
        }
        return false;
    };
    if(uniqueInside(a,pick.a) || uniqueInside(b,pick.b)) return pick;
    auto p=placed(a,pick.a,0,ref),q=placed(b,pick.b,0,ref);
    if(p.cid<0 || p.cid!=q.cid) return pick;
    int lo=std::min(p.start,q.start),hi=std::max(p.start+p.span,q.start+q.span);
    int n=hi-lo,k=ix.k;
    if(n<k+ix.w || n>10000) return pick;
    const char* fragment=ref.dna.data()+lo;
    Range best{nullptr,INF}; int offset=0,strand=0;
    auto scanArm=[&](const Placement& arm) {
        const char* bases=ref.dna.data()+arm.start;
        minimizers(bases,arm.span,k,ix.w,[&](u32 key,int d,int rev) {
            if(best.count==1) return;
            Range list=ix.find(key);
            if(list.count>=Index::flankMin && list.count/4<best.count) {
                Range original=list;
                for(int side=0;side<2;++side) {
                    int length;u32 word=flankWord(bases,d,arm.span,k,rev,side,length);
                    auto f=ix.refine(original,side,word,length);
                    if(f.count && f.count<list.count) list=f;
                }
            }
            if(list.count && list.count<best.count) {best=list;offset=arm.start-lo+d;strand=rev;}
        });
    };
    scanArm(p);if(best.count>1) scanArm(q);
    if(best.count<=1 || !best.begin) return pick;
    thread_local string reverse;
    reverse.clear();int copies=1;
    ShortCandidate ca=a.cand[pick.a],cb=b.cand[pick.b];
    auto add=[&](ShortSearch& s,const ShortCandidate& c,const Placement& at,int origin,int flip) {
        int delta=c.start-at.start;
        int x=origin+(flip?hi-at.start-at.span:at.start-lo);
        x+=flip?at.span-int(s.read.seq[0].size())-delta:delta;
        int rev=c.rev^flip;
        for(auto& old:s.cand) if(old.rev==rev && std::abs(old.start-x)<7) return;
        ShortCandidate copy{x,rev,ref.chrom(origin+n/2),0};
        s.evaluate(ref,copy);
        if(c.wide && x>=24 && x+int(s.read.seq[0].size())+25<=int(ref.dna.size())) {
            int center=x;copy.cost=affineStrip<false>(s.read,rev,ref,center,48,nullptr);
            copy.wide=true;copy.nll=copy.cost;
        }
        if(copy.cost<=int(s.read.seq[0].size())*3/2) s.cand.push_back(copy);
    };
    int stride=std::max(1,(best.count+8191)/8192);
    for(int i=0;i<best.count && copies<64;i+=stride) {
        u32 loc=best.begin[i].loc;
        int flip=strand^(loc&1),x=int(loc>>1)-(flip?n-k-offset:offset);
        if((!flip && std::abs(x-lo)<8) || x<0 || x+n>int(ref.dna.size())) continue;
        if(flip && reverse.empty()) {
            reverse.resize(n);
            for(int j=0;j<n;++j) reverse[n-j-1]="TGCAN"[baseCode[(uint8_t)fragment[j]]];
        }
        int cid=ref.chrom(x);
        if(x<ref.ctg[cid].beg || x+n>ref.ctg[cid].end) continue;
        auto matches=[&](const Placement& arm) {
            int d=flip?hi-arm.start-arm.span:arm.start-lo;
            return !memcmp(ref.dna.data()+x+d,(flip?reverse.data():fragment)+d,arm.span);
        };
        if(!matches(p) || !matches(q)) continue;
        ++copies;add(a,ca,p,x,flip);add(b,cb,q,x,flip);
    }
    if(copies>1) {
        pick=choosePair(a,b,lib);
        int limit=posteriorQ(1./copies);
        pick.qa=std::min(pick.qa,limit);pick.qb=std::min(pick.qb,limit);
    }
    return pick;
}
// Homologous fragments often conserve the separation of the two arms. A
// candidate for one mate can therefore suggest a missing alignment of the other.
inline bool projectMate(const ShortSearch& guide,int guideIndex,int guideCount,
                        ShortSearch& target,int targetIndex,const Reference& ref) {
    if(guideCount<2) return false;
    const auto source=guide.cand[guideIndex],other=target.cand[targetIndex];
    int glen=int(guide.read.seq[0].size()),tlen=int(target.read.seq[0].size());
    thread_local vector<u64> occupied,proposals;
    proposals.clear();
    for(int i=0;i<guideCount;++i) {
        const auto& alt=guide.cand[i];
        if(alt.cost>source.cost+24 || (alt.rev==source.rev && std::abs(alt.start-source.start)<glen/3)) continue;
        int flip=alt.rev^source.rev;
        int pos=alt.start+(flip?source.start+glen-other.start-tlen:other.start-source.start);
        const auto& ctg=ref.ctg[alt.cid];
        if(pos<ctg.beg-8 || pos+tlen>ctg.end+8) continue;
        proposals.push_back((u64(other.rev^flip)<<32)|u32(pos));
    }
    if(proposals.empty()) return false;
    occupied.clear();
    for(auto& c:target.cand) occupied.push_back((u64(c.rev)<<32)|u32(c.start));
    std::sort(occupied.begin(),occupied.end());
    std::sort(proposals.begin(),proposals.end());
    auto it=occupied.begin();u64 prior=0;int added=0;
    for(u64 key:proposals) {
        if(key<=prior+7) continue;
        while(it!=occupied.end() && *it+7<key) ++it;
        if(it!=occupied.end() && *it<=key+7) continue;
        prior=key;
        int pos=int(u32(key)),rev=int(key>>32);
        ShortCandidate c{pos,rev,ref.chrom(pos+tlen/2),0};
        target.evaluate(ref,c);
        if(c.cost>std::min(tlen,other.cost+30)) continue;
        target.cand.push_back(c);
        if(++added==128) break;
    }
    return added!=0;
}
inline Choice seedPair(ShortSearch& x,ShortSearch& y,const Reference& ref,const Index& ix,const Library& lib) {
    auto pick=mapPair(x,y,ref,lib);
    if(x.sampled || y.sampled || (!pick.proper && (x.truncated || y.truncated))) {
        if(saturatedPair(x,y,ref,ix,lib)) pick=choosePair(x,y,lib);
    }
    if(!pick.proper) {
        bool a=nearbyWords(x,ref,ix),b=nearbyWords(y,ref,ix);
        if(a || b) pick=mapPair(x,y,ref,lib);
    }
    if(pick.proper && (x.limited || y.limited)) {
        int nx=int(x.cand.size()),ny=int(y.cand.size());
        bool added=projectMate(x,pick.a,nx,y,pick.b,ref);
        added|=projectMate(y,pick.b,ny,x,pick.a,ref);
        if(added) pick=choosePair(x,y,lib);
    }
    if(x.sampled && y.sampled) {pick.qa=std::min(2,pick.qa);pick.qb=std::min(2,pick.qb);}
    return checkFragmentCopies(x,y,pick,ref,ix,lib);
}
