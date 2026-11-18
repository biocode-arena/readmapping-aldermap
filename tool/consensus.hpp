#pragma once
#include "evidence.hpp"

inline void BaseEvidence::score(ShortSearch& s,const Reference& donor,const EvidencePatch* patch) const {
    int memo[64]; std::fill(memo,memo+64,-1);
    thread_local std::array<string,64> paths;
    int shifts[64]={};
    for(int i=0;i<int(s.cand.size());++i) {
        auto& c=s.cand[i];
        if(c.scored) continue;
        c.scored=true;
        const auto& seq=s.read.seq[c.rev]; const auto& qual=s.read.quality[c.rev];
        int r=c.start,q=0,cost=0;
        auto count=[&](char op,int len) {
            if(op=='M') {
                const uint16_t* here=states.data()+r;
                bool crosses=patch && r<patch->end && r+len>patch->begin;
                if(crosses && r>=patch->begin && r+len<=patch->end) {
                    here=patch->states.data()+(r-patch->begin);crosses=false;
                }
                for(int j=0;j<len;++j) {
                    unsigned base=baseCode[(uint8_t)seq[q+j]];
                    uint16_t state=crosses && r+j>=patch->begin && r+j<patch->end?
                                   patch->states[r+j-patch->begin]:here[j];
                    cost+=base<4?losses[state][base*qualities+qual[q+j]]:350;
                }
                q+=len; r+=len;
            } else {
                cost+=int(256*(op=='S'?3.0+len:7.8+1.8*(len-1)));
                if(op=='D') r+=len;
                else q+=len;
            }
        };
        const auto& contig=donor.ctg[c.cid];
        int width=c.wide?48:16,left=width/2-1,n=int(seq.size());
        int slot=-1; bool same=false;
        bool patched=patch && r-left<patch->end && r+n+width>patch->begin;
        if(!patched && s.cand.size()>5 && n>=8 && r-left>=contig.beg && r+n+width<=contig.end) {
            slot=contextSlot(donor.dna.data()+r,n,c.rev);
            if(memo[slot]>=0) {
                auto& old=s.cand[memo[slot]];
                same=old.rev==c.rev && old.wide==c.wide && (c.ham==c.cost)==(old.ham==old.cost) &&
                     !memcmp(donor.dna.data()+r-left,donor.dna.data()+old.start-left,n+width-1);
                if(same && !memcmp(states.data()+r-left,states.data()+old.start-left,(n+width-1)*sizeof(uint16_t))) {
                    c.nll=old.nll;continue;
                }
            }
        }
        if(c.cost==c.ham && r>=contig.beg && r+n<=contig.end) count('M',n);
        else if(same) {
            r+=shifts[slot]; cigarRuns(paths[slot],count);
        } else {
            auto p=placed(s,i,0,donor);
            if(p.cid<0) {c.nll=1000;continue;}
            if(slot>=0) {shifts[slot]=p.start-c.start; paths[slot]=p.cigar;}
            r=p.start; cigarRuns(p.cigar,count);
        }
        if(slot>=0) memo[slot]=i;
        c.nll=cost/256.;
    }
}

// Each run in the inferred donor either consumes reference bases or is an insertion.
struct LiftRun {int d,r; bool insertion;};
struct CoordinateMap {
    vector<LiftRun> runs;
    int position(const LiftRun& x,int d) const { return x.r+(x.insertion?0:d-x.d); }
    int toOriginal(int d) const {
        auto it=std::upper_bound(runs.begin(),runs.end(),d,[](int x,const LiftRun& v){return x<v.d;});
        return it==runs.begin()?d:position(*std::prev(it),d);
    }
    int toDonor(int r) const {
        auto end=std::upper_bound(runs.begin(),runs.end(),r,[](int x,const LiftRun& v){return x<v.r;});
        if(end==runs.begin()) return r;
        const auto& x=*std::prev(end);
        int d=x.d+(x.insertion?0:r-x.r);
        return end==runs.end()?d:std::min(d,end->d);
    }
    void lift(Placement& p) const {
        if(p.cid<0) return;
        auto it=std::upper_bound(runs.begin(),runs.end(),p.start,[](int d,const LiftRun& a){return d<a.d;})-1;
        int d=p.start,r=position(*it,d),start=r;
        if(!it->insertion && (it+1==runs.end() || (it+1)->d>=d+p.span)) {
            p.start=start; return;
        }
        Cigar out;
        cigarRuns(p.cigar,[&](char op,int len) {
            if(op=='S' || op=='I') {out.add(op,len);return;}
            while(len) {
                while(it+1!=runs.end() && (it+1)->d<=d) ++it;
                int jump=position(*it,d)-r;
                if(jump>0) {out.add('D',jump); r+=jump;}
                int size=it+1==runs.end()?len:std::min(len,(it+1)->d-d);
                if(!it->insertion) {out.add(op,size);r+=size;}
                else if(op=='M') out.add('I',size);
                d+=size; len-=size;
            }
        });
        if(r<=start) {p=Placement{};return;}
        p.start=start; p.span=r-start; p.cigar=out.str();
    }
};

class Pileup {
    bool noisyLongReads;
    vector<int16_t> edges;
    vector<uint16_t> mismatches;
    vector<vector<u64>> gapObservations;
    struct QualityCounts {std::array<u64,9> total{},different{}; u64 observations=0;};
    vector<QualityCounts> qualities;
    vector<int> modified;
    static constexpr int tileSize=4096;
    struct Tile {
        vector<u64> gaps,removedGaps;
        vector<LiftRun> runs;
        int offset=0,length=0,leading=0,trailing=0,edgeDelta=0;
        bool newGaps=false;
        string replacement;
        vector<uint16_t> replacementStates;
    };
    vector<Tile> tiles;
    static void vote(uint16_t& field,unsigned slot,int direction) {
        // Three saturating five-bit counters, one for each non-reference base.
        uint16_t old=__atomic_load_n(&field,__ATOMIC_RELAXED), inc=uint16_t(1u<<(5*slot));
        for(;;) {
            int count=(old>>(5*slot))&31;
            if(count==31 || (direction<0 && count==0)) return;
            uint16_t next=uint16_t(old+direction*inc);
            if(__atomic_compare_exchange_n(&field,&old,next,true,__ATOMIC_RELAXED,__ATOMIC_RELAXED)) break;
        }
    }
public:
    Pileup(size_t size,int threads,bool noisyLong=false):noisyLongReads(noisyLong),edges(size+1),
        mismatches(size),gapObservations(threads),qualities(threads),modified(size/256+2),
        tiles((size+tileSize-1)/tileSize){}
    const vector<int>& changes() const {return modified;}
    bool hasObservations() const {
        return std::any_of(qualities.begin(),qualities.end(),[](auto& q){return q.observations>0;});
    }
    void observe(const Placement& p,const OrientedRead& read,const Reference& ref,int thread,int round=0,int direction=1) {
        if(p.cid<0 || p.span<24) return;
        if(round==0) ++qualities[thread].observations;
        if(round>0) for(int b=p.start/256;b<=(p.start+p.span)/256;++b)
            __atomic_store_n(&modified[b],round,__ATOMIC_RELAXED);
        __atomic_fetch_add(&edges[p.start],int16_t(direction),__ATOMIC_RELAXED);
        __atomic_fetch_sub(&edges[p.start+p.span],int16_t(direction),__ATOMIC_RELAXED);
        int firstTile=p.start/tileSize,lastTile=(p.start+p.span)/tileSize;
        if(firstTile!=lastTile) {
            __atomic_fetch_add(&tiles[firstTile].edgeDelta,direction,__ATOMIC_RELAXED);
            if(lastTile<int(tiles.size())) __atomic_fetch_sub(&tiles[lastTile].edgeDelta,direction,__ATOMIC_RELAXED);
        }
        const auto& seq=read.seq[p.rev]; const auto& qual=read.penalty[p.rev];
        // On ONT reads the FASTQ quality includes indels. Estimate the
        // substitution error from aligned bases, including moderate-quality calls.
        int minimumPenalty=noisyLongReads?2:4;
        int q=0,r=p.start;
        cigarRuns(p.cigar,[&](char op,int len) {
            if(op=='M') {
                auto& sample=qualities[thread];
                if(round==0) for(int j=(r&7);j<len;j+=8) {
                    int z=read.quality[p.rev][q+j];
                    ++sample.total[z]; sample.different[z]+=(seq[q+j]!=ref.dna[r+j]);
                }
                int i=0;
                auto record=[&](int j) {
                    unsigned b=baseCode[(uint8_t)seq[q+j]], g=baseCode[(uint8_t)ref.dna[r+j]];
                    if(qual[q+j]>=minimumPenalty && b<4 && g<4 && b!=g)
                        vote(mismatches[r+j],b-(b>g),direction);
                };
#if defined(__SSE2__)
                for(;i+16<=len;i+=16) {
                    auto a=_mm_loadu_si128((const __m128i*)(seq.data()+q+i));
                    auto b=_mm_loadu_si128((const __m128i*)(ref.dna.data()+r+i));
                    unsigned differences=unsigned(~_mm_movemask_epi8(_mm_cmpeq_epi8(a,b)))&65535;
                    while(differences) {
                        int j=__builtin_ctz(differences);
                        record(i+j); differences&=differences-1;
                    }
                }
#endif
                for(;i<len;++i) if(seq[q+i]!=ref.dna[r+i]) record(i);
                r+=len; q+=len; return;
            }
            if((op=='D' || op=='I') && len<=14 && q>=3 && q+3+(op=='I'?len:0)<=int(seq.size())) {
                int pos=r,lo=ref.ctg[p.cid].beg;
                u32 key=0;
                if(op=='D') {
                    while(pos>lo && ref.dna[pos-1]==ref.dna[pos+len-1]) --pos;
                    key=0x80000000u|u32(len);
                } else {
                    u32 word=0;
                    bool valid=true;
                    for(int i=0;i<len;++i) {
                        unsigned b=baseCode[(uint8_t)seq[q+i]];
                        if(b>=4 || qual[q+i]<minimumPenalty) valid=false;
                        word=(word<<2)|(b&3);
                    }
                    if(valid) {
                        while(pos>lo && baseCode[(uint8_t)ref.dna[pos-1]]==(word&3)) {
                            --pos; word=(word>>2)|((word&3)<<(2*(len-1)));
                        }
                        key=(1u<<(2*len))|word;
                    }
                }
                if(key) {
                    gapObservations[thread].push_back((u64(direction<0)<<63)|(u64(u32(pos))<<32)|key);
                    if(round>0) __atomic_store_n(&modified[pos/256],round,__ATOMIC_RELAXED);
                }
            }
            if(op=='D') r+=len;
            else q+=len;
        });
    }
    void consensus(const Reference& ref,Reference& donor,CoordinateMap& lift,BaseEvidence& model,int round) {
        const bool first=round==1;
        for(auto& group:gapObservations) {
            for(u64 event:group) {
                bool remove=event>>63;
                event&=~(1ULL<<63);
                auto& tile=tiles[u32(event>>32)/tileSize];
                (remove?tile.removedGaps:tile.gaps).push_back(event); tile.newGaps=true;
            }
            group.clear();
        }
        if(first) {
            donor.ctg=ref.ctg;
            donor.dna.reserve(ref.dna.size()+ref.dna.size()/100);
            model.states.reserve(ref.dna.size()+ref.dna.size()/100);
        }
        u64 pairs=0,agreeAlternate=0,disagree=0,sites=0,variantSites=0,reads=0,minorReads=0;
        int enteringDepth=0,skip=0,newLength=0;
        bool resize=false;
        string dna; vector<uint16_t> states;
        for(int i=0;i<int(tiles.size());++i) {
            auto& tile=tiles[i];
            int lo=i*tileSize,hi=std::min(lo+tileSize,int(ref.dna.size()));
            bool dirty=first || tile.newGaps || tile.leading!=skip;
            for(int b=lo/256;!dirty && b<=(hi-1)/256;++b) dirty=modified[b]>=round-1;
            if(dirty) {
                if(tile.newGaps) std::sort(tile.gaps.begin(),tile.gaps.end());
                if(!tile.removedGaps.empty()) {
                    std::sort(tile.removedGaps.begin(),tile.removedGaps.end());
                    vector<u64> retained;
                    retained.reserve(tile.gaps.size());
                    std::set_difference(tile.gaps.begin(),tile.gaps.end(),
                                        tile.removedGaps.begin(),tile.removedGaps.end(),std::back_inserter(retained));
                    tile.gaps.swap(retained);tile.removedGaps.clear();
                }
                tile.newGaps=false;tile.leading=skip;
                tile.runs.clear();dna.clear();states.clear();
                size_t next=0; int depth=enteringDepth;
                for(int r=lo;r<hi;++r) {
                    depth+=edges[r];
                    u32 chosen=0; int support=0;
                    while(next<tile.gaps.size() && int(tile.gaps[next]>>32)==r) {
                        size_t j=next+1;
                        while(j<tile.gaps.size() && tile.gaps[j]==tile.gaps[next]) ++j;
                        if(int(j-next)>support) {support=int(j-next);chosen=u32(tile.gaps[next]);}
                        next=j;
                    }
                    if(skip) {--skip;continue;}
                    if(support>=2 && support*2>depth && ref.dna[r]!='#') {
                        if(chosen&0x80000000u) {
                            int len=int(chosen&255);
                            tile.runs.push_back({int(dna.size()),r+len,false});
                            skip=len-1; continue;
                        }
                        int len=(31-__builtin_clz(chosen))/2;
                        tile.runs.push_back({int(dna.size()),r,true});
                        for(int j=len-1;j>=0;--j) {
                            unsigned b=(chosen>>(2*j))&3;
                            dna+="ACGT"[b];
                            states.push_back(BaseEvidence::state(b,b^1,support,0));
                        }
                        tile.runs.push_back({int(dna.size()),r,false});
                    }
                    char base=ref.dna[r];
                    unsigned g=baseCode[(uint8_t)base],alt=(g&3)^1;
                    int top=0,all=0,pairAlt=0;
                    if(mismatches[r]) {
                        for(unsigned slot=0;slot<3;++slot) {
                            int count=(mismatches[r]>>(5*slot))&31;
                            all+=count;
                            if(first) pairAlt+=count*(count-1)/2;
                            if(count>top) {top=count;alt=slot+(slot>=g);}
                        }
                        if(top>=2 && top*2>std::min(60,depth)) base="ACGT"[alt];
                    }
                    if(first && depth>=2 && depth<=30 && g<4 && all<=depth) {
                        int comparisons=depth*(depth-1)/2,nref=depth-all;
                        pairs+=comparisons; agreeAlternate+=pairAlt;
                        disagree+=comparisons-nref*(nref-1)/2-pairAlt;
                    }
                    if(first && depth>=4 && depth<=30 && g<4) {
                        ++sites; variantSites+=top*2>depth;
                        reads+=depth;minorReads+=std::min(depth-top,all);
                    }
                    states.push_back(BaseEvidence::state(g,alt,std::max(top,depth-(all-top)),top));
                    dna+=base;
                }
                tile.trailing=skip;
                if(first) {
                    tile.offset=int(donor.dna.size()); donor.dna+=dna;
                    model.states.insert(model.states.end(),states.begin(),states.end());
                } else if(tile.length==int(dna.size())) {
                    memcpy(donor.dna.data()+tile.offset,dna.data(),dna.size());
                    memcpy(model.states.data()+tile.offset,states.data(),states.size()*sizeof(uint16_t));
                } else {
                    tile.replacement=dna; tile.replacementStates=states;resize=true;
                }
                tile.length=int(dna.size());
            }
            enteringDepth+=tile.edgeDelta; skip=tile.trailing;newLength+=tile.length;
        }
        if(resize) {
            string nextDna; vector<uint16_t> nextStates;
            nextDna.reserve(newLength);nextStates.reserve(newLength);
            for(auto& t:tiles) {
                int off=int(nextDna.size());
                if(!t.replacement.empty()) {
                    nextDna+=t.replacement;
                    nextStates.insert(nextStates.end(),t.replacementStates.begin(),t.replacementStates.end());
                    t.replacement.clear();t.replacementStates.clear();
                } else {
                    nextDna.append(donor.dna,t.offset,t.length);
                    auto begin=model.states.begin()+t.offset;
                    nextStates.insert(nextStates.end(),begin,begin+t.length);
                }
                t.offset=off;
            }
            donor.dna.swap(nextDna);model.states.swap(nextStates);
        }
        lift.runs.clear(); lift.runs.push_back({0,0,false});
        for(auto& t:tiles) for(auto run:t.runs) {
            run.d+=t.offset;
            if(lift.runs.back().d==run.d) lift.runs.back()=run;
            else lift.runs.push_back(run);
        }
        for(size_t c=0;c<ref.ctg.size();++c) {
            donor.ctg[c].beg=lift.toDonor(ref.ctg[c].beg);
            donor.ctg[c].end=lift.toDonor(ref.ctg[c].end);
        }
        donor.indexContigs();
        if(!first) return;
        // Two independent observations at a site suffice to separate
        // recurrent alternate alleles from base-call errors in sparse coverage.
        double different=double(disagree+3)/(pairs+100);
        double error=std::clamp(.75*(1.-std::sqrt(std::max(0.,1.-4.*different/3.))),.002,.12);
        double sameAlt=double(agreeAlternate+1)/(pairs+1500);
        double pi=std::clamp((sameAlt-error*error/3.)/(1.-2.*error+8.*error*error/9.),.0002,.08);
        if(sites>std::max<size_t>(1000,ref.dna.size()/100)) {
            pi=std::clamp(double(variantSites+1)/(sites+100),.0002,.08);
            error=std::clamp(double(minorReads+1)/(reads+100),.002,.12);
        }
        std::array<double,9> errors{};
        for(int z=0;z<9;++z) {
            u64 t=0,d=0;
            for(auto& group:qualities) {t+=group.total[z];d+=group.different[z];}
            double theoretical=std::pow(10.,-0.1*(z*5+2));
            double empirical=(double(d+100*theoretical)/(t+100)-pi)/(1.-4.*pi/3.);
            errors[z]=std::clamp(std::max(theoretical*(noisyLongReads?.15:.5),empirical),.0007,.49);
            if(z) errors[z]=std::min(errors[z-1],errors[z]);
        }
        model.prepare(pi,error,errors);
        std::cerr<<"Estimated substitution fraction "<<pi<<", residual error "<<error<<"\n";

    }
};

// Subtract the fragment's own base observations before its final comparison.
inline void excludeFragment(EvidencePatch& patch,const BaseEvidence& model,const CoordinateMap& lift,
                            const Placement (&placed)[2],const ShortSearch& a,const ShortSearch& b) {
    int begin=std::min(placed[0].start,placed[1].start);
    int end=std::max(placed[0].start+placed[0].span,placed[1].start+placed[1].span);
    patch.begin=lift.toDonor(begin);patch.end=lift.toDonor(end);
    patch.states.assign(model.states.begin()+patch.begin,model.states.begin()+patch.end);
    for(int m=0;m<2;++m) {
        const auto& p=placed[m]; const auto& read=m==0?a.read:b.read;
        const auto& seq=read.seq[p.rev];const auto& qual=read.penalty[p.rev];
        int r=p.start,q=0;
        auto run=std::prev(std::upper_bound(lift.runs.begin(),lift.runs.end(),r,
                                           [](int r,const LiftRun& v){return r<v.r;}));
        cigarRuns(p.cigar,[&](char op,int len) {
            if(op=='S' || op=='I') {q+=len;return;}
            for(int j=0;j<len;++j) {
                int orig=r+j;
                while(run+1!=lift.runs.end() && (run+1)->r<=orig) ++run;
                int d=run->d+orig-run->r;
                if(run->insertion || d<patch.begin || d>=patch.end ||
                   (run+1!=lift.runs.end() && d>=(run+1)->d)) continue;
                uint16_t& state=patch.states[d-patch.begin];
                int g=state&3,alt=(state>>2)&3,depth=(state>>4)&15,support=state>>8;
                if(!depth || depth==15) continue;
                int obs=op=='D' || qual[q+j]<4?g:baseCode[(uint8_t)seq[q+j]];
                if(obs==alt && support>0) --support;
                else if(obs!=g || depth==support) continue;
                state=BaseEvidence::state(g,alt,depth-1,support);
            }
            r+=len;if(op=='M') q+=len;
        });
    }
}

struct SavedHit {u32 coordinate; uint16_t likelihood; uint8_t cost, gapped;};
struct PairCache {
    vector<SavedHit> loci[2];
    string sam;
    int round=0, confidence=0;
    int originalPos[2]={-1,-1}, originalQ[2]={};
    Placement trained[2];
    int phaseCeiling=60;
    uint8_t moves=0;
    bool done=false;
    void initial(const Placement& p,int mate) {
        originalPos[mate]=p.cid<0?-1:p.start*2+p.rev; originalQ[mate]=p.mq;
    }
    void calibrate(Placement& p,int mate,int ceiling) const {
        int origin=originalPos[mate];
        if(origin>=0 && (origin&1)==p.rev && std::abs(origin/2-p.start)<12)
            ceiling=std::max(ceiling,originalQ[mate]);
        p.mq=std::min(p.mq,ceiling);
    }
    void capture(const ShortSearch& s,int mate,const CoordinateMap* lift) {
        auto& loc=loci[mate]; loc.clear();
        for(auto& c:s.cand) {
            int original=lift?lift->toOriginal(c.start):c.start;
            if(original>=0) {
                u32 encoded=(u32(original)<<2)|(c.wide?2u:0u)|c.rev;
                loc.push_back({encoded,uint16_t(std::clamp(int(64*c.nll+.5),0,65535)),
                               uint8_t(std::min(255,c.cost)),uint8_t(c.ham!=c.cost)});
            }
        }
        auto before=[](SavedHit a,SavedHit b){
            return a.coordinate!=b.coordinate?a.coordinate<b.coordinate:a.likelihood<b.likelihood;
        };
        if(!std::is_sorted(loc.begin(),loc.end(),before)) std::sort(loc.begin(),loc.end(),before);
        loc.erase(std::unique(loc.begin(),loc.end(),[](SavedHit a,SavedHit b){
            return a.coordinate==b.coordinate;
        }),loc.end());
    }
    bool changed(u32 encoded,const vector<int>& stamps,int len) const {
        int x=int(encoded>>2);
        int lo=std::max(0,x-32)/256, hi=std::min(int(stamps.size())-1,(x+len+32)/256);
        for(int b=lo;b<=hi;++b) if(stamps[b]>=round) return true;
        return false;
    }
    bool affected(const vector<int>& stamps,int mate,int len) const {
        for(auto& hit:loci[mate]) if(changed(hit.coordinate,stamps,len)) return true;
        return loci[mate].empty();
    }
    void restore(ShortSearch& s,int mate,const Read& input,const Reference& target,
                 const CoordinateMap& lift,const vector<int>& stamps,bool supplement) const {
        if(!supplement) {
            ++s.epoch;s.reuse=loci[mate].size()>8;
            s.read.assign(input); s.cand.clear(); s.prelim.clear();
            s.limited=s.sampled=s.truncated=false;
        }
        int n=int(input.seq.size());
        thread_local vector<u64> existing;
        existing.clear();
        for(auto& c:s.cand) existing.push_back(ShortSearch::hitKey(c.start,c.rev,0));
        std::sort(existing.begin(),existing.end());
        for(auto hit:loci[mate]) {
            u32 encoded=hit.coordinate;
            int d=lift.toDonor(int(encoded>>2)),rev=encoded&1;
            if(supplement) {
                auto near=std::lower_bound(existing.begin(),existing.end(),ShortSearch::hitKey(d-7,rev,0));
                if(near!=existing.end() && *near<=ShortSearch::hitKey(d+7,rev,0)) continue;
            }
            int cid=target.chrom(d+n/2);
            ShortCandidate c{d,rev,cid,0};
            if(!supplement && !changed(encoded,stamps,n)) {
                c.cost=hit.cost;c.ham=c.cost+hit.gapped;c.nll=hit.likelihood/64.;
                c.wide=encoded&2;c.scored=true;
                s.cand.push_back(c);continue;
            }
            s.evaluate(target,c);
            if((encoded&2) && d>=24 && d+n+25<=int(target.dna.size())) {
                int center=d;
                c.cost=affineStrip<false>(s.read,rev,target,center,48,nullptr);
                c.nll=c.cost;c.wide=true;
            }
            if(c.cost<=n*3/2) s.cand.push_back(c);
        }
    }
};

// Pack only the pairs scheduled for consensus mapping. A base and its FASTQ
// quality share one byte. All mapping decisions treat quality above 62 identically.
struct DeferredReads {
    struct Chunk { vector<char> data; vector<u32> offsets; vector<PairCache> cached; };
    vector<Chunk> chunks;
    size_t size=0;
    static void scalar(vector<char>& data,u32 value) {
        size_t n=data.size(); data.resize(n+4); memcpy(data.data()+n,&value,4);
    }
    static bool affected(const Chunk& chunk,size_t i,const vector<int>& stamps) {
        u32 lengths[2];
        memcpy(lengths,chunk.data.data()+chunk.offsets[i]+sizeof(u32),sizeof(lengths));
        const auto& pair=chunk.cached[i];
        return pair.affected(stamps,0,int(lengths[0])) || pair.affected(stamps,1,int(lengths[1]));
    }
    static void packRead(vector<char>& data,const Read& read) {
        size_t at=data.size(); data.resize(at+read.seq.size());
        for(size_t i=0;i<read.seq.size();++i) {
            unsigned b=baseCode[(uint8_t)read.seq[i]],q=std::clamp(int(read.qual[i])-33,0,62);
            data[at+i]=char(b==4?255:(q<<2)|b);
        }
    }
    void add(const Read& a,const Read& b,PairCache&& item) {
        if(chunks.empty() || chunks.back().data.size()>(1<<21)) chunks.emplace_back();
        auto& c=chunks.back();
        c.cached.emplace_back(std::move(item));
        c.offsets.push_back(u32(c.data.size()));
        scalar(c.data,u32(a.name.size())); scalar(c.data,u32(a.seq.size())); scalar(c.data,u32(b.seq.size()));
        c.data.insert(c.data.end(),a.name.begin(),a.name.end());
        packRead(c.data,a); packRead(c.data,b); ++size;
    }
    static void get(const Chunk& c,size_t i,Read& a,Read& b) {
        const char* p=c.data.data()+c.offsets[i];
        u32 n[3]; memcpy(n,p,12); p+=12;
        a.name.assign(p,n[0]); p+=n[0]; b.name=a.name;
        if(b.name.size()>2 && b.name[b.name.size()-2]=='/') b.name.back()='2';
        auto decode=[&](Read& r,u32 len) {
            r.seq.resize(len); r.qual.resize(len);
            for(u32 j=0;j<len;++j) {
                unsigned code=(uint8_t)*p++;
                r.seq[j]=code==255?'N':"ACGT"[code&3];
                r.qual[j]=char(33+(code==255?0:code>>2));
            }
        };
        decode(a,n[1]); decode(b,n[2]);
    }
};
