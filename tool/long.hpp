#pragma once
#include "extension.hpp"
#include "consensus.hpp"

struct LongVote { int cid,rev,bin,d,tile,word; double weight; };
struct LongRegion { int cid,rev,d; double weight; };
class LongSearch {
    vector<QuerySeed> seeds;
    vector<LongVote> votes;
    vector<LongRegion> bins, regions;
    vector<Seed> localSeeds;
    void locate(const string& query,const Reference& ref,const Index& ix,bool ont) {
        querySeeds(ix,query,seeds);
        int n=int(query.size()), step=std::max(16,n/120), width=std::max(48,n/(ont?55:160));
        votes.clear(); bins.clear(); regions.clear();
        for(size_t i=0;i<seeds.size();) {
            size_t j=i+1, pick=i;
            int tile=seeds[i].q/step;
            while(j<seeds.size() && seeds[j].q/step==tile) {
                if(seeds[j].hits.count<seeds[pick].hits.count) pick=j;
                ++j;
            }
            size_t second=j;
            for(size_t v=i;v<j;++v) {
                if(std::abs(seeds[v].q-seeds[pick].q)<ix.k) continue;
                if(second==j || seeds[v].hits.count<seeds[second].hits.count) second=v;
            }
            for(size_t which:{pick,second}) {
                if(which==j) continue;
                auto& s=seeds[which];
                int skip=std::max(1,(s.hits.count+1535)/1536);
                double weight=1/std::sqrt(double(s.hits.count));
                for(int v=0;v<s.hits.count;v+=skip) {
                    u32 loc=s.hits.begin[v].loc;
                    int pos=int(loc>>1),rev=s.flip^(loc&1),cid=ref.chrom(pos);
                    int d=pos-(rev?n-ix.k-s.q:s.q);
                    votes.push_back({cid,rev,(d+n)/width,d,tile,int(which==second),weight});
                }
            }
            i=j;
        }
        auto less=[](const LongVote& a,const LongVote& b) {
            if(a.cid!=b.cid) return a.cid<b.cid;
            if(a.rev!=b.rev) return a.rev<b.rev;
            if(a.bin!=b.bin) return a.bin<b.bin;
            return a.tile!=b.tile?a.tile<b.tile:a.word<b.word;
        };
        std::sort(votes.begin(),votes.end(),less);
        for(size_t i=0;i<votes.size();) {
            size_t j=i; int last=-1; double total=0, weightedPos=0;
            while(j<votes.size() && votes[j].cid==votes[i].cid && votes[j].rev==votes[i].rev && votes[j].bin==votes[i].bin) {
                int word=votes[j].tile*2+votes[j].word;
                if(word!=last) {
                    double w=votes[j].weight*(votes[j].word?.8:1.);
                    total+=w; weightedPos+=w*votes[j].d;last=word;
                }
                ++j;
            }
            bins.push_back({votes[i].cid,votes[i].rev,int(std::llround(weightedPos/total)),total});
            i=j;
        }
        size_t keep=std::min(size_t(64),bins.size());
        std::partial_sort(bins.begin(),bins.begin()+keep,bins.end(),[](auto& a,auto& b){return a.weight>b.weight;});
        for(size_t i=0;i<keep && regions.size()<16;++i) {
            auto& v=bins[i]; bool duplicate=false;
            for(auto& r:regions) if(r.cid==v.cid && r.rev==v.rev && std::abs(r.d-v.d)<width*2) duplicate=true;
            if(!duplicate && v.weight>=bins[0].weight*.045) regions.push_back(v);
        }
    }
    struct Anchor { int q,r,len; };
    struct Chain {
        LongRegion region;
        vector<Anchor> path;
        int exact=0;
        double score=0;
    };
    struct LongFit { Placement p; int cost,aligned; double loss=0; };
    vector<Anchor> raw,segments;
    vector<int> predecessor;
    vector<double> chainScore;
    vector<Chain> chains;
    WaveAligner wave;
    string reverse,tailQuery,tailRef;
    Cigar tailOps;

    void globalAnchors(const string& q,const Reference& ref,int k,const LongRegion& locus,int band) {
        int n=int(q.size()); const auto& contig=ref.ctg[locus.cid];
        int spacing=std::clamp(n/1800,8,48),lastDense=-spacing;
        for(auto& s:seeds) {
            int qi=locus.rev?n-k-s.q:s.q, center=locus.d+qi;
            u32 lo=2u*std::max(contig.beg,center-band), hi=2u*std::max(0,std::min(contig.end-k+1,center+band+1));
            if(lo>=hi) continue;
            auto p=s.hits.begin, end=p+s.hits.count;
            if(s.hits.count>8) {
                auto before=[](Seed a,u32 b){return a.loc<b;};
                p=std::lower_bound(p,end,lo,before); end=std::lower_bound(p,end,hi,before);
                // Tandem repeats can contribute hundreds of equivalent offsets to one seed.
                if(end-p>24) {
                    if(s.q-lastDense<spacing) continue;
                    lastDense=s.q;
                    auto mid=std::lower_bound(p,end,u32(std::max(0,center))*2,before);
                    p=std::max(p,std::min(end-24,mid-std::min<std::ptrdiff_t>(12,mid-p)));
                    end=p+24;
                }
            }
            for(;p<end;++p) {
                if(p->loc<lo || p->loc>=hi || int((p->loc&1)^s.flip)!=locus.rev) continue;
                int ri=int(p->loc>>1);
                if(!memcmp(q.data()+qi,ref.dna.data()+ri,k)) raw.push_back({qi,ri,k});
            }
        }
    }

    void localAnchors(const string& q,const Reference& ref,int k,int w,const LongRegion& locus,int band) {
        int n=int(q.size()); const auto& contig=ref.ctg[locus.cid];
        int lo=std::max(contig.beg,locus.d-band),hi=std::min(contig.end,locus.d+n+band);
        if(hi<=lo) return;
        int spacing=std::clamp(n/1800,8,48),lastDense=lo-spacing;
        minimizers(ref.dna.data()+lo,hi-lo,k,w,[&](u32 key,int p,int flip){
            int r=lo+p, expected=r-locus.d;
            int fwd=locus.rev?n-k-expected:expected;
            u32 first=u32(std::max(0,fwd-band))*2,last=u32(std::max(0,fwd+band))*2+1;
            auto seek=[&](u32 loc) {
                u64 point=(u64(key)<<32)|loc;
                return std::lower_bound(localSeeds.begin(),localSeeds.end(),point,
                    [](Seed s,u64 p){return ((u64(s.key)<<32)|s.loc)<p;});
            };
            auto start=seek(first);
            if(start==localSeeds.end() || start->key!=key || start->loc>last) return;
            auto end=start;
            while(end!=localSeeds.end() && end->key==key && end->loc<=last && end-start<25) ++end;
            if(end-start==25) {
                if(r-lastDense<spacing) return;
                lastDense=r;
                auto mid=seek(u32(std::max(0,fwd))*2);
                start=mid-std::min<std::ptrdiff_t>(12,mid-start);
                end=start+std::min<std::ptrdiff_t>(24,localSeeds.end()-start);
            }
            for(auto it=start;it!=end && it->key==key && it->loc<=last;++it) {
                if(int((it->loc&1)^flip)!=locus.rev) continue;
                int qi=int(it->loc>>1); if(locus.rev) qi=n-k-qi;
                if(!memcmp(q.data()+qi,ref.dna.data()+r,k)) raw.push_back({qi,r,k});
            }
        });
    }

    void chain(const string& q,const Reference& ref,int k,int w,const LongRegion& locus,
               bool ont,bool local,Chain& result) {
        raw.clear(); segments.clear(); result.path.clear();
        result.region=locus; result.exact=0;result.score=0;
        int n=int(q.size()),band=std::max(72,n/(ont?25:75)+40);
        const auto& contig=ref.ctg[locus.cid];
        if(local) localAnchors(q,ref,k,w,locus,band);
        else globalAnchors(q,ref,k,locus,band);
        if(raw.empty()) return;
        std::sort(raw.begin(),raw.end(),[](Anchor a,Anchor b){
            if(a.r-a.q!=b.r-b.q) return a.r-a.q<b.r-b.q;
            return a.q<b.q;
        });
        // Coalesce exact intervals on each diagonal before computing predecessors.
        for(size_t i=0;i<raw.size();) {
            Anchor a=raw[i++];
            while(i<raw.size() && raw[i].r-raw[i].q==a.r-a.q && raw[i].q<=a.q+a.len) {
                a.len=std::max(a.len,raw[i].q+k-a.q); ++i;
            }
            if(!segments.empty()) {
                const auto& prev=segments.back();
                if(prev.r-prev.q==a.r-a.q && a.q>=prev.q && a.q+a.len<=prev.q+prev.len) continue;
            }
            int extra=samePrefix(q.data()+a.q+a.len,ref.dna.data()+a.r+a.len,
                                 std::min(n-a.q-a.len,contig.end-a.r-a.len));
            a.len+=extra;
            while(a.q>0 && a.r>contig.beg && q[a.q-1]==ref.dna[a.r-1]) {
                --a.q; --a.r; ++a.len;
            }
            if(segments.empty() || segments.back().q!=a.q || segments.back().r!=a.r)
                segments.push_back(a);
        }
        std::sort(segments.begin(),segments.end(),[](Anchor a,Anchor b){
            if(a.q!=b.q) return a.q<b.q;
            if(a.r!=b.r) return a.r<b.r;
            return a.len>b.len;
        });
        size_t count=segments.size();
        predecessor.resize(count); chainScore.resize(count);
        int best=0;
        for(int i=0;i<int(count);++i) {
            const auto& cur=segments[i]; double top=cur.len; int who=-1;
            auto tryPrev=[&](int j) {
                const auto& prev=segments[j];
                int dq=cur.q-prev.q, dr=cur.r-prev.r;
                if(dq<=0 || dr<=0) return;
                int overlap=std::max(0,prev.len-std::min(dq,dr));
                if(overlap>=cur.len) return;
                int drift=std::abs(dq-dr),gap=std::max(0,std::min(dq,dr)-prev.len);
                double value=chainScore[j]+cur.len-overlap-0.36*drift-0.018*gap;
                if(value>top) {top=value;who=j;}
            };
            int lower=std::max(0,i-48);
            if(best<lower) tryPrev(best);
            for(int j=i-1;j>=lower;--j) tryPrev(j);
            predecessor[i]=who; chainScore[i]=top;
            if(top>chainScore[best]) best=i;
        }
        result.score=chainScore[best];
        auto& path=result.path;
        for(int j=best;j>=0;j=predecessor[j]) path.push_back(segments[j]);
        std::reverse(path.begin(),path.end());
        int qEnd=0,rEnd=contig.beg;
        for(auto& a:path) {
            int overlap=std::max({0,qEnd-a.q,rEnd-a.r});
            a.q+=overlap; a.r+=overlap; a.len-=overlap;
            result.exact+=a.len; qEnd=a.q+a.len; rEnd=a.r+a.len;
        }
    }
    int tail(const char* q,int n,const char* r,int m,Cigar& cigar,int& consumed) {
        int budget=std::min(240,20+n/5);
        int dist=wave.align(q,n,r,m,true,budget,cigar,consumed);
        if(dist>=0 && dist<=std::max(8,n*2/5)) return dist;
        cigar.ops.clear(); cigar.add('S',n); consumed=0;
        return n;
    }
    LongFit fit(const Chain& c,const string& query,const Reference& ref) {
        const auto& contig=ref.ctg[c.region.cid]; const auto& first=c.path.front();
        int n=int(query.size()),cost=0,used=0;
        int targetLen=std::min(first.r-contig.beg,first.q+first.q/6+24);
        tailQuery.assign(query.data(),first.q); std::reverse(tailQuery.begin(),tailQuery.end());
        tailRef.assign(ref.dna.data()+first.r-targetLen,targetLen); std::reverse(tailRef.begin(),tailRef.end());
        tailOps.ops.clear();
        cost+=tail(tailQuery.data(),first.q,tailRef.data(),targetLen,tailOps,used);
        Cigar cg;
        for(auto it=tailOps.ops.rbegin();it!=tailOps.ops.rend();++it) cg.add(it->first,it->second);
        int start=first.r-used,qp=first.q,rp=first.r;
        for(auto& a:c.path) {
            int dq=a.q-qp, dr=a.r-rp;
            if(dq || dr) {
                int budget=std::min(280,std::abs(dq-dr)+18+std::max(dq,dr)/5);
                int d=wave.align(query.data()+qp,dq,ref.dna.data()+rp,dr,false,budget,cg,used);
                if(d<0) {
                    cg.add('I',dq); cg.add('D',dr); d=std::max(dq,dr);
                }
                cost+=d;
            }
            cg.add('M',a.len); qp=a.q+a.len; rp=a.r+a.len;
        }
        tailOps.ops.clear(); targetLen=std::min(contig.end-rp,n-qp+(n-qp)/6+24);
        cost+=tail(query.data()+qp,n-qp,ref.dna.data()+rp,targetLen,tailOps,used);
        for(auto [op,len]:tailOps.ops) cg.add(op,len);
        int aligned=n;
        for(auto [op,len]:cg.ops) if(op=='S') aligned-=len;
        return {{c.region.cid,start,rp+used-start,c.region.rev,0,cg.str()},cost,aligned};
    }
    double loss(const Read& read,const Reference& ref,const Placement& p,bool ont,const BaseEvidence* model) {
        const auto& seq=p.rev?reverse:read.seq; int n=int(seq.size()),q=0,r=p.start;
        double total=0;
        cigarRuns(p.cigar,[&](char op,int count) {
            if(op=='M') {
                for(int j=0;j<count;++j) {
                    int phred=read.qual[p.rev?n-1-q-j:q+j]-33;
                    if(model) {
                        unsigned b=baseCode[(uint8_t)seq[q+j]];
                        if(b>=4) total+=1.4;
                        else {
                            int state=model->states[r+j],z=b*9+std::clamp(phred/5,0,8);
                            int depth=(state>>4)&15;
                            double weight=model->variant/(model->variant+.10*model->trainingError/(depth+1));
                            double trained=model->losses[state][z], prior=model->losses[state&15][z];
                            total+=(prior+weight*(trained-prior))/256.;
                        }
                    } else if(seq[q+j]!=ref.dna[r+j]) {
                        total+=std::clamp(1.1+.23*phred,2.0,ont?5.5:6.5);
                    }
                }
                q+=count;r+=count;
            } else {
                if(op=='S') total+=6.+1.6*count;
                else total+=(ont?4.3:6.7)+(ont?1.6:1.8)*std::min(count-1,20)+.4*std::max(0,count-21);
                if(op=='D') r+=count;else q+=count;
            }
        });
        return total;
    }
    Placement place(const Read& read,const Reference& ref,int k,int w,bool ont,bool local,const BaseEvidence* model) {
        if(regions.empty()) return {};
        revcomp(read.seq,reverse);
        chains.resize(regions.size());
        for(size_t i=0;i<regions.size();++i)
            chain(regions[i].rev?reverse:read.seq,ref,k,w,regions[i],ont,local,chains[i]);
        std::sort(chains.begin(),chains.end(),[](const Chain& a,const Chain& b){return a.score>b.score;});
        if(chains.front().path.empty()) return {};
        int n=int(read.seq.size());
        vector<LongFit> fits;
        for(auto& c:chains) {
            if(c.path.empty() || c.score<chains.front().score*.48) break;
            auto f=fit(c,c.region.rev?reverse:read.seq,ref);
            if(f.p.span>0 && f.aligned>=std::min(n/2,120) && f.cost<n*.78) fits.push_back(std::move(f));
        }
        if(fits.empty()) return {};
        if(fits.size()>1) {
            for(auto& f:fits) {
                double weight=model?.85:.65;
                f.loss=weight*loss(read,ref,f.p,ont,model)+(1.-weight)*2.8*f.cost;
            }
            std::sort(fits.begin(),fits.end(),[](auto& a,auto& b){return a.loss<b.loss;});
        }
        Placement p=std::move(fits[0].p);
        double mass=0;
        for(size_t i=1;i<fits.size();++i) {
            auto& alt=fits[i];
            int overlap=std::min(alt.p.start+alt.p.span,p.start+p.span)-std::max(alt.p.start,p.start);
            if(alt.p.cid==p.cid && alt.p.rev==p.rev && overlap>=std::min(p.span,alt.p.span)*.80) continue;
            mass+=std::exp(-.75*std::min(48.,alt.loss-fits.front().loss));
        }
        p.mq=mass<1e-7?60:std::clamp(int(4.343*std::log1p(1/mass)+.5),0,60);
        if(fits[0].cost>n*.22 || fits[0].aligned<n*.65) p.mq=std::min(p.mq,12);
        return p;
    }
public:
    const vector<LongRegion>& candidates() const {return regions;}
    Placement map(const Read& read,const Reference& ref,const Index& ix,bool ont,const BaseEvidence* model=nullptr,
                  const vector<LongRegion>* prior=nullptr,const CoordinateMap* lift=nullptr) {
        locate(read.seq,ref,ix,ont);
        if(prior) for(auto old:*prior) {
            old.d=lift->toDonor(old.d);
            int band=std::max(48,int(read.seq.size())/(ont?40:100));
            bool duplicate=false;
            for(auto& here:regions)
                if(here.cid==old.cid && here.rev==old.rev && std::abs(here.d-old.d)<band) duplicate=true;
            if(!duplicate) regions.push_back(old);
        }
        return place(read,ref,ix.k,ix.w,ont,false,model);
    }
    Placement revisit(const Read& read,const Reference& donor,const vector<LongRegion>& original,
                      const CoordinateMap& lift,bool ont,const BaseEvidence& model) {
        int k=ont?15:19,w=ont?10:12;
        regions=original;
        for(auto& locus:regions) locus.d=lift.toDonor(locus.d);
        localSeeds.clear();
        minimizers(read.seq.data(),int(read.seq.size()),k,w,[&](u32 key,int q,int flip) {
            localSeeds.push_back({key,u32(q*2+flip)});
        });
        std::sort(localSeeds.begin(),localSeeds.end(),[](Seed a,Seed b){
            return a.key!=b.key?a.key<b.key:a.loc<b.loc;
        });
        return place(read,donor,k,w,ont,true,&model);
    }
};
