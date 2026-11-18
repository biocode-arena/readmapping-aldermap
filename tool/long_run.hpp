#pragma once
#include "long.hpp"

struct PendingLong {
    Read read;
    vector<LongRegion> loci;
    Placement best;
    int originalStart=-1,originalQ=0;
    int last=0;
    bool done=false;
    bool affected(const vector<int>& stamps) const {
        int n=int(read.seq.size()),band=n/20+96;
        for(const auto& l:loci) {
            int lo=std::max(0,l.d-band)/256,hi=std::min(int(stamps.size())-1,(l.d+n+band)/256);
            for(int b=lo;b<=hi;++b) if(stamps[b]>=last) return true;
        }
        return loci.empty();
    }
};
inline void mapLongFile(Fastq& fq,const Reference& ref,std::unique_ptr<Index>& ix,
                        std::ofstream& out,int threads,bool ont,RunClock::time_point refineUntil) {
    constexpr int block=128;
    vector<Read> reads(block),upcoming(block);
    vector<PendingLong> work(block),pending;
    vector<string> buffers(block);
    Pileup pile(ref.dna.size(),threads,ont);
    auto fill=[&](vector<Read>& r) {
        int n=0;while(n<block && fq.next(r[n])) ++n;return n;
    };
    for(int n=fill(reads);n;) {
        int following=0;std::exception_ptr readError;
        #pragma omp parallel for num_threads(threads) schedule(dynamic,1)
        for(int i=-1;i<n;++i) {
            if(i<0) {
                try {following=fill(upcoming);} catch(...) {readError=std::current_exception();}
                continue;
            }
            thread_local LongSearch mapper;
            thread_local OrientedRead oriented;
            auto& r=reads[i]; Placement p=mapper.map(r,ref,*ix,ont);
            buffers[i].clear();work[i].done=p.mq>=35;
            if(work[i].done) {
                oriented.assign(r); pile.observe(p,oriented,ref,omp_get_thread_num());
                samLine(buffers[i],r.name,p,nullptr,0,false,ref);
            } else {
                work[i].originalStart=p.cid<0?-1:p.start*2+p.rev; work[i].originalQ=p.mq;
                work[i].loci=mapper.candidates();work[i].best=std::move(p);work[i].read=std::move(r);
            }
        }
        if(readError) std::rethrow_exception(readError);
        for(int i=0;i<n;++i) {
            if(work[i].done) out<<buffers[i];
            else pending.emplace_back(std::move(work[i]));
        }
        reads.swap(upcoming);n=following;
    }
    ix.reset();
    Reference donor;CoordinateMap lift;BaseEvidence evidence;
    for(int round=1;!pending.empty() && round<=16 && pile.hasObservations() && RunClock::now()<refineUntil;++round) {
        pile.consensus(ref,donor,lift,evidence,round);
        if(round==1) ix=std::make_unique<Index>(donor,ont?15:19,ont?10:12,threads);
        const auto stamps=pile.changes();
        int promoted=0;
        #pragma omp parallel for num_threads(threads) schedule(dynamic,1) reduction(+:promoted)
        for(int i=0;i<int(pending.size());++i) {
            auto& job=pending[i];
            if(job.done || RunClock::now()>=refineUntil || (round>1 && !job.affected(stamps))) continue;
            thread_local LongSearch mapper;
            thread_local OrientedRead oriented;
            Placement p;
            if(round==1) {
                p=mapper.map(job.read,donor,*ix,ont,&evidence,&job.loci,&lift);
                job.loci=mapper.candidates();
                for(auto& l:job.loci) l.d=lift.toOriginal(l.d);
            } else p=mapper.revisit(job.read,donor,job.loci,lift,ont,evidence);
            job.last=round;
            if(p.cid<0) continue;
            double depth=0; int sampled=0;
            for(int x=p.start;x<p.start+p.span;x+=64) {depth+=(evidence.states[x]>>4)&15; ++sampled;}
            int ceiling=std::min(38,int(16+3.2*depth/std::max(1,sampled)));
            if(round>1) ceiling=std::min(ceiling,std::max(14,int(26.-4.343*std::log(double(round)))));
            lift.lift(p);
            if(p.cid<0) continue;
            if(p.mq>=25) {
                oriented.assign(job.read);
                pile.observe(p,oriented,ref,omp_get_thread_num(),round);
                job.done=true; ++promoted;
            }
            if(job.originalStart>=0 && (job.originalStart&1)==p.rev && std::abs(job.originalStart/2-p.start)<64)
                ceiling=std::max(ceiling,job.originalQ);
            p.mq=std::min(p.mq,ceiling);
            job.best=std::move(p);
        }
        ix.reset();
        if(!promoted) break;
    }
    string line;
    for(auto& job:pending) {
        line.clear();samLine(line,job.read.name,job.best,nullptr,0,false,ref);out<<line;
    }
}
