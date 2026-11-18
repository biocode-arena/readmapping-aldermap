#include "common.hpp"
#include "short.hpp"
#include "long_run.hpp"

static vector<string> split(const string& s,char delim) {
    vector<string> items;
    size_t i=0;
    for(;;) {
        size_t j=s.find(delim,i);
        items.push_back(s.substr(i,j==string::npos?j:j-i));
        if(j==string::npos) break;
        i=j+1;
    }
    return items;
}
static double median(vector<int>& v) {
    auto it=v.begin()+v.size()/2; std::nth_element(v.begin(),it,v.end()); return *it;
}
static Library learnLibrary(const vector<Read>& a,const vector<Read>& b,int count,
                            const Reference& ref,const Index& ix,int threads) {
    int n=std::min(count,3072); vector<int> samples(n,-1),repeated(n,-1);
    #pragma omp parallel num_threads(threads)
    {
        ShortSearch x,y;
        #pragma omp for schedule(dynamic,32)
        for(int i=0;i<n;++i) {
            x.find(a[i],ref,ix); y.find(b[i],ref,ix);
            double altx,alty; int xi=bestSingle(x,altx),yi=bestSingle(y,alty);
            if(xi<0 || yi<0) continue;
            auto& ca=x.cand[xi]; auto& cb=y.cand[yi];
            int frag=fragment(ca,int(a[i].seq.size()),cb,int(b[i].seq.size()));
            if(ca.cost<=36 && cb.cost<=36 && altx-ca.cost>=8 && alty-cb.cost>=8 && frag>0 && frag<4000) {
                samples[i]=frag;
                continue;
            }
            // Mapping to different copies can still give the same insert length.
            // Keep the length if all near-optimal inward pairs agree on it.
            int best=INF,length=-1,least=std::min(a[i].seq.size(),b[i].seq.size())-16;
            auto options=[&](auto visit) {
                for(auto& u:x.cand) if(u.cost<=ca.cost+18 && u.cost<=65)
                    for(auto& v:y.cand) if(v.cost<=cb.cost+18 && v.cost<=65) {
                        int f=fragment(u,int(a[i].seq.size()),v,int(b[i].seq.size()));
                        if(f>=std::max(1,least) && f<4000) visit(u.cost+v.cost,f);
                    }
            };
            options([&](int cost,int f) {if(cost<best) {best=cost;length=f;}});
            if(length<0) continue;
            bool consistent=true;
            options([&](int cost,int f) {if(cost<=best+6 && std::abs(f-length)>20) consistent=false;});
            if(consistent) repeated[i]=length;
        }
    }
    samples.erase(std::remove(samples.begin(),samples.end(),-1),samples.end());
    if(samples.size()<128) for(int f:repeated) if(f>0) samples.push_back(f);
    Library lib;
    if(samples.size()>=24) {
        lib.mean=median(samples);
        for(int& f:samples) f=std::abs(f-int(lib.mean));
        lib.sd=std::max(8.0,1.4826*median(samples));
    }
    std::cerr<<"Fragment median "<<lib.mean<<", robust SD "<<lib.sd<<" from "<<samples.size()<<" pairs\n";
    lib.tabulate();
    return lib;
}
static void run(int argc,char** argv) {
    const auto started=RunClock::now();
    if(argc!=5) throw std::runtime_error("usage: run.sh ref.fa manifest.tsv out.sam threads");
    int threads=std::max(1,std::stoi(argv[4]));
    omp_set_dynamic(0); omp_set_num_threads(threads);
    std::filesystem::path manifest(argv[2]); std::ifstream info(manifest);
    string header,row;
    if(!std::getline(info,header) || !std::getline(info,row)) throw std::runtime_error("empty manifest");
    if(!row.empty() && row.back()=='\r') row.pop_back();
    auto fields=split(row,'\t');
    if(fields.size()!=3) throw std::runtime_error("invalid manifest");
    auto paths=split(fields[2],','); bool paired=fields[1]=="illumina",ont=fields[1]=="ont";
    if((!paired && !ont && fields[1]!="hifi") || paths.size()!=(paired?2u:1u))
        throw std::runtime_error("invalid technology or FASTQ count");
    Fastq fq1((manifest.parent_path()/paths[0]).string());
    std::unique_ptr<Fastq> fq2;
    if(paired) fq2=std::make_unique<Fastq>((manifest.parent_path()/paths[1]).string());
    Reference ref(argv[1]);
    const auto refineUntil=started+std::chrono::seconds(ref.dna.size()<=8000000?830:3400);
    auto ix=std::make_unique<Index>(ref,paired?17:(ont?15:19),paired?7:(ont?10:12),threads,paired);
    std::ofstream out(argv[3],std::ios::binary);
    if(!out) throw std::runtime_error("cannot write SAM output");
    out<<"@HD\tVN:1.6\tSO:unsorted\n";
    for(auto& c:ref.ctg) out<<"@SQ\tSN:"<<c.name<<"\tLN:"<<c.end-c.beg<<"\n";
    out<<"@PG\tID:AlderMap\tPN:AlderMap\tVN:0.1.0\n";
    if(!paired) {
        mapLongFile(fq1,ref,ix,out,threads,ont,refineUntil);
        out.close();
        if(!out) throw std::runtime_error("SAM close failed");
        return;
    }
    constexpr int batch=8192,block=32;
    vector<Read> a(batch),b(batch),nextA(batch),nextB(batch);
    vector<string> lines((batch+block-1)/block);
    Library lib; bool first=true;
    Pileup pile(ref.dna.size(),threads);
    DeferredReads deferred;
    vector<PairCache> cache(batch);
    vector<uint8_t> hold(batch);
    size_t initialReview=0;
    auto render=[&](string& text,const Read& a,const Read& b,const Placement& p,const Placement& q,bool proper) {
        proper=proper && p.cid>=0 && q.cid>=0;
        samLine(text,a.name,p,&q,1,proper,ref); samLine(text,b.name,q,&p,2,proper,ref);
    };
    auto fill=[&](vector<Read>& left,vector<Read>& right) {
        int n=0;
        while(n<batch && fq1.next(left[n])) {
            if(!fq2->next(right[n])) throw std::runtime_error("mate file ended early");
            ++n;
        }
        return n;
    };
    for(int count=fill(a,b);count;) {
        int following=0;std::exception_ptr readError;
        if(first) lib=learnLibrary(a,b,count,ref,*ix,threads);
        first=false;
        int nb=(count+block-1)/block;
        #pragma omp parallel for num_threads(threads) schedule(dynamic,1)
        for(int t=-1;t<nb;++t) {
            if(t<0) {
                try {following=fill(nextA,nextB);} catch(...) {readError=std::current_exception();}
                continue;
            }
            thread_local ShortSearch x,y;
            auto& buf=lines[t]; buf.clear();
            for(int i=t*block;i<std::min(count,(t+1)*block);++i) {
                x.find(a[i],ref,*ix); y.find(b[i],ref,*ix);
                Choice pick=seedPair(x,y,ref,*ix,lib);
                Placement p=placed(x,pick.a,pick.qa,ref),q=placed(y,pick.b,pick.qb,ref);
                auto& saved=cache[i];
                int quality=std::min(p.mq,q.mq);
                saved.done=pick.proper && quality>=35 && (quality>=50 ||
                    independentUniqueSeeds(x,pick.a,ix->k)+independentUniqueSeeds(y,pick.b,ix->k)>=2);
                hold[i]=!saved.done || pick.alternativeRatio>std::exp(-36.) || (x.limited && y.limited);
                if(saved.done) {
                    int worker=omp_get_thread_num();
                    pile.observe(p,x.read,ref,worker); pile.observe(q,y.read,ref,worker);
                    if(hold[i]) {
                        saved.trained[0]=p;saved.trained[1]=q;saved.phaseCeiling=35;
                    } else render(buf,a[i],b[i],p,q,true);
                }
                if(hold[i]) {
                    saved.initial(p,0);saved.initial(q,1);
                    saved.capture(x,0,nullptr);saved.capture(y,1,nullptr);
                    saved.sam.clear(); render(saved.sam,a[i],b[i],p,q,pick.proper);
                }
            }
        }
        if(readError) std::rethrow_exception(readError);
        for(int j=0;j<nb;++j) out<<lines[j];
        for(int i=0;i<count;++i) if(hold[i]) {
            initialReview+=cache[i].done;
            deferred.add(a[i],b[i],std::move(cache[i]));
        }
        if(!out) throw std::runtime_error("SAM write failed");
        a.swap(nextA);b.swap(nextB);count=following;
    }
    if(fq2->next(b[0])) throw std::runtime_error("extra mate record");
    ix.reset();
    size_t unresolved=deferred.size-initialReview;
    BaseEvidence evidence;
    Reference donor; CoordinateMap lift;
    int cutoff=29,passes=0;
    bool refresh=false;
    auto refine=[&](int round,bool final,bool reseed) {
        pile.consensus(ref,donor,lift,evidence,round);
        if(reseed) ix=std::make_unique<Index>(donor,17,7,threads,true);
        const auto stamps=pile.changes();
        int promoted=0;
        for(auto& chunk:deferred.chunks) {
            if(RunClock::now()>=refineUntil) break;
            int count=int(chunk.offsets.size());
            #pragma omp parallel for num_threads(threads) schedule(dynamic,16) reduction(+:promoted)
            for(int i=0;i<count;++i) {
                thread_local ShortSearch x,y;
                thread_local Read ar,br;
                thread_local EvidencePatch patch;
                auto& saved=chunk.cached[i];
                if(saved.done && !final) continue;
                if(!reseed && !(refresh && saved.confidence>=cutoff) &&
                   !DeferredReads::affected(chunk,i,stamps)) continue;
                DeferredReads::get(chunk,i,ar,br);
                if(reseed) {x.find(ar,donor,*ix);y.find(br,donor,*ix);}
                saved.restore(x,0,ar,donor,lift,stamps,reseed);
                saved.restore(y,1,br,donor,lift,stamps,reseed);
                auto pick=reseed?seedPair(x,y,donor,*ix,lib):mapPair(x,y,donor,lib);
                if(x.cand.size()>1 || y.cand.size()>1) {
                    bool exclude=final && saved.done;
                    if(exclude) excludeFragment(patch,evidence,lift,saved.trained,x,y);
                    evidence.score(x,donor,exclude?&patch:nullptr);
                    evidence.score(y,donor,exclude?&patch:nullptr);
                    pick=choosePair(x,y,lib);
                }
                auto p=placed(x,pick.a,pick.qa,donor),q=placed(y,pick.b,pick.qb,donor);
                lift.lift(p);lift.lift(q);
                saved.confidence=pick.proper?std::min(p.mq,q.mq):0;
                int ceiling=round==1?35:std::max(10,int(cutoff-4.343*std::log(double(round-1))));
                if(final && saved.done) ceiling=saved.phaseCeiling;
                saved.calibrate(p,0,ceiling);saved.calibrate(q,1,ceiling);
                saved.sam.clear();render(saved.sam,ar,br,p,q,pick.proper);
                saved.round=round;
                saved.capture(x,0,&lift);saved.capture(y,1,&lift);
                if(final) {
                    auto moved=[](const Placement& old,const Placement& next,int length) {
                        return old.cid!=next.cid || old.rev!=next.rev || std::abs(old.start-next.start)>length/4;
                    };
                    bool relocate=saved.done && saved.confidence>=std::min(24,12+3*int(saved.moves)) &&
                                  (moved(saved.trained[0],p,int(ar.seq.size())) ||
                                   moved(saved.trained[1],q,int(br.seq.size())));
                    if(relocate || (!saved.done && saved.confidence>=29)) {
                        int worker=omp_get_thread_num();
                        if(relocate) {
                            ++saved.moves;
                            pile.observe(saved.trained[0],x.read,ref,worker,round,-1);
                            pile.observe(saved.trained[1],y.read,ref,worker,round,-1);
                        }
                        saved.done=true;saved.phaseCeiling=std::min(ceiling,29);
                        saved.trained[0]=p;saved.trained[1]=q;
                        pile.observe(p,x.read,ref,worker,round);pile.observe(q,y.read,ref,worker,round);
                        ++promoted;
                    }
                    continue;
                }
                saved.done=saved.confidence>=cutoff;
                if(saved.done) {
                    saved.trained[0]=p;saved.trained[1]=q;saved.phaseCeiling=ceiling;
                    int worker=omp_get_thread_num();
                    pile.observe(p,x.read,ref,worker,round);pile.observe(q,y.read,ref,worker,round);
                    ++promoted;
                }
            }
        }
        ix.reset();return promoted;
    };
    for(int round=1;unresolved && round<=160 && pile.hasObservations() && RunClock::now()<refineUntil;++round) {
        passes=round;
        int promoted=refine(round,false,round==1);
        unresolved-=promoted;refresh=false;
        if(promoted<=std::max(2,int(unresolved/2500))) {
            if(cutoff==29) {cutoff=22;refresh=true;}
            else if(cutoff==22) {cutoff=16;refresh=true;}
            else if(cutoff==16) {cutoff=12;refresh=true;}
            else if(!promoted) break;
        }
    }
    if(deferred.size>unresolved && RunClock::now()<refineUntil) {
        refresh=false;
        for(int step=1;step<=16 && RunClock::now()<refineUntil;++step) {
            int changed=refine(passes+step,true,step==1);
            if(!changed) break;
            std::cerr<<"Pairs with revised pileup contributions: "<<changed<<"\n";
        }
    }
    if(deferred.size) std::cerr<<"Consensus resolved "<<deferred.size-initialReview-unresolved<<" of "
                              <<deferred.size-initialReview<<" deferred pairs in "<<passes
                              <<" passes, with "<<initialReview<<" initial pairs held for review\n";
    for(auto& chunk:deferred.chunks) for(auto& saved:chunk.cached) out<<saved.sam;
    out.close();
    if(!out) throw std::runtime_error("SAM close failed");
}
int main(int argc,char** argv) {
    try { run(argc,argv); }
    catch(const std::exception& e) { std::cerr<<"AlderMap: "<<e.what()<<'\n'; return 1; }
    return 0;
}
