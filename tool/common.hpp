#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <filesystem>
#include <exception>
#include <fstream>
#include <iostream>
#include <limits>
#include <memory>
#include <iterator>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
#include <omp.h>
#if defined(__SSE2__)
#include <immintrin.h>
#endif

// Public, opaque zlib streaming interface. The system supplies the shared library.
extern "C" {
struct gzFile_s;
using gzFile = gzFile_s*;
gzFile gzopen(const char*, const char*);
int gzbuffer(gzFile, unsigned);
int gzread(gzFile, void*, unsigned);
int gzclose(gzFile);
}
using std::string;
using std::vector;
using u32 = uint32_t;
using u64 = uint64_t;
using RunClock = std::chrono::steady_clock;
constexpr int INF = 10000000;

struct Read { string name, seq, qual; };

class Fastq {
    gzFile input;
    vector<char> buffer;
    size_t ptr = 0, end = 0;
    bool line(string& s) {
        s.clear();
        for (;;) {
            if (ptr == end) {
                int got = gzread(input, buffer.data(), unsigned(buffer.size()));
                if (got < 0) throw std::runtime_error("FASTQ decompression failed");
                if (!got) return !s.empty();
                ptr = 0;
                end = size_t(got);
            }
            const char* begin = buffer.data()+ptr;
            const char* nl = static_cast<const char*>(memchr(begin, '\n', end-ptr));
            size_t len = nl ? size_t(nl-begin) : end-ptr;
            s.append(begin, len);
            ptr += len;
            if (nl) {
                ++ptr;
                if (!s.empty() && s.back()=='\r') s.pop_back();
                return true;
            }
        }
    }
    string plus;
public:
    explicit Fastq(const string& path) : input(gzopen(path.c_str(),"rb")), buffer(1<<19) {
        if (!input) throw std::runtime_error("cannot open "+path);
        gzbuffer(input,1<<18);
    }
    ~Fastq() { gzclose(input); }
    bool next(Read& r) {
        if (!line(r.name)) return false;
        if (r.name.empty() || r.name[0]!='@' || !line(r.seq) || !line(plus) ||
            !line(r.qual) || plus.empty() || plus[0]!='+' || r.qual.size()!=r.seq.size())
            throw std::runtime_error("invalid FASTQ record");
        size_t space=r.name.find_first_of(" \t");
        if (space!=string::npos) r.name.resize(space);
        r.name.erase(0,1);
        return true;
    }
};

static const std::array<uint8_t,256> baseCode = [] {
    std::array<uint8_t,256> b{};
    b.fill(4);
    b['A']=b['a']=0; b['C']=b['c']=1; b['G']=b['g']=2; b['T']=b['t']=3;
    return b;
}();
inline void revcomp(const string& f, string& r) {
    r.resize(f.size());
    for (size_t i=0;i<f.size();++i) r[f.size()-1-i]="TGCAN"[baseCode[(uint8_t)f[i]]];
}

struct Contig { string name; int beg, end; };
struct Reference {
    string dna;
    vector<Contig> ctg;
    vector<int> blocks;
    Reference() = default;
    explicit Reference(const string& filename) {
        std::ifstream in(filename);
        if (!in) throw std::runtime_error("cannot open reference");
        std::error_code sizeError;auto bytes=std::filesystem::file_size(filename,sizeError);
        if(!sizeError) dna.reserve(bytes+bytes/100+1024);
        string line;
        while (std::getline(in,line)) {
            if (line.empty()) continue;
            if (line[0]=='>') {
                if (!ctg.empty()) ctg.back().end=int(dna.size());
                dna.append(256,'#');
                size_t brk=line.find_first_of(" \r\t",1);
                ctg.push_back({line.substr(1,brk==string::npos?brk:brk-1),int(dna.size()),0});
            } else {
                if (line.back()=='\r') line.pop_back();
                dna+=line;
            }
        }
        if (ctg.empty()) throw std::runtime_error("reference has no contigs");
        ctg.back().end=int(dna.size());
        dna.append(256,'#');
        indexContigs();
    }
    void indexContigs() {
        blocks.clear();
        int c=0;
        for (int i=0;i<int(dna.size());i+=1024) {
            while (c+1<int(ctg.size()) && ctg[c+1].beg<=i) ++c;
            blocks.push_back(c);
        }
    }
    int chrom(int pos) const {
        int c=blocks[unsigned(std::clamp(pos,0,int(dna.size())-1))>>10];
        while (c+1<int(ctg.size()) && ctg[c+1].beg<=pos) ++c;
        return c;
    }
};

struct Seed { u32 key, loc; }; // loc is twice the start plus canonical strand.
inline u32 seed_rank(u64 code) {
    code ^= code >> 19;
    code *= 0x9e3779b185ebca87ULL;
    return u32(code >> 32) ^ u32(code);
}

template<class Emit>
void minimizers(const char* seq, int n, int k, int w, Emit emit) {
    // Circular monotone queue. Emit each window minimum once.
    struct Item { u32 rank; int pos, flip; };
    Item queue[32];
    int head=0, tail=0, run=0, last=-1;
    u64 f=0, r=0, mask=(1ULL<<(2*k))-1;
    for (int i=0;i<n;++i) {
        unsigned base=baseCode[(uint8_t)seq[i]];
        if (base>3) {
            run=0; head=tail=0; f=r=0;
            continue;
        }
        f=((f<<2)|base)&mask;
        r=(r>>2)|(u64(3-base)<<(2*k-2));
        if (++run<k) continue;
        int pos=i-k+1;
        bool flip=r<f;
        u32 rank=seed_rank(std::min(f,r));
        while (tail>head && queue[(tail-1)&31].rank>=rank) --tail;
        queue[tail++&31]={rank,pos,flip};
        if (queue[head&31].pos<=pos-w) ++head;
        if (run>=k+w-1 && last!=queue[head&31].pos) {
            auto item=queue[head&31];
            emit((item.rank<<16)|(item.rank>>16),item.pos,item.flip);
            last=item.pos;
        }
    }
}

struct Range { const Seed* begin; int count; };
// Bases extending a canonical seed in either direction, nearest base first.
inline u32 flankWord(const char* seq,int at,int n,int k,int flip,int side,int& length) {
    bool forwards=bool(side)^bool(flip);
    int pos=forwards?at+k:at-1, step=forwards?1:-1;
    u32 word=0; length=0;
    for(int i=0;i<16 && pos>=0 && pos<n;++i,pos+=step) {
        unsigned base=baseCode[(uint8_t)seq[pos]];
        if(base>=4) break;
        word|=(base^(flip?3u:0u))<<(30-2*i); ++length;
    }
    return word;
}
struct Index {
    int k,w,shift;
    vector<Seed> table;
    vector<u32> directory;
    static constexpr int flankMin=40;
    vector<u32> flankOffset[2];
    vector<Seed> flanks[2];
    Index(const Reference& ref,int seedLen,int window,int threads,bool useFlanks=false):k(seedLen),w(window) {
        const int chunkSize=1<<19, n=int(ref.dna.size());
        int chunks=(n+chunkSize-1)/chunkSize;
        vector<vector<Seed>> parts(chunks);
        #pragma omp parallel for num_threads(threads) schedule(dynamic)
        for (int b=0;b<chunks;++b) {
            int lo=b*chunkSize, hi=std::min(n,lo+chunkSize);
            int from=std::max(0,lo-k-w), to=std::min(n,hi+k+w);
            auto& part=parts[b];
            part.reserve((hi-lo)*2/(w+1)+128);
            minimizers(ref.dna.data()+from,to-from,k,w,[&](u32 key,int p,int flag){
                p+=from;
                if (p>=lo && p<hi) part.push_back({key,u32(p*2+flag)});
            });
        }
        vector<size_t> offset(chunks+1);
        for (int i=0;i<chunks;++i) offset[i+1]=offset[i]+parts[i].size();
        table.resize(offset.back());
        #pragma omp parallel for num_threads(threads)
        for (int i=0;i<chunks;++i) {
            std::copy(parts[i].begin(),parts[i].end(),table.begin()+offset[i]);
            vector<Seed>().swap(parts[i]);
        }
        // A stable radix sort leaves coordinates in reference order within a key.
        vector<Seed> tmp(table.size());
        int nt=std::min(threads,std::max(1,int(table.size()/100000)));
        constexpr int bits=11, buckets=1<<bits;
        vector<std::array<u32,buckets>> offsets(nt);
        for (int bit=0;bit<32;bit+=bits) {
            #pragma omp parallel for num_threads(nt)
            for (int t=0;t<nt;++t) {
                offsets[t].fill(0);
                for (size_t j=table.size()*t/nt;j<table.size()*(t+1)/nt;++j)
                    ++offsets[t][(table[j].key>>bit)&(buckets-1)];
            }
            u32 sum=0;
            for (int j=0;j<buckets;++j) for(int t=0;t<nt;++t) {
                u32 count=offsets[t][j]; offsets[t][j]=sum; sum+=count;
            }
            #pragma omp parallel for num_threads(nt)
            for (int t=0;t<nt;++t) {
                auto& p=offsets[t];
                for(size_t j=table.size()*t/nt;j<table.size()*(t+1)/nt;++j) {
                    Seed s=table[j]; tmp[p[(s.key>>bit)&(buckets-1)]++]=s;
                }
            }
            table.swap(tmp);
        }
        vector<Seed>().swap(tmp);
        int prefix=12;
        while (prefix<24 && (1ULL<<prefix)*4<table.size()) ++prefix;
        shift=32-prefix;
        directory.resize((1<<prefix)+1);
        size_t j=0;
        for(size_t b=0;b+1<directory.size();++b) {
            directory[b]=u32(j);
            while(j<table.size() && (table[j].key>>shift)==b) ++j;
        }
        directory.back()=u32(j);
        if(useFlanks) buildFlanks(ref,threads);
    }
    void buildFlanks(const Reference& ref,int threads) {
        struct Group {u32 first,count; bool useful[2];};
        vector<Group> groups;
        for(auto& offsets:flankOffset) offsets.assign(table.size()/flankMin+1,~0u);
        for(size_t i=0;i<table.size();) {
            size_t j=i+1;
            while(j<table.size() && table[j].key==table[i].key) ++j;
            if(j-i>=flankMin) groups.push_back({u32(i),u32(j-i),{false,false}});
            i=j;
        }
        auto word=[&](u32 loc,int side) {
            int len;
            return flankWord(ref.dna.data(),int(loc>>1),int(ref.dna.size()),k,loc&1,side,len);
        };
        #pragma omp parallel for num_threads(threads) schedule(dynamic,16)
        for(int i=0;i<int(groups.size());++i) {
            auto& g=groups[i];
            for(int side=0;side<2;++side) {
                u32 first=word(table[g.first].loc,side);
                for(u32 j=1;j<g.count;++j) if(word(table[g.first+j].loc,side)!=first) {
                    g.useful[side]=true;break;
                }
            }
        }
        for(int side=0;side<2;++side) {
            u32 total=0;
            for(auto& g:groups) if(g.useful[side]) {
                flankOffset[side][g.first/flankMin]=total;
                total+=g.count;
            }
            flanks[side].resize(total);
        }
        #pragma omp parallel for num_threads(threads) schedule(dynamic,8)
        for(int i=0;i<int(groups.size());++i) {
            auto& g=groups[i];
            for(int side=0;side<2;++side) {
                if(!g.useful[side]) continue;
                Seed* out=flanks[side].data()+flankOffset[side][g.first/flankMin];
                for(u32 j=0;j<g.count;++j) {
                    u32 loc=table[g.first+j].loc; int length;
                    u32 key=flankWord(ref.dna.data(),int(loc>>1),int(ref.dna.size()),k,loc&1,side,length);
                    out[j]={key,loc};
                }
                std::sort(out,out+g.count,[](Seed a,Seed b){
                    return a.key!=b.key?a.key<b.key:a.loc<b.loc;
                });
            }
        }
    }
    Range refine(Range coarse,int side,u32 word,int length) const {
        if(length<3 || coarse.count<flankMin || flankOffset[side].empty()) return {nullptr,0};
        u32 off=flankOffset[side][(coarse.begin-table.data())/flankMin];
        if(off==~0u) return {nullptr,0};
        const Seed* base=flanks[side].data()+off;
        auto p=base,end=base+coarse.count;
        auto before=[](Seed a,u32 b){return a.key<b;};
        for(int wanted:{3,6,10,16}) {
            int take=std::min(wanted,length);
            u32 mask=~0u<<(32-2*take),first=word&mask,last=first|~mask;
            auto a=std::lower_bound(p,end,first,before);
            auto b=last==~0u?end:std::lower_bound(a,end,last+1,before);
            if(a==b) break;
            p=a;end=b;
            if(end-p<=12 || take==length) break;
        }
        return end-p<coarse.count?Range{p,int(end-p)}:Range{nullptr,0};
    }
    Range find(u32 key) const {
        if(table.empty()) return {nullptr,0};
        u32 bucket=key>>shift;
        const Seed *p=table.data()+directory[bucket], *end=table.data()+directory[bucket+1];
        if (end-p>20) p=std::lower_bound(p,end,key,[](Seed a,u32 b){return a.key<b;});
        else while(p!=end && p->key<key) ++p;
        const Seed* q=p;
        if (end-p>20) q=std::upper_bound(p,end,key,[](u32 b,Seed a){return b<a.key;});
        else while(q!=end && q->key==key) ++q;
        return {p,int(q-p)};
    }
};
struct QuerySeed { int q,flip; Range hits; };
inline void querySeeds(const Index& ix, const string& seq, vector<QuerySeed>& out) {
    out.clear();
    minimizers(seq.data(),int(seq.size()),ix.k,ix.w,[&](u32 key,int q,int flip){
        auto hits=ix.find(key);
        if (hits.count) out.push_back({q,flip,hits});
    });
}

inline void number(string& out,int n) {
    char buf[24];
    auto end=std::to_chars(buf,buf+sizeof(buf),n).ptr;
    out.append(buf,end);
}
template<class Fn>
inline void cigarRuns(const string& cigar,Fn fn) {
    int n=0;
    for(char c:cigar) {
        if(c>='0' && c<='9') n=10*n+c-'0';
        else {fn(c,n);n=0;}
    }
}

struct Cigar {
    vector<std::pair<char,int>> ops;
    void add(char op,int len) {
        if (len<=0) return;
        if (!ops.empty() && ops.back().first==op) ops.back().second+=len;
        else ops.emplace_back(op,len);
    }
    string str() const {
        string out;
        for (auto [op,len]:ops) { number(out,len); out+=op; }
        return out;
    }
};
struct Placement {
    int cid=-1, start=0, span=0, rev=0, mq=0;
    string cigar;
};
inline void samLine(string& out,const string& name,const Placement& p,
                    const Placement* mate,int mateNum,bool proper,const Reference& ref) {
    int flag=p.cid<0?4:(p.rev?16:0);
    if (mate) flag|=1|(mateNum==1?64:128)|(proper?2:0)|
                    (mate->cid<0?8:(mate->rev?32:0));
    size_t namelen=name.size();
    if (mate && namelen>2 && name[namelen-2]=='/') namelen-=2;
    out.append(name,0,namelen); out+='\t'; number(out,flag); out+='\t';
    out+=(p.cid>=0?ref.ctg[p.cid].name:"*"); out+='\t';
    number(out,p.cid<0?0:p.start-ref.ctg[p.cid].beg+1); out+='\t';
    number(out,p.mq); out+='\t'; out+=(p.cid<0?"*":p.cigar); out+='\t';
    out+=(!mate || mate->cid<0?"*":(p.cid==mate->cid?"=":ref.ctg[mate->cid].name));
    out+='\t';
    number(out,!mate || mate->cid<0?0:mate->start-ref.ctg[mate->cid].beg+1); out+='\t';
    int tlen=0;
    if (p.cid>=0 && mate && mate->cid==p.cid) {
        tlen=std::max(p.start+p.span,mate->start+mate->span)-std::min(p.start,mate->start);
        if (p.start>mate->start || (p.start==mate->start && mateNum==2)) tlen=-tlen;
    }
    number(out,tlen); out+="\t*\t*\n";
}
