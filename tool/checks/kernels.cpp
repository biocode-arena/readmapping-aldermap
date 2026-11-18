// Compare the word and SIMD kernels with scalar dynamic programming on slices
// of the caller's FASTA. Word-boundary lengths cover the three-word 150 bp path.
#include "../short.hpp"
#include "../extension.hpp"
#include <random>

static vector<int> distances(const string& query,const string& target,bool freeStart) {
    vector<int> column(query.size()+1),next(column.size()),out;
    std::iota(column.begin(),column.end(),0);
    for(size_t j=0;j<target.size();++j) {
        next[0]=freeStart?0:int(j+1);
        for(size_t i=1;i<column.size();++i)
            next[i]=std::min({column[i]+1,next[i-1]+1,column[i-1]+(query[i-1]!=target[j])});
        out.push_back(next.back());column.swap(next);
    }
    return out;
}
static int replay(const Cigar& c,const char* q,const char* r,int& qi,int& ri,const uint8_t* penalty=nullptr) {
    int cost=0;qi=ri=0;
    for(auto [op,n]:c.ops) {
        if(op=='M') {
            for(int i=0;i<n;++i) cost+=(q[qi+i]!=r[ri+i])*(penalty?penalty[qi+i]:1);
            qi+=n;ri+=n;
        } else {
            cost+=penalty?gapOpen+gapExt*(n-1):n;
            if(op=='I') qi+=n;
            else if(op=='D') ri+=n;
            else throw std::runtime_error("unexpected kernel operation");
        }
    }
    return cost;
}
int main(int argc,char** argv) {
    if(argc!=2) return 2;
    Reference ref(argv[1]);
    auto contig=std::max_element(ref.ctg.begin(),ref.ctg.end(),[](auto& a,auto& b){return a.end-a.beg<b.end-b.beg;});
    if(contig->end-contig->beg<500) return 2;
    std::mt19937 random(53219);
    WaveAligner wave;
    int checked=0;
    for(int n:{1,17,63,64,65,99,100,127,128,129,150,191,192,193,255,256}) {
        for(int rep=0;rep<24;++rep) {
            int r=contig->beg+50+int(random()%unsigned(contig->end-contig->beg-400));
            string target=ref.dna.substr(r-15,n+40),query=ref.dna.substr(r,n);
            for(int k=0;k<std::max(1,n/11);++k) query[random()%n]="ACGT"[random()%4];
            if(n>17) {
                query.erase(1+random()%(n-6),3);
                query.insert(1+random()%(n-6),"GAT");
            }
            vector<int> bits;
            if(n<=64) windowDistances<1>(query,target.data(),int(target.size()),bits);
            else if(n<=128) windowDistances<2>(query,target.data(),int(target.size()),bits);
            else if(n<=192) windowDistances<3>(query,target.data(),int(target.size()),bits);
            else windowDistances<4>(query,target.data(),int(target.size()),bits);
            if(bits!=distances(query,target,true)) throw std::runtime_error("bit-vector distance disagrees with scalar DP");
            Read record{"q",query,string(n,'I')}; OrientedRead oriented;oriented.assign(record);
            for(int flip:{0,1}) {
                int at=r;Cigar c;
                int score=affineStrip<true>(oriented,flip,ref,at,16,&c);
                int vectorized=stripScore(oriented.seq[flip].data(),ref.dna.data()+r,oriented.penalty[flip].data(),n);
                int qi,ri;
                int actual=replay(c,oriented.seq[flip].data(),ref.dna.data()+at,qi,ri,oriented.penalty[flip].data());
                if(actual!=score || std::min(255,score)!=std::min(255,vectorized) || qi!=n)
                    throw std::runtime_error("affine traceback or score disagrees");
            }
            int m=n+int(random()%11)-5;m=std::max(m,1);
            string t=ref.dna.substr(r,m);
            auto scalar=distances(query,t,false);
            for(bool freeEnd:{false,true}) {
                Cigar c;int used=0;
                int score=wave.align(query.data(),n,t.data(),m,freeEnd,std::max(n,m),c,used);
                int want=freeEnd?std::min(n,*std::min_element(scalar.begin(),scalar.end())):scalar.back();
                int qi,ri;int actual=replay(c,query.data(),t.data(),qi,ri);
                if(score!=want || actual!=score || qi!=n || ri!=used || (!freeEnd && ri!=m))
                    throw std::runtime_error("edit frontier or traceback disagrees");
            }
            ++checked;
        }
    }
    std::cout<<checked<<" cases passed\n";
}
