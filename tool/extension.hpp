#pragma once
#include "common.hpp"

inline int samePrefix(const char* a,const char* b,int limit) {
    int i=0;
    while(i+8<=limit) {
        u64 x,y; memcpy(&x,a+i,8); memcpy(&y,b+i,8);
        if(x!=y) {
#if __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
            return i+__builtin_ctzll(x^y)/8;
#else
            break;
#endif
        }
        i+=8;
    }
    while(i<limit && a[i]==b[i]) ++i;
    return i;
}

struct WaveAligner {
    vector<int> far;
    vector<char> previous;
    Cigar backwards;
    // Extend from a fixed start. An optional free reference end fits a query tail.
    // Row e stores the furthest query coordinate reachable at e edits on each diagonal.
    int align(const char* q,int n,const char* r,int m,bool freeEnd,int budget,
              Cigar& cigar,int& consumed) {
        int prefix=samePrefix(q,r,std::min(n,m));
        int suffix=0;
        if(!freeEnd) {
            while(suffix<std::min(n,m)-prefix && q[n-1-suffix]==r[m-1-suffix]) ++suffix;
        }
        int a=n-prefix-suffix,b=m-prefix-suffix;
        auto finish=[&](char op,int amount,int distance,int used) {
            cigar.add('M',prefix); cigar.add(op,amount); cigar.add('M',suffix);
            consumed=prefix+used+suffix; return distance;
        };
        if(!a) return finish('D',freeEnd?0:b,freeEnd?0:b,freeEnd?0:b);
        if(!b) return finish('I',a,a,0);
        if(!freeEnd && a==b && a<=2) {
            int errors=0;
            for(int i=0;i<a;++i) errors+=q[prefix+i]!=r[prefix+i];
            return finish('M',a,errors,b);
        }
        q+=prefix; r+=prefix;
        int maxEdits=std::min(std::max(a,b),budget);
        if(!freeEnd && std::abs(a-b)>maxEdits) return -1;
        size_t cells=size_t(maxEdits+1)*(maxEdits+1);
        if(far.size()<cells) { far.resize(cells); previous.resize(cells); }
        far[0]=0;
        int found=-1,diag=0;
        for(int e=1;e<=maxEdits && found<0;++e) {
            int row=e*e+e, prev=(e-1)*e;
            for(int d=-e;d<=e;++d) {
                int x=-1; char op=0;
                if(std::abs(d)<e) {
                    int p=far[prev+d];
                    if(p>=0 && p<a && p-d<b) {x=p+1;op='M';}
                }
                if(d>-e+1) {
                    int p=far[prev+d-1];
                    if(p>=0 && p<a && p+1>x) {x=p+1;op='I';}
                }
                if(d<e-1) {
                    int p=far[prev+d+1];
                    if(p>=0 && p-(d+1)<b && p>x) {x=p;op='D';}
                }
                if(x<0) {far[row+d]=-1;continue;}
                int y=x-d;
                x+=samePrefix(q+x,r+y,std::min(a-x,b-y));
                far[row+d]=x; previous[row+d]=op;
                if(x==a && (freeEnd || x-d==b) && (found<0 || std::abs(d)<std::abs(diag))) {
                    found=e; diag=d;
                }
            }
        }
        if(found<0) return -1;
        consumed=prefix+a-diag+suffix;
        backwards.ops.clear();
        for(int e=found;e>=1;--e) {
            int cell=e*e+e+diag;
            char op=previous[cell];
            int prior=diag+(op=='D')-(op=='I');
            int x=far[(e-1)*e+prior];
            backwards.add('M',far[cell]-x-int(op!='D'));
            backwards.add(op,1);
            diag=prior;
        }
        cigar.add('M',prefix);
        for(auto it=backwards.ops.rbegin();it!=backwards.ops.rend();++it) cigar.add(it->first,it->second);
        cigar.add('M',suffix);
        return found;
    }
};
