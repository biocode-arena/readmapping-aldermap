#pragma once
#include "short.hpp"

// State records the two leading bases and the number of supporting observations.
// The table integrates over the unknown template base before scoring a new read.
struct EvidencePatch {
    int begin=0,end=0;
    vector<uint16_t> states;
};

struct BaseEvidence {
    vector<uint16_t> states;
    double variant=0.01, trainingError=0.02;
    static constexpr int qualities=9;
    vector<std::array<uint16_t,4*qualities>> losses;
    static uint16_t state(unsigned ref,unsigned alt,int depth,int support) {
        if(depth>15) support=int(15.*support/depth+.5);
        return uint16_t((ref&3)|((alt&3)<<2)|(std::clamp(depth,0,15)<<4)|(std::clamp(support,0,15)<<8));
    }
    void prepare(double variantRate,double errorRate,const std::array<double,qualities>& errors) {
        variant=variantRate;trainingError=errorRate;
        losses.resize(4096);
        for(int s=0;s<4096;++s) {
            int ref=s&3, alt=(s>>2)&3,depth=(s>>4)&15, support=std::min(depth,s>>8);
            double post[4],total=0;
            double alternate=variantRate/3.,match=1.-errorRate,other=errorRate/3.;
            for(int b=0;b<4;++b) {
                int agree=(b==ref?depth-support:0)+(b==alt?support:0);
                post[b]=(b==ref?1.-variantRate:alternate)*std::pow(match,agree)*std::pow(other,depth-agree);
                total+=post[b];
            }
            // A low prior for a mixed locus avoids overcommitting at conflicting pileups.
            if(ref!=alt) {
                double both=.04*alternate*std::pow(.5-errorRate/3.,depth);
                post[ref]+=.5*both; post[alt]+=.5*both;total+=both;
            }
            for(int b=0;b<4;++b) {
                double prob=.994*post[b]/total+.006*(b==ref?1.-variantRate:alternate);
                for(int z=0;z<qualities;++z) {
                    double e=errors[z];
                    double like=prob*(1-e)+(1-prob)*e/3.;
                    losses[s][b*qualities+z]=uint16_t(std::clamp(int(-256*std::log(like)+.5),0,65535));
                }
            }
        }
    }
    void score(ShortSearch& s,const Reference& donor,const EvidencePatch* patch=nullptr) const;
};
