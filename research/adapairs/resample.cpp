// Re-sample paired genes, including those with no reads in either arm.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <random>
#include <vector>
using namespace std;
int main(){
    cout<<setprecision(17);
    unsigned n,draws,seed;
    while(cin>>n>>draws>>seed){
        vector<double> a(n),b(n);
        for(size_t j=0;j<n;j++)cin>>a[j]>>b[j];
        mt19937 rng(seed);
        uint64_t limit=((1ull<<32)/n)*n;
        vector<double> ratios;
        long empty=0,infinite=0;
        for(unsigned i=0;i<draws;i++){
            double top=0,bottom=0;
            for(unsigned j=0;j<n;j++){
                uint64_t v;
                do v=rng();while(v>=limit);
                unsigned k=v%n;
                top+=a[k];
                bottom+=b[k];
            }
            if(!bottom && !top) {empty++;continue;}
            if(!bottom)infinite++;
            ratios.push_back(bottom?top/bottom:INFINITY);
        }
        sort(ratios.begin(),ratios.end());
        cout<<empty<<' '<<infinite;
        for(double p:{0.025,0.975}){
            if(ratios.empty())cout<<" nan";
            else cout<<' '<<ratios[(size_t)ceil(p*ratios.size())-1];
        }
        cout<<endl;
    }
}
