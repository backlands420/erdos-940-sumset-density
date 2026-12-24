// Erdős #940: count n in [1,X] that are sums of at most r r-full numbers (1 is r-full; "at most" = 0 allowed as a summand).
// r=3: S = A2 + A, A2 = {a+b}. r=4: S = A2 + A2. Segmented bitmap over targets; A2 as sorted unique list.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <algorithm>
#include <omp.h>
typedef uint64_t u64;
static void gen(int r,u64 X,u64 n,int pi,std::vector<u64>&out,const std::vector<u64>&P){ // n is r-full; extend by primes > P[pi-1]
  out.push_back(n);
  for(int i=pi;i<(int)P.size();i++){ u64 p=P[i]; u64 pe=1; bool ok=true; for(int k=0;k<r;k++){ if(pe>X/p){ok=false;break;} pe*=p; } if(!ok) break; if(n>X/pe) break;
    u64 m=n*pe; while(true){ gen(r,X,m,i+1,out,P); if(m>X/p) break; m*=p; } }
}
int main(int argc,char**argv){
  int r=atoi(argv[1]); u64 X=strtoull(argv[2],0,10); int ndec=argc>3?atoi(argv[3]):0;
  if(r<3||r>4){ fprintf(stderr,"s940 handles only r = 3 or 4 (S = A2 + A or A2 + A2); use bm940 for r >= 5\n"); return 1; }
  u64 pm=1; while((pm+1)*(pm+1)<=X) pm++; // primes up to X^(1/r) suffice; use sqrt bound simply
  u64 lim=1; while(true){ u64 t=1; bool ok=true; for(int k=0;k<r;k++){ if(t>X/(lim+1)){ok=false;break;} t*=(lim+1);} if(!ok) break; lim++; }
  std::vector<char> c(lim+2,0); std::vector<u64> P; for(u64 i=2;i<=lim;i++) if(!c[i]){ P.push_back(i); for(u64 j=i*i;j<=lim;j+=i) c[j]=1; }
  std::vector<u64> A; gen(r,X,1,0,A,P); A.push_back(0); std::sort(A.begin(),A.end());
  std::vector<u64> A2; A2.reserve(A.size()*A.size()/2);
  for(size_t i=0;i<A.size();i++) for(size_t j=i;j<A.size();j++){ u64 s=A[i]+A[j]; if(s>X) break; A2.push_back(s);} 
  std::sort(A2.begin(),A2.end()); A2.erase(std::unique(A2.begin(),A2.end()),A2.end());
  const std::vector<u64>& B = (r==3)? A : A2; // S = A2 + B
  fprintf(stderr,"r=%d X=%llu |A|=%zu (incl 0) |A2|=%zu\n",r,(unsigned long long)X,A.size(),A2.size());
  u64 L=1ULL<<27; u64 nseg=(X+1+L-1)/L; std::vector<u64> cnt(nseg,0);
  // decade checkpoints: count of S in [1, 10^k]
  std::vector<u64> marks; for(u64 t=10;t<=X;t*=10) marks.push_back(t);
  std::vector<std::vector<u64>> mc(nseg,std::vector<u64>(marks.size(),0));
  #pragma omp parallel
  { std::vector<uint64_t> bm(L/64);
    #pragma omp for schedule(dynamic,1)
    for(u64 s=0;s<nseg;s++){ u64 T=s*L, T1=std::min(X+1,T+L); std::fill(bm.begin(),bm.end(),0);
      for(u64 b: B){ if(b>=T1) break; u64 lo = T>b? T-b:0; u64 hi=T1-b; // A2 elements in [lo,hi)
        auto it=std::lower_bound(A2.begin(),A2.end(),lo);
        for(;it!=A2.end() && *it<hi; ++it){ u64 v=*it+b-T; bm[v>>6]|=1ULL<<(v&63);} }
      bm[0]&= (T==0)? ~1ULL : ~0ULL; // exclude n=0
      u64 tot=0; for(u64 w=0;w<(T1-T+63)/64;w++){ u64 x=bm[w]; if((w+1)*64>T1-T){ int k=(T1-T)-w*64; x&= (k==64)?~0ULL:((1ULL<<k)-1);} tot+=__builtin_popcountll(x);} cnt[s]=tot;
      for(size_t m=0;m<marks.size();m++){ u64 t=marks[m]; if(t>=T1-1+1 && t>=T){} if(t<T) { continue; } if(t>=T1){ mc[s][m]=tot; continue;} u64 part=0; u64 upto=t-T+1; for(u64 w=0;w<(upto+63)/64;w++){ u64 x=bm[w]; if((w+1)*64>upto){ int k=upto-w*64; x&=(k==64)?~0ULL:((1ULL<<k)-1);} part+=__builtin_popcountll(x);} mc[s][m]=part; }
    }
  }
  u64 T=0; for(auto v:cnt) T+=v;
  for(size_t m=0;m<marks.size();m++){ u64 c2=0; for(u64 s=0;s<nseg;s++){ u64 T0=s*L; if(T0>marks[m]) break; c2+=mc[s][m]; } printf("r=%d X=%llu count=%llu density=%.6f\n",r,(unsigned long long)marks[m],(unsigned long long)c2,(double)c2/marks[m]); }
  printf("r=%d X=%llu count=%llu density=%.6f\n",r,(unsigned long long)X,(unsigned long long)T,(double)T/X);
}
