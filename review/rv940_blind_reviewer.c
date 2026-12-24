// Independent reviewer program. r-full numbers via unique decomposition n = a^r * prod_{j=1}^{r-1} b_j^{r+j},
// b_j squarefree, pairwise coprime. Sumset: r=3 segmented triple enumeration; otherwise word shift-OR rounds.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <omp.h>
typedef uint64_t u64; typedef unsigned __int128 u128;
static int R; static u64 X; static u64 *A; static size_t nA, capA;
static char *sqf; static u64 sqlim;
static u64 gcd(u64 a,u64 b){while(b){u64 t=a%b;a=b;b=t;}return a;}
static u64 ipow_le(u64 b,int e,u64 lim,int*ovf){u128 v=1;for(int i=0;i<e;i++){v*=b;if(v>lim){*ovf=1;return 0;}}*ovf=0;return (u64)v;}
static u64 iroot(u64 y,int k){ // floor(y^(1/k))
  u64 lo=0,hi=1; int o; while(1){ipow_le(hi,k,y,&o); if(o) break; lo=hi; hi*=2;}
  while(hi-lo>1){u64 m=(lo+hi)/2; ipow_le(m,k,y,&o); if(o) hi=m; else lo=m;} return lo; }
static void push(u64 v){ if(nA==capA){capA=capA?2*capA:1024;A=realloc(A,capA*8);} A[nA++]=v; }
static u64 bs[16]; static int storeflag; static u64 cnt;
static void rec(int j,u64 P){ // choose b_j
  if(j==R){ u64 amax=iroot(X/P,R); if(storeflag){ for(u64 a=1;a<=amax;a++){int o; u64 ar=ipow_le(a,R,X,&o); push(ar*P);} } cnt+=amax; return; }
  for(u64 b=1;;b++){ int o; u64 be=ipow_le(b,R+j,X/P,&o); if(o) break; if(b>1){ if(b>sqlim||!sqf[b]) continue; int ok=1; for(int i=1;i<j;i++) if(gcd(b,bs[i])!=1){ok=0;break;} if(!ok) continue; }
    bs[j]=b; rec(j+1,P*be); }
}
static int cmp(const void*a,const void*b){u64 x=*(u64*)a,y=*(u64*)b;return x<y?-1:x>y;}
int main(int argc,char**argv){
  R=atoi(argv[1]); X=strtoull(argv[2],0,10); const char*mode=argc>3?argv[3]:"sum";
  sqlim=iroot(X,R+1)+2; sqf=malloc(sqlim+1); memset(sqf,1,sqlim+1);
  for(u64 p=2;p*p<=sqlim;p++) for(u64 q=p*p;q<=sqlim;q+=p*p) sqf[q]=0;
  storeflag = strcmp(mode,"count")!=0; rec(1,1);
  if(!storeflag){ printf("r=%d X=%llu r-full count incl 1 = %llu\n",R,(unsigned long long)X,(unsigned long long)cnt); return 0; }
  qsort(A,nA,8,cmp); for(size_t i=1;i<nA;i++) if(A[i]==A[i-1]){fprintf(stderr,"DUP %llu\n",(unsigned long long)A[i]);return 1;}
  fprintf(stderr,"r=%d X=%llu #r-full incl 1 = %zu (max %llu)\n",R,(unsigned long long)X,nA,(unsigned long long)A[nA-1]);
  if(!strcmp(mode,"list")){ for(size_t i=0;i<nA;i++) printf("%llu\n",(unsigned long long)A[i]); return 0; }
  // A0 = {0} U A
  u64 *B=malloc((nA+1)*8); B[0]=0; memcpy(B+1,A,nA*8); size_t nB=nA+1;
  int ndec=0; u64 dec[20]; for(u64 t=10;t<=X;t*=10) dec[ndec++]=t;
  u64 L=1ULL<<23; u64 nseg=X/L+1; u64 *segcnt=calloc(nseg*20,8);
  if(R==3 && strcmp(mode,"shift")){
    #pragma omp parallel
    { u64 *bm=malloc(L/8);
      #pragma omp for schedule(dynamic,1)
      for(u64 s=0;s<nseg;s++){ u64 T=s*L, E=T+L; if(E>X+1) E=X+1; memset(bm,0,L/8);
        // triples a<=b<=c from B with T <= a+b+c < E
        for(size_t k=0;k<nB;k++){ u64 c=B[k]; if(c>=E) break; if(3*c<T) continue;
          // b in [ceil((T-c)/2) .. min(c,E-1-c)]
          u64 bmax = (E-1-c<c)?E-1-c:c; u64 bmin = (T>c)? (T-c+1)/2 : 0;
          // find largest j with B[j]<=bmax
          size_t lo=0,hi=k+1; while(hi-lo>1){size_t m=(lo+hi)/2; if(B[m]<=bmax) lo=m; else hi=m;} // B[0]=0<=bmax
          size_t i0=0;
          for(long j=(long)lo;j>=0;j--){ u64 b=B[j]; if(b<bmin) break; u64 amin=(T>b+c)?T-b-c:0; u64 amax=E-1-b-c; if(amax>b) amax=b;
            while(i0<nB && B[i0]<amin) i0++;
            for(size_t i=i0;i<nB && B[i]<=amax;i++){ u64 v=B[i]+b+c-T; bm[v>>6]|=1ULL<<(v&63);} } }
        if(T==0) bm[0]&=~1ULL;
        for(int d=0;d<=ndec;d++){ u64 up = d<ndec? dec[d] : X; u64 cnt2=0; if(up<T) continue; u64 m=up-T+1; if(m>E-T) m=E-T;
          for(u64 w=0;w<m/64;w++) cnt2+=__builtin_popcountll(bm[w]); if(m%64) cnt2+=__builtin_popcountll(bm[m/64]&((1ULL<<(m%64))-1));
          segcnt[s*20+d]=cnt2; }
      } free(bm); }
  } else {
    u64 W=(X+64)/64+1; u64 *S=calloc(W,8),*T2=malloc(W*8);
    for(size_t i=0;i<nB;i++) S[B[i]>>6]|=1ULL<<(B[i]&63);
    for(int round=1;round<R;round++){ memset(T2,0,W*8);
      u64 BL=1<<14; // words per block
      #pragma omp parallel for schedule(dynamic,1)
      for(u64 w0=0;w0<W;w0+=BL){ u64 w1=w0+BL; if(w1>W) w1=W;
        for(size_t i=0;i<nB;i++){ u64 a=B[i]; u64 q=a>>6; unsigned sh=a&63; if(q>=w1) break;
          u64 st= w0>q? w0: q;
          if(sh==0){ for(u64 w=st;w<w1;w++) T2[w]|=S[w-q]; }
          else { for(u64 w=st;w<w1;w++){ u64 src=w-q; u64 v=S[src]<<sh; if(src) v|=S[src-1]>>(64-sh); T2[w]|=v; } } } }
      u64*t=S;S=T2;T2=t; }
    S[0]&=~1ULL;
    // count prefix [1,up]
    for(int d=0;d<=ndec;d++){ u64 up=d<ndec?dec[d]:X; u64 m=up+1, c2=0; for(u64 w=0;w<m/64;w++) c2+=__builtin_popcountll(S[w]); if(m%64) c2+=__builtin_popcountll(S[m/64]&((1ULL<<(m%64))-1)); segcnt[d]=c2; }
    nseg=1;
  }
  for(int d=0;d<=ndec;d++){ u64 up=d<ndec?dec[d]:X; if(d==ndec && ndec && dec[ndec-1]==X) break; u64 tot=0; for(u64 s=0;s<nseg;s++) tot+=segcnt[s*20+d];
    printf("r=%d X=%llu S=%llu\n",R,(unsigned long long)up,(unsigned long long)tot); }
  return 0;
}
