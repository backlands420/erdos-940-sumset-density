# independent check: boolean-array shifts. r-full numbers by trial factoring of candidates m^r * k (different generator: sieve of exponents)
import numpy as np, sys
r=int(sys.argv[1]); X=int(sys.argv[2])
# r-full indicator via smallest-prime-factor sieve
spf=np.zeros(X+1,dtype=np.int32)
lim=int(X**0.5)+1
isfull=np.ones(X+1,dtype=bool); isfull[0]=True
# a number fails iff some prime p divides it exactly to power < r. Mark multiples of p not divisible by p^r but divisible by p.
import math
sieve=np.ones(X+1,dtype=bool); sieve[:2]=False
for i in range(2,int(X**0.5)+1):
    if sieve[i]: sieve[i*i::i]=False
primes=np.nonzero(sieve)[0]
for p in primes:
    p=int(p)
    m=np.zeros(0)
    # multiples of p with v_p in [1,r-1]: multiples of p minus multiples of p^r, then only those... v_p<r means divisible by p but not by p^r
    isfull[p::p]=False
    pr=p**r
    if pr<=X: 
        # numbers divisible by p^r: restore only if no other failure -> handle by second pass
        pass
# second pass exactly for candidates divisible by some p^r: simpler: enumerate r-full numbers directly by DFS-free formula check
full=[0,1]
cand=set()
def rec(n,i):
    for j in range(i,len(plist)):
        p=plist[j]; pe=p**r
        if n*pe>X: break
        m=n*pe
        while m<=X:
            full.append(m); rec(m,j+1); m*=p
plist=[int(p) for p in primes if int(p)**r<=X]
rec(1,0)
A=np.array(sorted(set(full)))
S1=np.zeros(X+1,dtype=bool); S1[A]=True
S=S1.copy()
for _ in range(r-1):
    T=np.zeros(X+1,dtype=bool)
    for a in A: T[a:]|=S[:X+1-a]
    S=T
S[0]=False
for k in range(1,20):
    if 10**k>X: break
    print(r,10**k,int(S[1:10**k+1].sum()))
