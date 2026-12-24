import sys, subprocess
X=10**6
spf=list(range(X+1))
for i in range(2,int(X**.5)+1):
    if spf[i]==i:
        for j in range(i*i,X+1,i):
            if spf[j]==j: spf[j]=i
def full(n,r):
    while n>1:
        p=spf[n]; e=0
        while n%p==0: n//=p; e+=1
        if e<r: return False
    return True
for r in (3,4,5):
    br=[n for n in range(1,X+1) if full(n,r)]
    out=subprocess.run(['./rv',str(r),str(X),'list'],capture_output=True,text=True).stdout.split()
    print(r, len(br), len(out), br==[int(x) for x in out])
# brute sumset at 1e5
Y=10**5
for r in (3,4,5):
    A=[0]+[n for n in range(1,Y+1) if full(n,r)]
    S=bytearray(Y+1); S[0]=1
    for _ in range(r):
        T=bytearray(Y+1)
        idx=[i for i in range(Y+1) if S[i]]
        for s in idx:
            for a in A:
                if s+a>Y: break
                T[s+a]=1
        S=T
    print('brute',r,[sum(S[1:10**k+1]) for k in range(1,6)])
