import sys
r=int(sys.argv[1]); X=int(sys.argv[2])
from sympy import factorint
A=[0]+[n for n in range(1,X+1) if all(e>=r for e in factorint(n).values())]
S={0}
for _ in range(r):
    S={s+a for s in S for a in A if s+a<=X}
print(r,X,len(S)-1)
