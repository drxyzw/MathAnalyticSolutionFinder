import re,sys
from fractions import Fraction as F
rows=[]
for line in open(sys.argv[1]):
    terms=re.findall(r'([+-]\d+)\*(z5|L5\(([^)]*)\))',line.split('):',1)[1])
    rows.append({(t[2] if t[2] else 'z5'):int(t[0]) for t in terms})
keys=sorted({k for r in rows for k in r},key=lambda k:(k!='z5',abs(F(k)) if k!='z5' else 0))
B=[[r.get(k,0) for k in keys] for r in rows]
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def lll(B,delta=F(99,100)):
    B=[list(b) for b in B]; n=len(B)
    def gs():
        Bs=[];mu=[[F(0)]*n for _ in range(n)]
        for i in range(n):
            v=[F(x) for x in B[i]]
            for j in range(i):
                mu[i][j]=F(dot(B[i],Bs[j]))/dot(Bs[j],Bs[j]); v=[a-mu[i][j]*b for a,b in zip(v,Bs[j])]
            Bs.append(v)
        return Bs,mu
    k=1; Bs,mu=gs()
    while k<n:
        for j in range(k-1,-1,-1):
            q=round(mu[k][j])
            if q: B[k]=[a-q*b for a,b in zip(B[k],B[j])]; Bs,mu=gs()
        if dot(Bs[k],Bs[k])>=(delta-mu[k][k-1]**2)*dot(Bs[k-1],Bs[k-1]): k+=1
        else: B[k],B[k-1]=B[k-1],B[k]; Bs,mu=gs(); k=max(k-1,1)
    return B
R=lll(B)
R.sort(key=lambda r:dot(r,r))
for r in R:
    s=' '.join(f"{c:+d}*{'z5' if k=='z5' else 'L5('+k+')'}" for c,k in zip(r,keys) if c)
    print(f"[{len([c for c in r if c])} terms] {s}")
