# lll.py -- minimal polynomials of real algebraic numbers via LLL (Cohen, Alg. 2.6.3, incremental Gram-Schmidt in Decimal).
from decimal import Decimal as D, getcontext
def lll(B, delta=D('0.99')):
    n=len(B); b=[list(r) for r in B]
    Bn=[D(0)]*n; mu=[[D(0)]*n for _ in range(n)]
    bs=[]
    for i in range(n):
        v=[D(x) for x in b[i]]
        for j in range(i):
            mu[i][j]=sum(D(x)*y for x,y in zip(b[i],bs[j]))/Bn[j]
            v=[a-mu[i][j]*c for a,c in zip(v,bs[j])]
        bs.append(v); Bn[i]=sum(x*x for x in v)
    def red(k,l):
        if abs(mu[k][l])>D('0.5'):
            q=int(mu[k][l].to_integral_value())
            b[k]=[x-q*y for x,y in zip(b[k],b[l])]
            mu[k][l]-=q
            for i in range(l): mu[k][i]-=q*mu[l][i]
    k=1
    while k<n:
        red(k,k-1)
        if Bn[k] < (delta-mu[k][k-1]**2)*Bn[k-1]:
            b[k],b[k-1]=b[k-1],b[k]
            for j in range(k-1): mu[k][j],mu[k-1][j]=mu[k-1][j],mu[k][j]
            m=mu[k][k-1]; Bnew=Bn[k]+m*m*Bn[k-1]
            mu[k][k-1]=m*Bn[k-1]/Bnew; Bn[k]=Bn[k-1]*Bn[k]/Bnew; Bn[k-1]=Bnew
            for i in range(k+1,n):
                t=mu[i][k]; mu[i][k]=mu[i][k-1]-m*t; mu[i][k-1]=t+mu[k][k-1]*mu[i][k]
            k=max(1,k-1)
        else:
            for l in range(k-2,-1,-1): red(k,l)
            k+=1
    return b
def minpoly(alpha, maxdeg, digits=None):
    """Smallest-height integer polynomial of degree <= maxdeg vanishing at alpha (to the working precision)."""
    if digits is None: digits=25*(maxdeg+1)
    getcontext().prec=digits+60
    C=D(10)**digits
    pw=[D(1)]
    for k in range(maxdeg): pw.append(pw[-1]*alpha)
    B=[[1 if r==c else 0 for c in range(maxdeg+1)]+[int((C*pw[r]).to_integral_value())] for r in range(maxdeg+1)]
    R=lll(B)
    p=list(R[0][:-1])
    while p and p[-1]==0: p.pop()
    val=sum(D(c)*w for c,w in zip(p,pw)); h=max(abs(c) for c in p)
    return p, abs(val), h
