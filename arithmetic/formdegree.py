# formdegree.py -- algebraic degree of bistochastic forms: refine a form to high precision, then find the minimal
# polynomial (LLL) of a random rational combination of the real and imaginary parts of all multipliers.
import numpy as np, random, time
from decimal import Decimal as D, getcontext
from lll import minpoly
from hpform import refine
def hp_entries(E, q, prec):
    """H_ij = zeta_q^E_ij as Decimal (re, im) lists, to precision prec."""
    getcontext().prec=prec+40
    import math
    # cos/sin of 2 pi k/q via Decimal Taylor series
    pi=D(0); 
    # Machin: pi = 16 atan(1/5) - 4 atan(1/239)
    def atan_inv(x):
        x=D(x); t=1/x; s=t; x2=x*x; k=1; sign=-1
        while True:
            t/=x2; term=t/(2*k+1)
            if term< D(10)**(-prec-30): break
            s+=sign*term; sign=-sign; k+=1
        return s
    pi=16*atan_inv(5)-4*atan_inv(239)
    def cs(k):
        x=2*pi*k/q; c=D(1); s=x; tc=D(1); ts=x; n=1
        while True:
            tc=-tc*x*x/((2*n-1)*(2*n)); ts=-ts*x*x/((2*n)*(2*n+1)); n+=1
            if abs(tc)<D(10)**(-prec-30) and abs(ts)<D(10)**(-prec-30): break
            c+=tc; s+=ts
        return c,s
    tab={k%q: cs(k%q) for k in set(int(e)%q for e in np.ravel(E))}
    Hre=[[tab[int(e)%q][0] for e in r] for r in E]; Him=[[tab[int(e)%q][1] for e in r] for r in E]
    return Hre,Him
def degree(E,q,b,maxdegs=(8,16,32,48),prec=1600,seed=1):
    N=len(E); Hre,Him=hp_entries(E,q,prec)
    X,Y,err=refine(Hre,Him,list(b/b[0]),prec=prec)
    getcontext().prec=prec+40
    # row multipliers a_i = N^(1/2) / (Hb)_i, i.e. row sums sqrt(N)... use a_i * conj((Hb)_i) real parts via (Hb)_i itself
    S=[(sum(Hre[i][j]*X[j]-Him[i][j]*Y[j] for j in range(N)), sum(Hre[i][j]*Y[j]+Him[i][j]*X[j] for j in range(N))) for i in range(N)]
    rnd=random.Random(seed)
    alpha=sum(rnd.randint(-5,5)*X[j]+rnd.randint(-5,5)*Y[j] for j in range(1,N))+sum(rnd.randint(-5,5)*s[0]+rnd.randint(-5,5)*s[1] for s in S)
    for md in maxdegs:
        p,r,h=minpoly(alpha,md)
        if len(p)<2: continue
        getcontext().prec=prec+40                      # verify at the full precision of alpha
        val=abs(sum(D(c)*alpha**k for k,c in enumerate(p)))
        scale=D(h)*max(D(1),abs(alpha))**md
        if val < scale*D(10)**(-(prec-60)): return len(p)-1, h, float(err)
    return None, None, float(err)
