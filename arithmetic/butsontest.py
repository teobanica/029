import numpy as np
from fractions import Fraction
H=np.loadtxt('had163.txt')
reps=[l.split(' rep ')[1].split() for l in open('../macs/poirier-out/formclasses.txt')]
Q=2000
for c,r in enumerate(reps):
    b=np.exp(2j*np.pi*np.array([int(x) for x in r])/1e6)
    for it in range(3000):
        u=H@b; u=u/abs(u); b=H.T@u; b=b/abs(b)
    s=H@b; a=np.conj(s/abs(s)); B=a[:,None]*H*b[None,:]
    print(f"class {c}: residual {np.abs(abs(H@b)-4).max():.1e}, row sums equal {np.ptp(B.sum(1)):.1e}")
    t=(np.angle(B/B[0,0])/(2*np.pi))%1     # entries of B, up to global phase, in turns
    worst=[]; dens=set()
    for x in t.ravel():
        f=Fraction(float(x)).limit_denominator(Q); d=abs(float(x)-float(f))
        worst.append(d); dens.add(f.denominator if d<1e-9 else None)
    ok=sum(w<1e-9 for w in worst)
    print(f"   entries within 1e-9 of p/q, q<={Q}: {ok}/256; denominators seen: {sorted(x for x in dens if x)}; largest gap {max(worst):.2e}")
