import sys, numpy as np, itertools
sys.path.insert(0,'.')
import matrices as m
k=int(sys.argv[1]); H=np.real(m.from_hex(m.HAD16[k])); N=16
rng=np.random.default_rng(1)
def solve(b):
    for it in range(50000):
        s=H@b; u=s/np.abs(s); bn=H.T@u; bn=bn/np.abs(bn)
        if np.linalg.norm(bn-b)<1e-15: break
        b=bn
    return b
sols=[]
for t in range(600):
    b=solve(np.exp(2j*np.pi*rng.random(N)))
    if np.max(np.abs(np.abs(H@b)-4))<1e-11: sols.append(b/b[0])
keys={}
for b in sols: keys.setdefault(tuple(np.round(np.angle(b)/(2*np.pi)%1,7)),b)
print(f"had16.{k}: {len(sols)} converged, {len(keys)} distinct solutions with b_0=1")
# recognition: cos of phase ratios b_j/b_l, small-degree integer polynomials
vals=set()
for b in list(keys.values())[:5]:
    for j in range(N):
        for l in range(N):
            c=np.real(b[j]/b[l]); 
            if abs(abs(c)-1)>1e-9 and abs(c)>1e-9: vals.add(round(c,12))
vals=sorted(vals)[:40]
coef=np.array(list(itertools.product(range(-12,13),repeat=4)))   # c4*x^4+...: fix leading 1..12 below
found={}
for x in vals:
    pw=np.array([x**4,x**3,x**2,x,1.0])
    for lead in range(1,13):
        r=lead*pw[0]+coef@pw[1:]
        i=np.argmin(np.abs(r))
        if abs(r[i])<1e-9:
            found[x]=(lead,)+tuple(coef[i]); break
print(f"{len(found)}/{len(vals)} cosines satisfy an integer polynomial of degree<=4 (coeffs<=12)")
for x,p in list(found.items())[:8]: print("  ",x,p)
