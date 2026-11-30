# fam20.py -- order 20: collect forms with a rank-deficient Jacobian (families), and follow each family numerically.
import numpy as np, sys
from collections import Counter
sys.path.insert(0,'..')
import matrices as m
rng=np.random.default_rng(3); N=20
def ph(z): return z/abs(z)
def jac(H,b):
    s=H@b; return 2*np.real(np.conj(s)[:,None]*1j*H*b[None,:])
def newton(H,b,it=30):
    th=np.angle(b)
    for _ in range(it):
        bb=np.exp(1j*th); F=abs(H@bb)**2-N; J=jac(H,bb)
        th=th-np.linalg.lstsq(J,F,rcond=None)[0]
    return np.exp(1j*th)
for k in range(3):
    H=np.real(m.from_hex(m.HAD20[k])); fams=[]
    B=np.exp(2j*np.pi*rng.random((4000,N)))
    for it in range(5000):
        U=ph(B@H.T); B=ph(U@H)
    ok=np.abs(abs(B@H.T)-np.sqrt(N)).max(1)<1e-10; B=B[ok]
    for b in B:
        sv=np.linalg.svd(jac(H,b),compute_uv=False)
        if sv[-2]<1e-6*sv[0]: fams.append(b/b[0])
    print(f"had20.{k}: {len(B)} forms, {len(fams)} on families",flush=True)
    # follow the first family: tangent = null vector orthogonal to the global phase
    for f in fams[:2]:
        b=f.copy(); traj=[np.angle(b)]
        for step in range(400):
            J=jac(H,b); _,_,Vt=np.linalg.svd(J); V=Vt[-2:]           # 2-dim kernel
            g=np.ones(N)/np.sqrt(N); t=V[0]-(V[0]@g)*g if abs(V[0]@g)<0.99 else V[1]-(V[1]@g)*g
            t/=np.linalg.norm(t)
            if len(traj)>1 and t@(traj[-1]-traj[-2])<0: t=-t
            b=newton(H,b*np.exp(1j*0.02*t)); b=b/b[0]; traj.append(np.angle(b))
        T=np.array(traj); var=np.ptp(np.unwrap(T,axis=0),axis=0)
        print("   family: coordinates varying along it:",int((var>1e-6).sum()),"of",N,"; constant ones (phases/2pi):",
              np.round((T[0][var<=1e-6]/(2*np.pi))%1,6).tolist(),flush=True)
