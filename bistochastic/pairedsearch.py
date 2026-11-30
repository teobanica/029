import sys, numpy as np, itertools, time
sys.path.insert(0,'..'); sys.path.insert(0,'.')
import matrices as m
k=int(sys.argv[1]); n=int(sys.argv[2])
H=np.real(m.from_hex(m.HAD16[k])).astype(int)
R1=np.nonzero(H[:,0]+H[:,1])[0]; R2=np.nonzero(H[:,0]-H[:,1])[0]
A=H[np.ix_(R1,range(0,16,2))].astype(float); B=H[np.ix_(R2,range(0,16,2))].astype(float)
roots=np.exp(2j*np.pi*np.arange(n)/n)
L=np.array(list(itertools.product(range(n),repeat=3))); Lv=np.hstack([np.ones((len(L),1)),roots[L]])   # y0..y3, y0=1
R=np.array(list(itertools.product(range(n),repeat=4))); Rv=roots[R]                                  # y4..y7
SA=Lv@A[:,:4].T; SR=Rv@A[:,4:].T
t0=time.time(); Yg=[]
for i in range(len(SA)):
    s0=SA[i,0]+SR[:,0]; J=np.nonzero(np.abs(np.abs(s0)**2-8)<1e-9)[0]
    for r in range(1,8):
        if len(J)==0: break
        J=J[np.abs(np.abs(SA[i,r]+SR[J,r])**2-8)<1e-9]
    for j in J: Yg.append(np.r_[Lv[i],Rv[j]])
Yg=np.array(Yg); print(f"had16.{k}, mu_{n}: {len(Yg)} y with Ay flat ({time.time()-t0:.0f}s)",flush=True)
sols=0
for eps in itertools.product([1,-1],repeat=8):
    E=np.array(eps); ok=np.all(np.abs(np.abs((Yg*E)@B.T)**2-8)<1e-9,axis=1); sols+=ok.sum()
print(f"  paired bistochastic forms: {sols}",flush=True)
