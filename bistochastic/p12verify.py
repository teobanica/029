import sys, numpy as np, ast
sys.path.insert(0,'.')
import matrices as m
r=6; H=np.real(m.paley1(11)); N=12; w=np.exp(2j*np.pi/r)
line=open('p12_mu6.log').readline()
import re; nums=[int(x) for x in re.findall(r'np.int64\((\d+)\)',line.split(' ratio')[0])]
a=[0]+nums[:5]; b=nums[5:11]
e2=np.array(a+b); D2=w**e2
S=H@D2; e1=np.round(-np.angle(S/S[0])/(2*np.pi)*r).astype(int)%r
L=np.diag(w**e1)@H@np.diag(D2)
lam=L.sum(1)[0]
print("column exponents:",e2.tolist()); print("row exponents:",e1.tolist())
print("row sums all equal:",np.allclose(L.sum(1),lam)," column sums all equal:",np.allclose(L.sum(0),lam)," lambda=",np.round(lam,6)," |lambda|^2=",round(abs(lam)**2,6))
print("Hadamard:",np.allclose(L@L.conj().T,N*np.eye(N)))
E=np.round(np.angle(L)/(2*np.pi)*r).astype(int)%r
assert np.allclose(L,w**E)
print("log form (entries w^k, w=e^{2pi i/6}):"); print(E)
np.savetxt('p12_bistochastic_mu6.txt',E,fmt='%d')
