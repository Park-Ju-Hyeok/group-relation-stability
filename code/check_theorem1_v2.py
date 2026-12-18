"""Theorem 1'' (정리 1의 2차 오차 구조) 단계별 수치 검증.
증명 사슬: π-u = J* rho (J-QT) + J*(rho T - T u) + (J*T - I) u   [R rho-불변성으로 J*rho R T = 0]
  ||π(g)-u(g)||_F <= delta + r^2 [phi(r^2) + g(r^2)],  r = eta/(1-eta), eta <= sqrt2*delta
사용: python3 check_theorem1_v2.py
"""
import numpy as np, itertools
from scipy.linalg import expm, fractional_matrix_power
from scipy.optimize import minimize

def perm_group(n):
    els = list(itertools.permutations(range(n))); idx = {p:i for i,p in enumerate(els)}
    N = len(els); M = np.zeros((N,N),int)
    for i,p in enumerate(els):
        for j,q in enumerate(els): M[i,j] = idx[tuple(p[q[k]] for k in range(n))]
    inv = np.zeros(N,int)
    for i in range(N): inv[i] = int(np.where(M[i]==idx[tuple(range(n))])[0][0])
    return els, M, inv, idx[tuple(range(n))]

def permmat(p):
    n=len(p); P=np.zeros((n,n)); 
    for i,x in enumerate(p): P[x,i]=1
    return P
def parity(p):
    s=1; p=list(p)
    for i in range(len(p)):
        while p[i]!=i:
            j=p[i]; p[i],p[j]=p[j],p[i]; s=-s
    return s
def std_basis(n):
    A=np.eye(n)-np.ones((n,n))/n; U,_,_=np.linalg.svd(A); return U[:,:n-1]

def make_rep(name):
    if name.startswith('C5'):
        N=5; M=np.array([[(i+j)%5 for j in range(5)] for i in range(5)]); inv=np.array([(-i)%5 for i in range(5)]); e=0
        k=int(name[2:] or 1) if len(name)>2 else 1
        return M,inv,e,[np.array([[np.exp(2j*np.pi*k*g/5)]]) for g in range(5)]
    n={'S3':3,'S4':4}[name.split('_')[0]]; kind=name.split('_')[1]
    els,M,inv,e=perm_group(n); B=std_basis(n)
    if kind=='std': reps=[B.T@permmat(p)@B for p in els]
    elif kind=='perm': reps=[permmat(p) for p in els]
    elif kind=='triv+sign': reps=[np.diag([1.0,parity(p)]) for p in els]
    elif kind=='triv+std': reps=[np.block([[np.eye(1),np.zeros((1,n-1))],[np.zeros((n-1,1)),B.T@permmat(p)@B]]) for p in els]
    return M,inv,e,[r.astype(complex) for r in reps]

def herm(v,d):
    H=np.zeros((d,d),complex); k=0
    for i in range(d):
        H[i,i]=v[k]; k+=1
        for j in range(i+1,d):
            H[i,j]=v[k]+1j*v[k+1]; H[j,i]=np.conj(H[i,j]); k+=2
    return H

def chain(M,inv,e,u):
    N=len(u); d=u[0].shape[0]; fro=lambda A: np.linalg.norm(A,'fro')
    delta=max(fro(u[g]@u[h]-u[M[g,h]]) for g in range(N) for h in range(N))
    T=np.vstack([u[y].conj().T/np.sqrt(N) for y in range(N)])
    def rho(g):
        R=np.zeros((N*d,N*d))
        for y in range(N):
            yp=M[g,y]; R[yp*d:(yp+1)*d, y*d:(y+1)*d]=np.eye(d)
        return R
    rh=[rho(g) for g in range(N)]
    P0=T@T.conj().T
    P=sum(rh[g]@P0@rh[g].T for g in range(N))/N
    eta=fro(P-P0)
    w,V=np.linalg.eigh(P); Vt=V[:,-d:]; Q=Vt@Vt.conj().T; R=np.eye(N*d)-Q
    RT=R@T; r=fro(RT); S=T.conj().T@RT
    A=T.conj().T@Q@T; Ah=np.real_if_close(fractional_matrix_power(A,-0.5))
    J=Q@T@Ah
    pi=[J.conj().T@rh[g]@J for g in range(N)]
    rep_err=max(fro(pi[g]@pi[h]-pi[M[g,h]]) for g in range(N) for h in range(N))
    step1=max(fro(rh[g]@T-T@u[g]) for g in range(N))
    final=max(fro(u[g]-pi[g]) for g in range(N))
    return dict(delta=delta,step1=step1,eta=eta,r=r,S=fro(S),JQT=fro(J-Q@T),final=final,rep_err=rep_err,lam=w[-d-1:],pi=pi)

def bound(delta):
    eta=np.sqrt(2)*delta
    if eta>=0.5: return np.inf
    r=eta/(1-eta); x=r*r
    if x>=1: return np.inf
    phi=((1-x)**-0.5-1)/x; g=1/(1+np.sqrt(1-x))
    return delta+x*(phi+g)

if __name__=='__main__':
    rng=np.random.default_rng(1)
    print("delta  C_new(delta)=bound/delta   (old: 5+8*phi(4d^2)*d)")
    for dl in [0.01,0.05,0.1,0.15,0.2,0.25,0.3,0.34]:
        x=4*dl*dl; phi_old=((1-x)**-0.5-1)/x if x<1 else np.inf
        print(f"{dl:5.2f}  {bound(dl)/dl:8.4f}   {5+8*phi_old*dl:8.4f}")
    print()
    viol=0; worst={}
    for name in ['C5','S3_std','S3_perm','S3_triv+sign','S3_triv+std','S4_std','S4_perm']:
        M,inv,e,reps=make_rep(name); N=len(reps); d=reps[0].shape[0]; npar=d*d
        wr=0
        for trial in range(40):
            t=rng.uniform(0.01,0.5) if N<=6 else rng.uniform(0.003,0.08)
            Hs=[herm(rng.normal(size=npar)*t,d) if g!=e else np.zeros((d,d)) for g in range(N)]
            # 일부 시행은 랭크-1 섭동
            if trial%4==3: Hs=[(np.outer(v,v.conj())*t*3 if g!=e else np.zeros((d,d))) for g,v in enumerate(rng.normal(size=(N,d))+1j*rng.normal(size=(N,d)))]
            u=[reps[g]@expm(1j*Hs[g]) for g in range(N)]
            c=chain(M,inv,e,u); dl=c['delta']
            if dl>0.34 or dl<1e-6: continue
            eta=c['eta']; r=c['r']
            ok=(c['step1']<=dl+1e-9 and eta<=np.sqrt(2)*dl+1e-9 and r<=eta/(1-eta)+1e-9 and c['S']<=r*r+1e-9
                and c['final']<=bound(dl)+1e-9 and c['rep_err']<1e-8)
            if not ok: viol+=1; print("VIOLATION",name,c)
            wr=max(wr,c['final']/dl)
        worst[name]=wr
    print("violations:",viol); print("관측 최대 final/delta (랜덤):",{k:round(v,3) for k,v in worst.items()})
    # 적대적 탐색: S3_std에서 final/delta 최대화
    M,inv,e,reps=make_rep('S3_std'); N=6; d=2
    def neg(v):
        nz=[x for x in range(N) if x!=e]; Hd={g:herm(v[4*i:4*i+4],d) for i,g in enumerate(nz)}; Hd[e]=np.zeros((d,d))
        u=[reps[g]@expm(1j*Hd[g]) for g in range(N)]
        c=chain(M,inv,e,u)
        if c['delta']>0.25 or c['delta']<1e-5: return 0
        return -c['final']/c['delta']
    best=0
    for k in range(25):
        v0=rng.normal(size=20)*rng.uniform(0.02,0.3)
        res=minimize(neg,v0,method='Nelder-Mead',options=dict(maxiter=1500,xatol=1e-6,fatol=1e-8))
        best=max(best,-res.fun)
    print("S3_std 적대적 탐색 최대 final/delta (delta<=0.25):",round(best,4))
