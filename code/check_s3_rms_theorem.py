"""S3 평균제곱(RMS) 정리의 수치 검증.
 증명 사슬(5e): delta_1(g)^2=(1/N)sum_h||u(g)u(h)-u(gh)||^2 (정확한 항등식),
   eta <= sqrt2*deltabar (deltabar = mean_g delta_1(g)), r<=eta/(1-eta), 
   ||pi(g)-u(g)|| <= delta_1(g) + x(phi(x)+gamma(x)), x=r^2.
 S3 인증서: delta_1(g) <= a_g*eps, deltabar <= b*eps  (a_g,b는 s3_rms_certificate.py)
사용: python3 check_s3_rms_theorem.py
"""
import numpy as np, itertools
from scipy.linalg import expm
from scipy.optimize import minimize
from check_theorem1_v2 import make_rep, herm, chain
REP={'':'', 'a':'a','b':'b','BA':'BA','bb':'bb','AB':'AB'}
WORD={(0,1,2):'',(0,2,1):'BA',(1,0,2):'a',(1,2,0):'b',(2,0,1):'bb',(2,1,0):'AB'}
AG=np.array([0,1.77951304,1.35400640,1.41421356,1.52752523,1.77951304]); BB=AG.mean(); AMAX=AG.max()
els=sorted(itertools.permutations(range(3)))
def second(eta):
    if eta>=0.5: return np.inf
    r=eta/(1-eta); x=r*r; phi=((1-x)**-0.5-1)/x; g=1/(1+np.sqrt(1-x)); return x*(phi+g)
def bound_gen(eps):   # 생성원 a,b 기준
    return max(AG[2],AG[3])*eps+second(np.sqrt(2)*BB*eps)
def bound_all(eps): return AMAX*eps+second(np.sqrt(2)*BB*eps)
def build_u(name,Ua,Ub):
    Ui={'a':Ua,'A':Ua.conj().T,'b':Ub,'B':Ub.conj().T}; d=Ua.shape[0]
    u=[]
    for g in range(6):
        w=WORD[els[g]]; m=np.eye(d,dtype=complex)
        for c in w: m=m@Ui[c]
        u.append(m)
    return u
def eps_of(Ua,Ub):
    d=Ua.shape[0]; I=np.eye(d); f=lambda A:np.linalg.norm(A,'fro')
    return max(f(Ua@Ua-I),f(Ub@Ub@Ub-I),f((Ua@Ub)@(Ua@Ub)-I))
if __name__=='__main__':
    print("a_max=%.4f  b=%.4f  a_a=%.4f a_b=%.4f"%(AMAX,BB,AG[2],AG[3]))
    print("eps    bound_gen/eps   bound_all/eps   (반지름: eta=sqrt2*b*eps<1/2 => eps<%.4f)"%(0.5/(np.sqrt(2)*BB)))
    for ep in [0.01,0.05,0.1,0.15,0.2,0.25]: print(f"{ep:5.2f}  {bound_gen(ep)/ep:8.4f}   {bound_all(ep)/ep:8.4f}")
    rng=np.random.default_rng(7); viol=0; worst={}
    for name in ['S3_std','S3_perm','S3_triv+sign','S3_triv+std']:
        M,inv,e,reps=make_rep(name); d=reps[0].shape[0]; ia=els.index((1,0,2)); ib=els.index((1,2,0))
        wr=0; wrall=0
        for trial in range(60):
            t=rng.uniform(0.01,0.4) if d<3 else rng.uniform(0.003,0.12)
            Ha=herm(rng.normal(size=d*d)*t,d); Hb=herm(rng.normal(size=d*d)*t,d)
            if trial%4==3: v=rng.normal(size=d)+1j*rng.normal(size=d); Ha=np.outer(v,v.conj())*t*2
            Ua=reps[ia]@expm(1j*Ha); Ub=reps[ib]@expm(1j*Hb)
            ep=eps_of(Ua,Ub)
            if ep>0.26 or ep<1e-6: continue
            u=build_u(name,Ua,Ub); c=chain(M,inv,e,u); N=6
            fro=lambda A:np.linalg.norm(A,'fro')
            d1=np.array([np.sqrt(np.mean([fro(u[g]@u[h]-u[M[g,h]])**2 for h in range(N)])) for g in range(N)])
            ok=np.all(d1<=AG*ep+1e-9) and d1.mean()<=BB*ep+1e-9
            ok=ok and abs(c['step1']-d1.max())<=d1.max()+1e-9 and c['eta']<=np.sqrt(2)*d1.mean()+1e-9
            eta=c['eta']; ok=ok and c['r']<=eta/(1-eta)+1e-9 and c['S']<=c['r']**2+1e-9
            dist=[fro(u[g]-c['pi'][g]) for g in range(N)]
            ok=ok and dist[ia]<=bound_gen(ep)+1e-9 and dist[ib]<=bound_gen(ep)+1e-9 and max(dist)<=bound_all(ep)+1e-9 and c['rep_err']<1e-8
            if not ok: viol+=1; print("VIOLATION",name,ep,c['eta'],dist)
            wr=max(wr,max(dist[ia],dist[ib])/ep); wrall=max(wrall,max(dist)/ep)
        worst[name]=(round(wr,3),round(wrall,3))
    print("violations:",viol); print("관측 최대 (생성원 dist/eps, 전체 g dist/eps):",worst)
    # 적대적 탐색 (S3 std, 생성원 dist/eps 최대화, eps<=0.1 / 0.2)
    M,inv,e,reps=make_rep('S3_std'); ia=els.index((1,0,2)); ib=els.index((1,2,0))
    def scaled(v,cap):
        lo,hi=0.0,5.0
        mk=lambda sc:(reps[ia]@expm(1j*herm(v[:4]*sc,2)),reps[ib]@expm(1j*herm(v[4:]*sc,2)))
        for _ in range(50):
            mid=(lo+hi)/2
            if eps_of(*mk(mid))>cap: hi=mid
            else: lo=mid
        return mk(lo)
    for cap in [0.05,0.2]:
        def neg(v):
            Ua,Ub=scaled(v,cap); ep=eps_of(Ua,Ub)
            c=chain(M,inv,e,build_u('S3_std',Ua,Ub))
            return -max(np.linalg.norm(Ua-c['pi'][ia],'fro'),np.linalg.norm(Ub-c['pi'][ib],'fro'))/ep
        best=0
        for k in range(20):
            res=minimize(neg,rng.normal(size=8),method='Nelder-Mead',options=dict(maxiter=800,xatol=1e-6,fatol=1e-8)); best=max(best,-res.fun)
        print(f"S3 std 적대적 탐색 (eps={cap}) 최대 생성원 dist/eps: {best:.4f}  (증명 {bound_gen(cap)/cap:.3f})")
