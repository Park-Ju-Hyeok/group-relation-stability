"""Theorem 1⁗ (5g): 갭(α,β)과 1차 평균(λ_g)을 쓰는 새 bound + 인증서 재탐색.
 인증서 수치: c(g,h)=켤레 개수.  a_g=sqrt(mean_h c^2), lam_g=mean_h c, b=mean_g a_g, A2=mean_g a_g^2.
 alpha<=A2 eps^2, beta<=b eps, r=sqrt(beta^2+alpha^2)/(1-alpha), x=r^2 (alpha<1/2, x<1 필요)
 ||u(g)-pi(g)|| <= (1-x)^(-1/2) lam_g eps + x[phi(x)+gamma(x)+2(1-x)^(-1/2)]
사용: python3 rms_cert_v2.py S3|C2xC2|D4"""
import sys, itertools, numpy as np
from rms_cert_general import Cert, words, red, inv
def second_v2(x):
    if x>=1: return np.inf
    phi=((1-x)**-0.5-1)/x if x>0 else 0.5; g=1/(1+np.sqrt(1-x)); return x*(phi+g+2*(1-x)**-0.5)
def bound_v2(eps,lam_g,b,A2):
    alpha=A2*eps**2
    if alpha>=0.5: return np.inf
    r=np.sqrt((b*eps)**2+alpha**2)/(1-alpha); x=r*r
    if x>=1: return np.inf
    return (1-x)**-0.5*lam_g*eps+second_v2(x)
def stats_v2(C,tab):
    a=np.sqrt((tab**2).mean(axis=1)); lam=tab.mean(axis=1); ia=C.els.index(C.pa); ib=C.els.index(C.pb)
    return dict(a=a,lam=lam,b=a.mean(),A2=(a**2).mean(),lam_gen=max(lam[ia],lam[ib]),lam_max=lam.max(),a_gen=max(a[ia],a[ib]))
def radius(lam_g,b,A2):
    lo,hi=0.0,2.0
    for _ in range(60):
        mid=(lo+hi)/2
        if np.isfinite(bound_v2(mid,lam_g,b,A2)): lo=mid
        else: hi=mid
    return lo
def objective(C,tab,eps=0.1):
    s=stats_v2(C,tab); return bound_v2(eps,s['lam_gen'],s['b'],s['A2'])
def search_v2(name,eps=0.1):
    C=Cert(name,4); fixed={C.e:'',C.pa:'a',C.pb:'b'}; free=[g for g in C.els if g not in fixed]
    cand3={g:[w for w in C.W3 if C.ev(w)==g] for g in free}; best=None
    for combo in itertools.product(*[cand3[g] for g in free]):
        rep=dict(fixed); rep.update(zip(free,combo)); tab=C.table(rep)
        if tab is None: continue
        k=objective(C,tab,eps)
        if best is None or k<best[0]: best=(k,rep,tab)
    W4=words(4); cand4={g:[w for w in W4 if C.ev(w)==g] for g in free}; imp=True
    while imp and best is not None:
        imp=False
        for g in free:
            for w in cand4[g]:
                rep=dict(best[1]); rep[g]=w; tab=C.table(rep)
                if tab is None: continue
                k=objective(C,tab,eps)
                if k<best[0]-1e-12: best=(k,rep,tab); imp=True
    return C,best
if __name__=='__main__':
    name=sys.argv[1]; C,best=search_v2(name); k,rep,tab=best; s=stats_v2(C,tab); nv=C.verify(rep)
    print(name,"대표:",{''.join(map(str,g)):rep[g] for g in C.els},"검증 항등식:",nv)
    print("c(g,h):\n",tab.astype(int)); print("a_g",np.round(s['a'],4)); print("lam_g",np.round(s['lam'],4))
    print("lam_gen=%.4f lam_max=%.4f a_gen=%.4f b=%.4f sqrt(A2)=%.4f"%(s['lam_gen'],s['lam_max'],s['a_gen'],s['b'],np.sqrt(s['A2'])))
    print("반지름(생성원 bound 유한한 최대 eps): %.4f"%radius(s['lam_gen'],s['b'],s['A2']))
    for ep in [0.01,0.05,0.1,0.15,0.2,0.25,0.3]:
        bg=bound_v2(ep,s['lam_gen'],s['b'],s['A2']); ba=bound_v2(ep,s['lam_max'],s['b'],s['A2'])
        print(f" eps={ep:5.2f}: 생성원 bound/eps={bg/ep:7.3f}   모든 g bound/eps={ba/ep:7.3f}")
