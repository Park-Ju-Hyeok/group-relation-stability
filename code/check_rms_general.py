"""RMS 정리(5e.2)의 일반 군 수치 검증.  사용: python3 check_rms_general.py S3|C2xC2|D4 [적대적 재시작 수]
인증서(rms_cert_general.search, 켤레<=4)를 계산하고, 생성원 섭동으로 단계별 부등식과 최종 bound를 점검한다."""
import sys, numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize
from rms_cert_general import *
from check_theorem1_v2 import herm, chain
name=sys.argv[1]; NR=int(sys.argv[2]) if len(sys.argv)>2 else 10
C,best,_=search(name,0.1,4); rep=best[1]; tab=best[2]; N=C.N; els=C.els
AG,agen,BB=C.stats(tab); ia=els.index(C.pa); ib=els.index(C.pb); e=els.index(C.e)
M=np.array([[els.index(C.comp(g,h)) for h in els] for g in els]); inv=np.array([[j for j in range(N) if M[i,j]==e][0] for i in range(N)])
WORD=[rep[g] for g in els]; fro=lambda A:np.linalg.norm(A,'fro')
def second(eta): return phi_second(eta)
def bound_gen(ep): return agen*ep+second(np.sqrt(2)*BB*ep)
def bound_all(ep): return AG.max()*ep+second(np.sqrt(2)*BB*ep)
def build_u(Ua,Ub):
    Ui={'a':Ua,'A':Ua.conj().T,'b':Ub,'B':Ub.conj().T}; d=Ua.shape[0]; u=[]
    for g in range(N):
        m=np.eye(d,dtype=complex)
        for c in WORD[g]: m=m@Ui[c]
        u.append(m)
    return u
def eps_of(Ua,Ub):
    d=Ua.shape[0]; Ui={'a':Ua,'b':Ub}; out=0
    for r in C.rels:
        m=np.eye(d,dtype=complex)
        for c in r: m=m@Ui[c]
        out=max(out,fro(m-np.eye(d)))
    return out
r4=np.array([[0,-1],[1,0]],complex); sz=np.diag([1,-1]).astype(complex); I2=np.eye(2,dtype=complex)
def blk(*Ms):
    d=sum(m.shape[0] for m in Ms); out=np.zeros((d,d),complex); k=0
    for m in Ms: out[k:k+m.shape[0],k:k+m.shape[0]]=m; k+=m.shape[0]
    return out
one=lambda s:np.array([[s]],complex)
if name=='C2xC2':
    REPS={'d1(+,-)':(one(1),one(-1)),'d2 diag':(np.diag([1,-1]).astype(complex),np.diag([-1,1]).astype(complex)),
          'd2 (a,b)=(-,-)⊕(+,+)':(np.diag([-1,1]).astype(complex),np.diag([-1,1]).astype(complex)),
          'd3':(np.diag([1,-1,1]).astype(complex),np.diag([-1,-1,1]).astype(complex))}
elif name=='D4':
    REPS={'std d2':(r4,sz),'d1 (+,-)':(one(1),one(-1)),'triv⊕std d3':(blk(one(1),r4),blk(one(1),sz)),'sign⊕std d3':(blk(one(-1),r4),blk(one(1),sz)),
          'd2 1-dim ⊕':(np.diag([1,-1]).astype(complex),np.diag([-1,1]).astype(complex))}
else:
    A=np.array([[-0.5,-np.sqrt(3)/2],[np.sqrt(3)/2,-0.5]],complex); REPS={'std d2':(sz,A)}  # a=반사, b=120도 회전
    # 관계자 a^2,b^3,(ab)^2: sz는 반사, A는 회전 => 성립
rng=np.random.default_rng(11)
print(name,"a_gen=%.4f a_max=%.4f b=%.4f 반지름 %.4f"%(agen,AG.max(),BB,0.5/(np.sqrt(2)*BB)))
for ep in [0.01,0.05,0.1,0.15]: print(f"  eps={ep}: 생성원 bound/eps={bound_gen(ep)/ep:.3f}  모든 g {bound_all(ep)/ep:.3f}")
rad=0.5/(np.sqrt(2)*BB); viol=0; summary={}
for rn,(A0,B0) in REPS.items():
    d=A0.shape[0]; wr=0; wra=0; cnt=0
    for trial in range(80):
        t=rng.uniform(0.01,0.35)
        Ha=herm(rng.normal(size=d*d)*t,d); Hb=herm(rng.normal(size=d*d)*t,d)
        if trial%4==3: v=rng.normal(size=d)+1j*rng.normal(size=d); Ha=np.outer(v,v.conj())*t*2
        Ua=A0@expm(1j*Ha); Ub=B0@expm(1j*Hb); ep=eps_of(Ua,Ub)
        if ep<1e-6 or ep>0.98*rad: continue
        u=build_u(Ua,Ub); c=chain(M,inv,e,u)
        d1=np.array([np.sqrt(np.mean([fro(u[g]@u[h]-u[M[g,h]])**2 for h in range(N)])) for g in range(N)])
        eta=c['eta']; dist=[fro(u[g]-c['pi'][g]) for g in range(N)]
        ok=(np.all(d1<=AG*ep+1e-9) and d1.mean()<=BB*ep+1e-9 and abs(c['step1']-d1.max())<1e-6*max(1,d1.max()) 
            and eta<=np.sqrt(2)*d1.mean()+1e-9 and c['r']<=eta/(1-eta)+1e-9 and c['S']<=c['r']**2+1e-9 and c['rep_err']<1e-8
            and all(dist[g]<=d1[g]+second(np.sqrt(2)*d1.mean())+1e-9 for g in range(N))
            and max(dist[ia],dist[ib])<=bound_gen(ep)+1e-9 and max(dist)<=bound_all(ep)+1e-9)
        cnt+=1
        if not ok: viol+=1; print("VIOLATION",rn,ep,eta,d1,dist)
        wr=max(wr,max(dist[ia],dist[ib])/ep); wra=max(wra,max(dist)/ep)
    summary[rn]=(cnt,round(wr,3),round(wra,3))
print("violations:",viol); print("{표현: (시행수, 관측 최대 생성원 dist/eps, 모든 g dist/eps)}:"); [print("  ",k,v) for k,v in summary.items()]
# 적대적 탐색
def adv(rn):
  A0,B0=REPS[rn]; d=A0.shape[0]; npar=d*d
  def scaled(v,cap):
      mk=lambda sc:(A0@expm(1j*herm(v[:npar]*sc,d)),B0@expm(1j*herm(v[npar:]*sc,d))); lo,hi=0.0,5.0
      for _ in range(40):
          mid=(lo+hi)/2
          if eps_of(*mk(mid))>cap: hi=mid
          else: lo=mid
      return mk(lo)
  for cap in [0.05,0.15]:
      cap=min(cap,0.95*rad)
      def neg(v):
          Ua,Ub=scaled(v,cap); ep=eps_of(Ua,Ub); c=chain(M,inv,e,build_u(Ua,Ub)); return -max(fro(Ua-c['pi'][ia]),fro(Ub-c['pi'][ib]))/ep
      bst=0
      for k in range(NR):
          res=minimize(neg,rng.normal(size=2*npar),method='Nelder-Mead',options=dict(maxiter=500,xatol=1e-6,fatol=1e-8)); bst=max(bst,-res.fun)
      print(f"적대적 탐색 [{rn}] eps={cap:.3f}: 최대 생성원 dist/eps = {bst:.4f}  (증명 bound/eps = {bound_gen(cap)/cap:.3f})")

for rn in ([k for k in REPS if k in ('std d2','d2 diag')] or [list(REPS)[0]]): adv(rn)
