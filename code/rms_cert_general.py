"""일반 유한군(2생성원)에 대한 RMS 인증서 탐색.  사용: python3 rms_cert_general.py S3|C2xC2|D4
군은 순열 표현으로 주어지며, 관계자 켤레 곱(최대 3개)으로 w_g w_h w_{gh}^{-1}를 명시적으로 복원·검증한다.
목적: 생성원 bound  a_gen*eps + Phi(sqrt2*b*eps)  (a_gen=max(a_a,a_b), b=mean_g a_g)."""
import itertools, sys, numpy as np
invc={'a':'A','A':'a','b':'B','B':'b'}
def red(w):
    out=[]
    for c in w:
        if out and out[-1]==invc[c]: out.pop()
        else: out.append(c)
    return ''.join(out)
def inv(w): return ''.join(invc[c] for c in reversed(w))
def words(maxlen):
    out=['']; fr=['']
    for _ in range(maxlen):
        nf=[w+c for w in fr for c in 'aAbB' if not (w and invc[c]==w[-1])]
        out+=nf; fr=nf
    return out
GROUPS={ # (a, b, relators)
 'S3':((1,0,2),(1,2,0),['aa','bbb','abab']),
 'C2xC2':((1,0,2,3),(0,1,3,2),['aa','bb','abab']),
 'D4':((1,2,3,0),(0,3,2,1),['aaaa','bb','abab']),
}
def phi_second(eta):
    if eta>=0.5: return np.inf
    r=eta/(1-eta); x=r*r; ph=((1-x)**-0.5-1)/x; g=1/(1+np.sqrt(1-x)); return x*(ph+g)
class Cert:
    def __init__(self,name,maxk=3):
        self.maxk=maxk
        self.pa,self.pb,self.rels=GROUPS[name]; n=len(self.pa); self.n=n
        self.comp=lambda p,q: tuple(p[q[i]] for i in range(n))
        pinv=lambda p: tuple(sorted(range(n),key=lambda i:p[i]))
        self.G={'a':self.pa,'A':pinv(self.pa),'b':self.pb,'B':pinv(self.pb)}
        e=tuple(range(n)); self.e=e
        S={e}; fr=[e]
        while fr:
            nf=[]
            for p in fr:
                for q in (self.pa,self.pb):
                    r=self.comp(p,q)
                    if r not in S: S.add(r); nf.append(r)
            fr=nf
        self.els=sorted(S); self.N=len(self.els)
        for r in self.rels: assert self.ev(r)==e,("관계자 불성립",r)
        W3=words(3); self.W3=W3
        self.CONJ={}
        for r in self.rels:
            for rr in (r,inv(r)):
                for v in W3:
                    c=red(v+rr+inv(v))
                    if c: self.CONJ.setdefault(c,(v,rr))
        self.S2={}
        S1={'':()}; S1.update({c:(c,) for c in self.CONJ})
        for x in S1:
            for y in S1: self.S2.setdefault(red(x+y),S1[x]+S1[y])
        self.cache={}
    def ev(self,w):
        r=self.e
        for c in w: r=self.comp(r,self.G[c])
        return r
    def factor(self,t):
        if t in self.cache: return self.cache[t]
        res=None
        if t in self.S2: res=list(self.S2[t])
        else:
            for c in self.CONJ:
                s=red(t+inv(c))
                if s in self.S2: res=list(self.S2[s])+[c]; break
            if res is None and self.maxk>=4:
                for y,fs in self.S2.items():
                    s=red(t+inv(y))
                    if s in self.S2: res=list(self.S2[s])+list(fs); break
        self.cache[t]=res; return res
    def table(self,rep):
        N=self.N; tab=np.zeros((N,N))
        for i,g in enumerate(self.els):
            for j,h in enumerate(self.els):
                fs=self.factor(red(rep[g]+rep[h]+inv(rep[self.comp(g,h)])))
                if fs is None: return None
                tab[i,j]=len([f for f in fs if f])
        return tab
    def stats(self,tab):
        a=np.sqrt((tab**2).mean(axis=1)); ia=self.els.index(self.pa); ib=self.els.index(self.pb)
        return a,max(a[ia],a[ib]),a.mean()
    def objective(self,tab,eps=0.1):
        a,ag,b=self.stats(tab); return ag*eps+phi_second(np.sqrt(2)*b*eps)
    def verify(self,rep):
        n=0
        for g in self.els:
            for h in self.els:
                t=red(rep[g]+rep[h]+inv(rep[self.comp(g,h)])); fs=[f for f in self.factor(t)]
                assert red(''.join(fs))==t and all((f=='' or f in self.CONJ) for f in fs); n+=1
        return n
def search(name,obj_eps=0.1,maxk=3):
    C=Cert(name,maxk); fixed={C.e:'',C.pa:'a',C.pb:'b'}; free=[g for g in C.els if g not in fixed]
    cand3={g:[w for w in C.W3 if C.ev(w)==g] for g in free}
    best=None; allres=[]
    for combo in itertools.product(*[cand3[g] for g in free]):
        rep=dict(fixed); rep.update(zip(free,combo)); tab=C.table(rep)
        if tab is None: continue
        a,ag,b=C.stats(tab); allres.append((ag,b,a.max(),rep,tab))
        key=C.objective(tab,obj_eps)
        if best is None or key<best[0]: best=(key,rep,tab)
    W4=words(4); cand4={g:[w for w in W4 if C.ev(w)==g] for g in free}
    improved=True
    while improved and best is not None:
        improved=False
        for g in free:
            for w in cand4[g]:
                rep=dict(best[1]); rep[g]=w; tab=C.table(rep)
                if tab is None: continue
                key=C.objective(tab,obj_eps)
                if key<best[0]-1e-12: best=(key,rep,tab); improved=True
    return C,best,allres
if __name__=='__main__':
    name=sys.argv[1]; mk=int(sys.argv[2]) if len(sys.argv)>2 else 3; C,best,allres=search(name,0.1,mk)
    key,rep,tab=best; a,ag,b=C.stats(tab); nv=C.verify(rep)
    print(name,"|G|=",C.N,"후보 조합(길이≤3, 켤레≤3 인증 가능):",len(allres))
    print("대표 단어:",{''.join(map(str,g)):rep[g] for g in C.els}); print("검증된 항등식:",nv)
    print("c(g,h) 표:\n",tab.astype(int)); print("a_g:",np.round(a,4))
    print("a_gen(생성원 max)=%.4f  a_max=%.4f  b=%.4f  반지름 eps<%.4f"%(ag,a.max(),b,0.5/(np.sqrt(2)*b)))
    for ep in [0.01,0.05,0.1,0.15,0.2]:
        print(f" eps={ep:5.2f}: 생성원 bound/eps={(ag*ep+phi_second(np.sqrt(2)*b*ep))/ep:.3f}")
    if allres:
        r=min(allres,key=lambda x:x[1]); print("(참고) b 최소 조합: a_gen=%.4f b=%.4f 반지름 %.4f"%(r[0],r[1],0.5/(np.sqrt(2)*r[1])))
