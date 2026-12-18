"""S3 = <a,b | a^2, b^3, (ab)^2>: RMS 인증서.
각 쌍 (g,h)에 대해 w_g w_h w_{gh}^{-1} 가 관계자 켤레 c(g,h)개의 곱임을 명시적으로 복원·검증하고,
delta_1(g)^2 = (1/6) sum_h c(g,h)^2 eps^2 를 계산한다. (c(g,h): 켤레 개수)
사용: python3 s3_rms_certificate.py   -> 최적 대표 단어, 표, a_g, b 출력
"""
import itertools, numpy as np
invc={'a':'A','A':'a','b':'B','B':'b'}
def red(w):
    out=[]
    for c in w:
        if out and out[-1]==invc[c]: out.pop()
        else: out.append(c)
    return ''.join(out)
def inv(w): return ''.join(invc[c] for c in reversed(w))
comp=lambda p,q: tuple(p[q[i]] for i in range(3))
pa=(1,0,2); pb=(1,2,0); pB=(2,0,1)
Gm={'a':pa,'A':pa,'b':pb,'B':pB}
def ev(w):
    r=(0,1,2)
    for c in w: r=comp(r,Gm[c])
    return r
els=sorted(itertools.permutations(range(3)))
def words(maxlen):
    out=['']; fr=['']
    for _ in range(maxlen):
        nf=[w+c for w in fr for c in 'aAbB' if not (w and invc[c]==w[-1])]
        out+=nf; fr=nf
    return out
W3=words(3); W4=words(4)
RELS=['aa','bbb','abab']
CONJ={}   # 켤레 -> (v, r^{±1})
for r in RELS:
    for rr in (r,inv(r)):
        for v in W3:
            c=red(v+rr+inv(v))
            if c: CONJ.setdefault(c,(v,rr))
S1={'':()}; S1.update({c:(c,) for c in CONJ})
S2={}
for x in S1:
    for y in S1:
        S2.setdefault(red(x+y),S1[x]+S1[y])
def factor(t):
    """t를 켤레의 곱(최대 3개)으로 분해. 반환: 켤레 리스트 또는 None"""
    if t in S2: return list(S2[t])
    for c in CONJ:
        s=red(t+inv(c))
        if s in S2: return list(S2[s])+[c]
    return None
def verify(t,fs):
    return red(''.join(fs))==t and all(f in CONJ for f in fs)
e=(0,1,2); fixed={e:'',pa:'a',pb:'b'}; free=[g for g in els if g not in fixed]
cand={g:[w for w in W4 if ev(w)==g] for g in els}
best=None
for combo in itertools.product(*[cand[g] for g in free]):
    rep=dict(fixed); rep.update(zip(free,combo)); tab=np.zeros((6,6)); ok=True
    for i,g in enumerate(els):
        for j,h in enumerate(els):
            t=red(rep[g]+rep[h]+inv(rep[comp(g,h)])); fs=factor(t)
            if fs is None: ok=False;break
            tab[i,j]=len([f for f in fs if f])
        if not ok:break
    if not ok: continue
    d1=np.sqrt((tab**2).mean(axis=1)); key=(d1.max(),d1.mean())
    if best is None or key<best[0]: best=(key,rep,tab)
(key,rep,tab)=best
# 명시적 검증
nver=0
for i,g in enumerate(els):
    for j,h in enumerate(els):
        t=red(rep[g]+rep[h]+inv(rep[comp(g,h)])); fs=factor(t)
        assert verify(t,[f for f in fs if f]); nver+=1
print("대표 단어:",{ ''.join(map(str,g)):rep[g] for g in els})
print("검증된 항등식 수:",nver); print("c(g,h) 표 (행 g, 열 h; 순서",els,")\n",tab.astype(int))
d1=np.sqrt((tab**2).mean(axis=1)); print("a_g = sqrt(mean_h c^2):",np.round(d1,4)); print("a_max =",d1.max()," b = mean_g a_g =",d1.mean())
print("생성원 a, b:",d1[els.index(pa)],d1[els.index(pb)])
