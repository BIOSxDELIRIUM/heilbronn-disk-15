"""Exact checker for the certificates of the last sign tables. No code shared with the generator, no floating point.
Given: the signs of all triples, the hull size h, upper bounds TRI for a determinant, HULL[h] for twice the hull area, COV for the covariance (unit: the least determinant).
Variables: x_t = ln d_t and the signed brackets b (determinants with the anchor point); the d_t are linear in b.
python3 check.py --words list15 FILE.json.gz ...   prints the verdict for every word; at the end the coverage of the list is checked."""
import argparse, gzip, json, sys, time
from fractions import Fraction as F
from itertools import combinations
K=192; ONE=1<<K; S=10**12; E=10**6; MU=10**24
def need(ok,msg):
    if not ok: raise ValueError(msg)
def fl(a,b): return a//b
def ce(a,b): return -((-a)//b)
def atanh2(num,den,up):
    """bound for 2*atanh(num/den), 0<=num/den<=1/3, scaled by ONE"""
    d=ce if up else fl; z=d(num*ONE,den); z2=d(z*z,ONE); p=z; s=0
    for i in range(64): s+=d(2*p,2*i+1); p=d(p*z2,ONE)
    if up: s+=ce(3*p,1)                      # tail: 2*p/(129)*1/(1-1/9) < 3p
    return s
LN2=(atanh2(1,3,False),atanh2(1,3,True)); memo={}
def ln(n,d=1):
    """(lower, upper) for ln(n/d) scaled by ONE"""
    k=(n,d)
    if k in memo: return memo[k]
    need(n>0 and d>0,'log domain'); a,b,e=n,d,0
    while a>=2*b: b*=2; e+=1
    while a<b: a*=2; e-=1
    lo,hi=atanh2(a-b,a+b,False),atanh2(a-b,a+b,True); r=(lo+(e*LN2[0] if e>=0 else e*LN2[1]),hi+(e*LN2[1] if e>=0 else e*LN2[0]))
    if len(memo)<3000000: memo[k]=r
    return r
class Word:
    def __init__(s,n,h,w,mod):
        need(set(w)<={'+','-'} and 3<=h<=n and h in mod['hull'],'word'); s.n,s.h,s.mod=n,h,mod; s.T=list(combinations(range(n),3)); need(len(w)==len(s.T),'length'); s.id={t:i for i,t in enumerate(s.T)}; s.s=[1 if c=='+' else -1 for c in w]; s.N=len(s.T)
        # hull vertices 0..h-1 in counterclockwise order, everything else to the left of each hull edge
        for i in range(h):
            for k in range(n):
                if k not in (i,(i+1)%h): need(s.o(i,(i+1)%h,k)[1]==1,'hull order')
        s.sums={}; s.prods=[]
        c=0
        for q in combinations(range(n),4):
            a,b,c_,d=q; L=[s.o(a,b,c_),s.o(a,c_,d)]; R=[s.o(a,b,d),s.o(b,c_,d)]       # [abc]+[acd]=[abd]+[bcd]
            pos=[t for t,g in L if g>0]+[t for t,g in R if g<0]; neg=[t for t,g in L if g<0]+[t for t,g in R if g>0]
            need(pos and neg,'affine signs contradict')
            if len(pos)==1 or len(neg)==1: s.sums[len(s.sums)]=(pos[0],sorted(neg)) if len(pos)==1 else (neg[0],sorted(pos))   # summands in increasing order of the triple number
        for o in range(n):
            for a,b,c_,d in combinations([i for i in range(n) if i!=o],4):                # [oab][ocd]+[oad][obc]=[oac][obd]
                M=[]
                for (u,v),(x,y),g in (((a,b),(c_,d),1),((a,c_),(b,d),-1),((a,d),(b,c_),1)): (t1,g1),(t2,g2)=s.o(o,u,v),s.o(o,x,y); M.append((t1,t2,g*g1*g2))
                P=[m[:2] for m in M if m[2]>0]; Q=[m[:2] for m in M if m[2]<0]; need(P and Q,'Plucker signs contradict')
                if len(P)==2: P,Q=Q,P
                s.prods.append((P[0],Q[0],Q[1]))
    def o(s,i,j,k):
        t=tuple(sorted((i,j,k))); p=1 if ((i>j)+(i>k)+(j>k))%2==0 else -1; i=s.id[t]; return i,p*s.s[i]
    def fan(s,k):
        """k-th triangulation of the hull polygon by positive triangles, in the numbering of the certificate"""
        if not hasattr(s,'F'):
            s.F=[]; h=s.h
            for p in range(s.n): s.F.append([(i,(i+1)%h,p) for i in range(h) if p not in (i,(i+1)%h)])
            for a in range(h):
                for L in range(2,h-1):
                    b=(a+L)%h
                    for r in range(h,s.n):
                        if s.o(a,b,r)[1]<0: continue
                        for c in (a,b): s.F.append([(a,b,r)]+[((a+j)%h,(a+j+1)%h,c if j<L else r) for j in range(h) if (c if j<L else r) not in ((a+j)%h,(a+j+1)%h)])
            s.FV=[None]*len(s.F)
        if s.FV[k] is None:
            e={}                                  # directed edges must cancel to the hull cycle: then the areas add up to the hull
            for t in s.F[k]:
                need(s.o(*t)[1]==1,'fan triangle not positive')
                for u,v in zip(t,t[1:]+t[:1]):
                    if e.get((v,u),0): e[v,u]-=1
                    else: e[u,v]=e.get((u,v),0)+1
            need({k_ for k_,m in e.items() if m}=={(i,(i+1)%s.h) for i in range(s.h)} and all(m in (0,1) for m in e.values()),'fan does not triangulate the hull'); s.FV[k]=[s.o(*t)[0] for t in s.F[k]]
        return s.FV[k]
    def basis(s,anchor):
        need(0<=anchor<s.n,'anchor'); pr={p:i for i,p in enumerate(combinations([i for i in range(s.n) if i!=anchor],2))}; B=[]
        for t,g in zip(s.T,s.s):
            r={}
            for u,v in ((t[0],t[1]),(t[1],t[2]),(t[2],t[0])):
                if anchor not in (u,v): r[pr[(u,v) if u<v else (v,u)]]=g*(1 if u<v else -1)
            B.append(r)
        return len(pr),B
def ent(p):
    """upper bound for sum p ln(p/P)"""
    P=sum(p); return sum(a*ln(a,P)[1] for a in p)
def row(W,B,lo,hi,tag):
    """(coefficients in units 1/S over x_t (key t) and b_j (key -1-j), upper bound of the right side scaled by ONE)"""
    k=tag[0]; N=W.N; md=W.mod; r={}
    def ad(i,v): r[i]=r.get(i,0)+v
    def d(t,v):                                   # adds v*d_t, v in units 1/S
        for j,e in B[t].items(): ad(-1-j,v*e)
    if k in 'SPFC': p=tag[-1]; need(all(type(a) is int and a>0 for a in p),'weights')
    if k in 'DTH': need(type(tag[1]) is int and 0<=tag[1]<N,'triple number')          # a negative number would otherwise pass for another variable
    if k=='S':
        a,m=W.sums[tag[1]]; need(len(p)==len(m),'weights'); ad(a,-S*sum(p)); [ad(i,S*q) for i,q in zip(m,p)]; return r,ent(p)
    if k=='P':
        (a,b),(c,e),(f,g)=W.prods[tag[1]]; need(len(p)==2,'weights'); ad(a,-S*sum(p)); ad(b,-S*sum(p)); ad(c,S*p[0]); ad(e,S*p[0]); ad(f,S*p[1]); ad(g,S*p[1]); return r,ent(p)
    if k=='F':
        f=W.fan(tag[1]); need(len(p)==len(f),'weights'); [ad(i,S*q) for i,q in zip(f,p)]; H=md['hull'][W.h]; return r,ent(p)+sum(p)*ln(H.numerator,H.denominator)[1]
    if k=='C':
        w,ts=tag[1],tag[2]; need(len(w)==W.h and all(type(a) is int and a>0 for a in w) and all(type(t) is int and 0<=t<N for t in ts) and len(ts)==len(p)==len(set(ts)),'covariance'); C=md['cov']; Z=sum(w)**3; b=sum(p)*ln(C.numerator,C.denominator)[1]+ent(p)
        for t,q in zip(ts,p): u=W.T[t]; need(u[2]<W.h,'covariance'); ad(t,2*S*q); b-=q*ln(w[u[0]]*w[u[1]]*w[u[2]],Z)[0]
        return r,b
    need(B is not None,'bracket row in a log round')
    if k=='D': t,g=tag[1],tag[2]; need(g in (1,-1),'sign'); d(t,g*S); return r,ce((hi[t] if g>0 else -lo[t])*ONE,E)
    if k=='T': t,a=tag[1],tag[2]; need(type(a) is int and a>0,'tangent'); d(t,-S); ad(t,a*E); return r,ce(a*(ln(a,E)[1]-ONE),E)
    if k=='H': t,m=tag[1],tag[2]; need(type(m) is int and m>0,'chord'); d(t,S); ad(t,-m*E); return r,max(ce(u*ONE-m*ln(u,E)[0],E) for u in (lo[t],hi[t]))
    if k=='L':
        g=tag[2]; need(g in (1,-1),'sign'); y=lambda t:(lo[t]+hi[t])//2; rad=lambda t:max(hi[t]-y(t),y(t)-lo[t]); v=e=0
        for (a,b),q in zip(W.prods[tag[1]],(1,-1,-1)): d(b,g*q*y(a)*E); d(a,g*q*y(b)*E); v+=g*q*y(a)*y(b); e+=rad(a)*rad(b)
        return r,ce((v+e)*ONE,E*E)
    if k=='Q':
        w,y=tag[1],tag[2]; H=list(combinations(range(W.h),3)); need(len(w)==W.h and len(y)==len(H) and all(type(a) is int and a>0 for a in w+y),'covariance'); C=md['cov']; b=F(sum(w)**3)*C
        for u,z in zip(H,y): c=w[u[0]]*w[u[1]]*w[u[2]]; d(W.id[u],2*c*z*E); b+=F(c*z*z,E*E)
        return r,ce(b.numerator*ONE,b.denominator)
    if k=='A': [d(t,S) for t in W.fan(0)]; H=md['hull'][W.h]; return r,ce(H.numerator*ONE,H.denominator)
    raise ValueError('unknown row')
def verify(rec,mod,verbose=False):
    """rounds in order; the last one may be a split {'split':[t,v],'parts':[rounds for d_t<=v, rounds for d_t>=v]}, both parts must end in a contradiction"""
    W=Word(rec['n'],rec['h'],rec['word'],mod); need(rec['n']==mod['n'],'n'); tri=mod['tri']; return play(W,mod,rec['rounds'],[E]*W.N,[ce(tri.numerator*E,tri.denominator)]*W.N,verbose)
def play(W,mod,rounds,lo,hi,verbose=False,depth=0):
    N=W.N; tri=mod['tri']; dead=any(a>b for a,b in zip(lo,hi)); combos=0; need(depth<40,'depth')
    for k,R in enumerate(rounds):
        need(not dead,'round after a contradiction'); B=None
        if 'split' in R:
            t,v=R['split']; need(k==len(rounds)-1 and type(t) is int and type(v) is int and 0<=t<N and lo[t]<v<hi[t] and len(R['parts'])==2,'split')
            for side,part in enumerate(R['parts']):
                a,b=lo[:],hi[:]
                if side: a[t]=v
                else: b[t]=v
                dd,c,_,_=play(W,mod,part,a,b,verbose,depth+1); need(dd,'a branch of the split is not closed'); combos+=c
            return True,combos,lo,hi
        if R['anchor'] is not None: M,B=W.basis(R['anchor'])
        rows=[row(W,B,lo,hi,t) for t in R['rows']]; xl=[ln(a,E)[0] for a in lo]; xh=[ln(a,E)[1] for a in hi]; bm=ce(tri.numerator*ONE,tri.denominator); nl,nh=lo[:],hi[:]
        for tok,v,mu in R['claims']:
            need(type(tok) is int and abs(tok)<=N and type(v) is int,'claim'); t=abs(tok)-1; res={}; b=0
            if tok:
                g=1 if tok>0 else -1
                if B is None: res[t]=g*S*MU
                else:
                    for j,e in B[t].items(): res[-1-j]=g*e*S*MU
            for k,m in mu:
                need(type(m) is int and m>0 and 0<=k<len(rows),'multiplier'); c,u=rows[k]; b+=m*u
                for i,a in c.items(): res[i]=res.get(i,0)-m*a
            b*=S                                  # units 1/(S*MU*ONE); the residual is charged on the box
            for i,a in res.items():
                if a: b+=max(a*xl[i],a*xh[i]) if i>=0 else abs(a)*bm
            U=S*MU
            if tok==0: need(b<0,'no contradiction'); dead=True
            elif B is None:
                if tok>0: need(ln(v,E)[0]*U>=b,'log upper bound'); nh[t]=min(nh[t],v)
                else: need(-ln(v,E)[1]*U>=b,'log lower bound'); nl[t]=max(nl[t],v)
            elif tok>0: need(v*ONE*U>=b*E,'upper bound'); nh[t]=min(nh[t],v)
            else: need(-v*ONE*U>=b*E,'lower bound'); nl[t]=max(nl[t],v)
            combos+=1
        lo,hi=nl,nh; dead=dead or any(a>b for a,b in zip(lo,hi))
        if verbose: print('  round: rows',len(rows),'claims',len(R['claims']),flush=True)
    return dead,combos,lo,hi
def model(o): return dict(n=o.n,tri=F(o.tri),cov=F(o.cov),hull={int(k):F(v) for k,v in (q.split(':') for q in o.hull.split(','))})
def one(a):
    f,mod=a; rec=json.load(gzip.open(f,'rt')); t=time.time()
    try: dead,c,lo,hi=verify(rec,mod)
    except (ValueError,KeyError,IndexError,TypeError) as e: return f,(rec.get('h'),rec.get('word')),'REJECTED: %s'%e,None
    return f,(rec['h'],rec['word']),('excluded' if dead else 'box')+', combinations %d, %.1f s'%(c,time.time()-t),None if dead else (lo,hi)
if __name__=='__main__':
    from multiprocessing import Pool
    p=argparse.ArgumentParser(); p.add_argument('files',nargs='+'); p.add_argument('--words',required=True); p.add_argument('--n',type=int,default=15); p.add_argument('--hull',default='9:41.299,10:41.961,11:42.455'); p.add_argument('--tri',default='18.548'); p.add_argument('--cov',default='12.740711121652'); p.add_argument('--jobs',type=int,default=4); p.add_argument('--boxes',default=''); o=p.parse_args(); mod=model(o)
    words={(int(h),w) for h,w in (l.split() for l in open(o.words))}; seen={}; bad=0; box=[]
    with Pool(o.jobs) as P:
        for f,key,msg,b in P.imap_unordered(one,[(f,mod) for f in o.files]):
            if 'REJECTED' in msg: bad+=1; print(f,msg,flush=True); continue
            need(key not in seen and key in words,'superfluous or repeated certificate '+f); seen[key]=msg
            if b: box.append(dict(h=key[0],word=key[1],lo=b[0],hi=b[1])); print(f,'a box remains:',msg,flush=True)
    if o.boxes: json.dump(box,open(o.boxes,'w'))
    print('words in the list %d, excluded %d, with a box %d, without certificate %d, rejected %d'%(len(words),len(seen)-len(box),len(box),len(words)-len(seen),bad)); print('RESULT:', 'ALL WORDS CLOSED EXCEPT THE BOXES' if len(seen)==len(words) and not bad else 'INCOMPLETE')
