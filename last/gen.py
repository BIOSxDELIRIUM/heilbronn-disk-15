"""Generator of certificates for the sign tables that survive the enumeration (disk, n points). Floating point here only proposes multipliers.
A record consists of rounds; a round = rows (parameters of valid inequalities) and claims "d_t <= v", "d_t >= v" or "contradiction",
each a nonnegative combination of rows. All parameters are integers (weights of a row, tangent points in millionths); the checker builds the rows itself.
Everything is verified by check.py; no common code."""
import argparse, gzip, json, math, os, sys, time, numpy as np
from itertools import combinations
from multiprocessing import Pool
import highspy
INF=highspy.kHighsInf; E6=10**6; Q=1<<12; MU=1e24
class Word:
    def __init__(s,n,h,w):
        s.n,s.h,s.w=n,h,w; s.T=list(combinations(range(n),3)); s.ix={t:i for i,t in enumerate(s.T)}; s.N=len(s.T); assert len(w)==s.N; s.sg=np.array([1 if c=='+' else -1 for c in w])
        def D(i,j,k):
            t=s.ix[tuple(sorted((i,j,k)))]; return t,int(s.sg[t])*(-1)**((i>j)+(i>k)+(j>k))
        s.D=D; s.sums=[]; s.prods=[]; s.fans=[]
        for i,j,k,l in combinations(range(n),4):
            r=[D(i,j,k),D(i,j,l),D(i,k,l),D(j,k,l)]; r=[(t,q*e) for (t,q),e in zip(r,(1,-1,1,-1))]; p=[t for t,q in r if q>0]; m=[t for t,q in r if q<0]
            if len(p)>len(m): p,m=m,p
            assert p
            if len(p)==1: s.sums.append((p[0],m))
        for o in range(n):
            for i,j,k,l in combinations([a for a in range(n) if a!=o],4):
                r=[]
                for (a,b),(c,d),e in (((i,j),(k,l),1),((i,k),(j,l),-1),((i,l),(j,k),1)): (t,p),(u,q)=D(o,a,b),D(o,c,d); r.append((t,u,e*p*q))
                p=[x[:2] for x in r if x[2]>0]; m=[x[:2] for x in r if x[2]<0]
                if len(p)>len(m): p,m=m,p
                assert len(p)==1; s.prods.append((*p[0],*m[0],*m[1]))
        for t in range(n): s.fans.append([D(i,(i+1)%h,t)[0] for i in range(h) if t not in (i,(i+1)%h)])
        for a in range(h):
            for L in range(2,h-1):
                b=(a+L)%h
                for r in range(h,n):
                    if D(a,b,r)[1]<0: continue
                    for c in (a,b):
                        f=[D(a,b,r)[0]]
                        for j in range(h):
                            x,y=(a+j)%h,(a+j+1)%h; q=c if j<L else r
                            if q not in (x,y): f.append(D(x,y,q)[0])
                        s.fans.append(f)
        s.PA=np.array(s.prods); s.SA=np.array([a for a,_ in s.sums]); s.SI=np.array([m for _,m in s.sums])
    def basis(s,anchor):
        oth=[i for i in range(s.n) if i!=anchor]; pr={p:i for i,p in enumerate(combinations(oth,2))}; B=[]
        for t,q in zip(s.T,s.sg):
            r={}
            for i,j in zip(t,t[1:]+t[:1]):
                if anchor not in (i,j): r[pr[min(i,j),max(i,j)]]=int(q)*(1 if i<j else -1)
            B.append(r)
        return len(pr),B
class LP:
    """min c.v, rows A v <= b. add(): directly into the program; pool(): candidates, entered when violated"""
    def __init__(s,lo,hi):
        s.h=highspy.Highs(); s.h.setOptionValue('output_flag',False); s.h.setOptionValue('threads',1); s.h.setOptionValue('dual_feasibility_tolerance',1e-9); s.nv=0; s.rows=[]; s.where=[]; s.C=None; s.var(lo,hi)
    def var(s,lo,hi):
        for a,b in zip(lo,hi): s.h.addVar(a,b)
        s.nv+=len(lo)
    def push(s,st,ix,vl,rh): s.h.addRows(len(rh),np.full(len(rh),-INF),np.asarray(rh,dtype=float),len(ix),np.asarray(st,dtype=np.int32),np.asarray(ix,dtype=np.int32),np.asarray(vl,dtype=float))
    def add(s,rows,slack=None):
        """rows: (tag, idx, val, rhs). Each is divided by its largest coefficient."""
        st=[];ix=[];vl=[];rh=[]
        for tag,i,v,b in rows:
            P=max(map(abs,v)); st.append(len(ix)); ix+=list(map(int,i)); vl+=[q/P for q in v]; rh.append(b/P); s.where.append(len(s.rows)); s.rows.append((tag,P))
            if slack is not None: ix.append(slack); vl.append(-1.0)
        if rows: s.push(st,ix,vl,rh)
    def pool(s,rows):
        from scipy.sparse import csr_matrix
        st=[0];ix=[];vl=[];rh=[]
        for tag,i,v,b in rows: P=max(map(abs,v)); ix+=list(map(int,i)); vl+=[q/P for q in v]; rh.append(b/P); st.append(len(ix)); s.rows.append((tag,P))
        s.C=csr_matrix((np.array(vl),np.array(ix),np.array(st)),shape=(len(rh),s.nv)); s.b=np.array(rh); s.inn=np.zeros(len(rh),bool); s.take([k for k,(t,_) in enumerate(s.rows) if t[0] in 'SCQA'])
    def take(s,K):
        if len(K)==0: return
        A=s.C[K]; s.push(A.indptr[:-1],A.indices,A.data,s.b[K]); s.inn[K]=True; s.where+=list(map(int,K))
    def solve(s,c,rounds=60):
        s.h.changeColsCost(s.nv,np.arange(s.nv,dtype=np.int32),np.asarray(c,dtype=float))
        for r in range(rounds):
            s.h.run(); st=s.h.getModelStatus(); sol=s.h.getSolution(); x=np.array(sol.col_value)
            if s.C is None or st!=highspy.HighsModelStatus.kOptimal: break
            v=s.C@x-s.b; v[s.inn]=-1; K=np.nonzero(v>1e-8)[0]
            if len(K)==0: break
            s.take(K[np.argsort(-v[K])[:150]])
        y=np.zeros(len(s.rows)); np.add.at(y,np.array(s.where,dtype=int),-np.array(sol.row_dual)); return st,x,y,s.h.getInfo().objective_function_value
    def mult(s,y):
        """integer multipliers of the ORIGINAL rows in units 1e-24"""
        return [[int(k),int(round(float(y[k])/s.rows[k][1]*MU))] for k in np.nonzero(y>1e-11)[0] if round(float(y[k])/s.rows[k][1]*MU)>0]
def wts(v): v=np.asarray(v,dtype=float); return [int(a) for a in np.maximum(1,np.rint(Q*v/v.sum()))]
def ent(p): P=sum(p); return sum(a*math.log(a/P) for a in p)
class Prover:
    def __init__(s,W,mod): s.W,s.M=W,mod; s.capH=mod['hull'][W.h]; s.lnH=math.log(s.capH); s.lnC=math.log(mod['cov']); s.lo=np.ones(W.N); s.hi=np.full(W.N,mod['tri'])
    def r_sum(s,k,x): a,m=s.W.sums[k]; p=wts(np.exp(x[m]-x[m].max())); return ['S',k,p],[a]+list(m),[-sum(p)]+p,ent(p)
    def r_prod(s,k,x):
        a,b,c,d,e,f=s.W.prods[k]; u,v=x[c]+x[d],x[e]+x[f]; g=max(u,v); p=wts([math.exp(u-g),math.exp(v-g)]); r={}
        for i,q in ((a,-p[0]-p[1]),(b,-p[0]-p[1]),(c,p[0]),(d,p[0]),(e,p[1]),(f,p[1])): r[i]=r.get(i,0)+q
        r={i:q for i,q in r.items() if q}; return ['P',k,p],list(r),list(r.values()),ent(p)
    def r_fan(s,k,x): f=s.W.fans[k]; p=wts(np.exp(x[f]-x[f].max())); return ['F',k,p],f,p,ent(p)+sum(p)*s.lnH
    def cov_w(s,x):
        h=s.W.h; I=np.array(list(combinations(range(h),3))); t=np.array([s.W.ix[tuple(map(int,q))] for q in I]); d2=np.exp(2*x[t]); w=np.ones(h)/h
        for _ in range(60): q=w[I[:,0]]*w[I[:,1]]*w[I[:,2]]*d2; g=np.zeros(h); np.add.at(g,I.ravel(),np.repeat(q,3)); w=g/g.sum()
        return np.maximum(1,np.rint(w*1000)).astype(int),I,t,d2
    def r_cov(s,x):
        w,I,t,d2=s.cov_w(x); S=float(w.sum())**3; c=np.array([float(w[i])*w[j]*w[k] for i,j,k in I]); v=c*d2; val=math.log(v.sum()/S)-s.lnC; z=v>v.max()*1e-5; t,c,v=t[z],c[z],v[z]; p=wts(v); P=sum(p)
        return val,(['C',[int(a) for a in w],[int(a) for a in t],p],list(map(int,t)),[2*a for a in p],sum(a*(math.log(a/P)-math.log(b/S)) for a,b in zip(p,c))+P*s.lnC)
    def viol(s,x):
        W=s.W; X=x[W.SI]; g=X.max(1); vs=g+np.log(np.exp(X-g[:,None]).sum(1))-x[W.SA]; A=W.PA; u,v=x[A[:,2]]+x[A[:,3]],x[A[:,4]]+x[A[:,5]]; g=np.maximum(u,v); vp=g+np.log(np.exp(u-g)+np.exp(v-g))-x[A[:,0]]-x[A[:,1]]
        return vs,vp,np.array([math.log(np.exp(x[f]).sum())-s.lnH for f in W.fans])
    def log_test(s,rounds=80):
        """min t: every convex log inequality relaxed by t. A positive minimum is a contradiction."""
        N=s.W.N; lp=LP(list(np.log(s.lo))+[0],list(np.log(s.hi))+[10]); c=np.zeros(N+1); c[N]=1; x=np.log((s.lo+np.minimum(s.hi,3*s.lo))/2); ob=0; y=None
        for r in range(rounds):
            vs,vp,vf=s.viol(x); v,row=s.r_cov(x); mx=max(vs.max(),vp.max(),vf.max(),v); new=[f(int(k),x) for z,f in ((vs,s.r_sum),(vp,s.r_prod),(vf,s.r_fan)) for k in np.argsort(-z)[:400] if z[k]>1e-7]+([row] if v>1e-7 else [])
            if not new: break
            lp.add(new,N); st,sol,y,ob=lp.solve(c); x=sol[:N]
            if (ob>2e-3 and r>3) or (mx<3e-5 and ob<1e-9): break
        return ob,x,lp,y
    def build(s,xs,anchor,slack=(0.35,0.2,0.5)):
        """rows of a bounding round at reference points xs; anchor None: logs only, otherwise with signed brackets"""
        N=s.W.N; R=[]; lp=LP(np.log(s.lo),np.log(s.hi)); W=s.W
        for x in xs:
            vs,vp,vf=s.viol(x)
            for v,f,tol in ((vs,s.r_sum,slack[0]),(vp,s.r_prod,slack[1]),(vf,s.r_fan,slack[2])): R+= [f(int(k),x) for k in np.nonzero(v>-tol)[0]]
            R.append(s.r_cov(x)[1])
        if anchor is not None:
            M,B=W.basis(anchor); lp.var([-s.M['tri']]*M,[s.M['tri']]*M); lo,hi=s.lo,s.hi; mid=np.floor((np.rint(lo*E6)+np.rint(hi*E6))/2)/E6; rad=np.maximum(hi-mid,mid-lo)
            def dv(c,ex=()):
                r={}
                for t,q in c:
                    for j,e in B[t].items(): r[N+j]=r.get(N+j,0)+q*e
                for t,q in ex: r[t]=r.get(t,0)+q
                r={i:v for i,v in r.items() if v}; return list(r),list(r.values())
            for t in range(N):
                R.append((['D',t,1],*dv([(t,1)]),hi[t])); R.append((['D',t,-1],*dv([(t,-1)]),-lo[t]))
                for a in sorted({max(1,int(round(float(z)*E6))) for z in [lo[t],mid[t],hi[t]]+[math.exp(x[t]) for x in xs]}): z=a/E6; R.append((['T',t,a],*dv([(t,-1)],[(t,z)]),z*(math.log(z)-1)))
                if hi[t]>lo[t]*(1+1e-7): m=int(round((hi[t]-lo[t])/math.log(hi[t]/lo[t])*E6)); z=m/E6; R.append((['H',t,m],*dv([(t,1)],[(t,-z)]),max(u-z*math.log(u) for u in (lo[t],hi[t]))))
            for k,(a,b,c,d,e,f) in enumerate(W.prods):
                er=rad[a]*rad[b]+rad[c]*rad[d]+rad[e]*rad[f]
                if er>4: continue
                y=mid; cs=[(a,y[b]),(b,y[a]),(c,-y[d]),(d,-y[c]),(e,-y[f]),(f,-y[e])]; v=y[a]*y[b]-y[c]*y[d]-y[e]*y[f]; R.append((['L',k,1],*dv(cs),v+er)); R.append((['L',k,-1],*dv([(t,-q) for t,q in cs]),-v+er))
            for y,w0 in [(y,w0) for y in [mid]+[np.exp(x) for x in xs] for w0 in [None]+s.M.get('w',[])]:
                w,I,t,_=s.cov_w(np.log(y)); w=w if w0 is None else np.array(w0); S=float(w.sum())**3; c=np.array([float(w[i])*w[j]*w[k] for i,j,k in I]); yr=np.rint(y[t]*E6); R.append((['Q',[int(a) for a in w],[int(a) for a in yr]],*dv(list(zip(map(int,t),2*c*yr/E6))),S*s.M['cov']+float((c*yr*yr).sum())/E6**2))
            R.append((['A'],*dv([(t,1) for t in W.fans[0]]),s.capH))
        R=[r for r in R if r[1]]; lp.pool(R); lp.B=None if anchor is None else B; return lp
def realize(W,seed,tries=12):
    from scipy.optimize import minimize
    rg=np.random.default_rng(seed); n=W.n; I=np.array(W.T); best=(-9,None,None)
    def D(p): a,b,c=p[I[:,0]],p[I[:,1]],p[I[:,2]]; return W.sg*((b[:,0]-a[:,0])*(c[:,1]-a[:,1])-(b[:,1]-a[:,1])*(c[:,0]-a[:,0]))
    for _ in range(tries):
        th=np.sort(rg.random(W.h))*2*np.pi; p=np.vstack([np.c_[np.cos(th),np.sin(th)],0.5*rg.normal(size=(n-W.h,2))])
        for be in (20,60,200,800,3000):
            def f(v):
                p=v.reshape(n,2); r=np.hypot(p[:,0],p[:,1]); q=p/np.maximum(1,r)[:,None]; d=D(q)*be; m=d.min(); return -(m-math.log(np.exp(-(d-m)).sum()))/be+((r-1).clip(0)**2).sum()
            p=minimize(f,p.ravel(),method='L-BFGS-B',options=dict(maxiter=300)).x.reshape(n,2)
        q=p/np.maximum(1,np.hypot(p[:,0],p[:,1]))[:,None]; d=D(q); v=d.min()
        if v>best[0]: best=(v,q,d)
    return best
def refine(W,p,it=80):
    """bring a configuration to a local maximum of the least signed determinant: successive linear programs"""
    from scipy.optimize import linprog
    n=W.n; I=np.array(W.T); sg=W.sg; f=lambda p:sg*((p[I[:,1],0]-p[I[:,0],0])*(p[I[:,2],1]-p[I[:,0],1])-(p[I[:,1],1]-p[I[:,0],1])*(p[I[:,2],0]-p[I[:,0],0])); r=0.02; val=f(p).min(); m=len(I); a=np.arange(m)
    for k in range(it):
        J=np.zeros((m,2*n))
        for u,v,w in ((0,1,2),(1,2,0),(2,0,1)): i,j,q=I[:,u],I[:,v],I[:,w]; J[a,2*i]+=p[j,1]-p[q,1]; J[a,2*i+1]+=p[q,0]-p[j,0]
        J*=sg[:,None]; C=np.zeros((n,2*n+1))
        for i in range(n): C[i,2*i:2*i+2]=2*p[i]
        s=linprog(np.r_[np.zeros(2*n),-1],A_ub=np.vstack([np.hstack([-J,np.ones((m,1))]),C]),b_ub=np.r_[f(p),1-(p**2).sum(1)],bounds=[(-r,r)]*(2*n)+[(None,None)],method='highs')
        if s.status!=0: r/=2; continue
        q=p+s.x[:2*n].reshape(n,2); q/=np.maximum(1,np.hypot(q[:,0],q[:,1]))[:,None]; v=f(q).min()
        if v>val: p,val=q,v; r=min(r*1.5,0.05); mu=np.maximum(0,-s.ineqlin.marginals[m:])
        else: r/=2
        if r<1e-12: break
    # multipliers of the contacts with the circle: with these weights the covariance row locks the local maximum
    return val,p,f(p),mu/mu.sum()
G={}
def w_init(n,h,w,mod,lo,hi,xs,anchor,slack):
    from ipm import IPM
    from scipy.sparse import vstack,identity
    W=Word(n,h,w); P=Prover(W,mod); P.lo,P.hi=lo,hi; lp=P.build(xs,anchor,slack); k=lp.nv; N=W.N; G['l']=np.r_[np.log(lo),np.full(k-N,-mod['tri'])]; G['u']=np.r_[np.log(hi),np.full(k-N,mod['tri'])]
    G['S']=IPM(vstack([lp.C,identity(k,format='csr'),-identity(k,format='csr')]).tocsr(),np.r_[lp.b,G['u'],-G['l']]); G['P']=P; G['lp']=lp; G['a']=anchor; G['CT']=lp.C.T.tocsr(); G['v0']=np.clip(np.r_[xs[0],np.zeros(k-N)],G['l'],G['u'])
def w_run(tok):
    """upper bound for +-x_t (logarithms) or +-d_t (brackets) from interior-point multipliers; the residual is charged on the box, as in check.py"""
    P,lp=G['P'],G['lp']; N=P.W.N; t=abs(tok)-1; c=np.zeros(lp.nv); s=1 if tok>0 else -1
    if G['a'] is None: c[t]=s
    else:
        for j,e in lp.B[t].items(): c[N+j]=s*e
    try: v,y,it=G['S'].solve(c,G['v0'])
    except Exception: return tok,'?',None
    R=len(lp.rows); y=y[:R]; val=lambda z:(lambda r:float(z@lp.b+np.maximum(r*G['l'],r*G['u']).sum()))(c-G['CT']@z); b0=val(np.where(y>1e-10,y,0.0)); out=None
    if not np.isfinite(b0): return tok,'?',None
    for thr in (3e-4,1e-4,3e-5,1e-5,3e-6,1e-6,1e-7,1e-8,1e-10):      # the shortest set of multipliers that hardly spoils the bound
        z=np.where(y>thr*max(1.0,y.max()),y,0.0); b=val(z)
        if b<=b0+(2e-4 if G['a'] is None else 4e-4*max(1.0,abs(b0))): out=(b,z); break
    if out is None: out=(b0,np.where(y>1e-10,y,0.0))
    return tok,out[0],lp.mult(out[1])
def bound_round(n,h,w,mod,lo,hi,xs,anchor,toks,jobs,slack=(0.35,0.2,0.5)):
    """returns new lo, hi (rounded outwards to 1e-6 with a margin) and the record of the round"""
    with Pool(jobs,w_init,(n,h,w,mod,lo,hi,xs,anchor,slack)) as p: res=p.map(w_run,toks,chunksize=max(1,len(toks)//(jobs*6)))
    W=Word(n,h,w); P=Prover(W,mod); P.lo,P.hi=lo,hi; rows=[r[0] for r in P.build(xs,anchor,slack).rows]; nl,nh=lo.copy(),hi.copy(); cl=[]; q=0
    for tok,v,m in res:
        if v=='?': q+=1; continue
        t=abs(tok)-1
        if anchor is None: v=math.exp(min(v,3.2)) if tok>0 else math.exp(-max(v,-3.2))
        elif tok<0: v=-v
        # for an infeasible program the multipliers run away: claim only what the contradiction needs
        v=math.ceil((max(v,lo[t]-0.5)+2e-6)*E6) if tok>0 else math.floor((min(v,hi[t]+0.5)-2e-6)*E6)
        if tok>0 and v/E6<nh[t]*(1-1e-3): nh[t]=v/E6; cl.append([tok,v,m])
        if tok<0 and v/E6>nl[t]*(1+1e-3): nl[t]=v/E6; cl.append([tok,v,m])
    used=sorted({k for _,_,m in cl for k,_ in m}); re={k:i for i,k in enumerate(used)}
    return nl,nh,dict(anchor=anchor,rows=[rows[k] for k in used],claims=[[t,v,[[re[k],a] for k,a in m]] for t,v,m in cl]),bool((nl>nh).any()),q
def job(a):
    k,h,w,mod,out=a; f=os.path.join(out,'w%05d'%k); t0=time.time()
    if os.path.exists(f+'.json.gz') or os.path.exists(f+'.open'): return k,'exists'
    W=Word(mod['n'],h,w); P=Prover(W,mod); ob,x,lp,y=P.log_test(); rec=dict(n=mod['n'],h=h,word=w,rounds=[])
    if ob>1e-6:
        m=lp.mult(y); used=[q[0] for q in m]; re={q:i for i,q in enumerate(used)}; rec['rounds'].append(dict(anchor=None,rows=[lp.rows[q][0] for q in used],claims=[[0,0,[[re[q],v] for q,v in m]]]))
        with gzip.open(f+'.tmp','wt') as g: json.dump(rec,g)
        os.replace(f+'.tmp',f+'.json.gz'); st='contradiction in logarithms, t=%.5f, rows %d'%(ob,len(used))
    else:
        v,q,d=realize(W,k); json.dump(dict(k=k,h=h,word=w,x=[float(z) for z in x],real=float(v)),open(f+'.open','w')); st='OPEN, best realisation %.6f of the known value'%(v/mod['delta'])
    return k,'h=%d %s  %.0f s'%(h,st,time.time()-t0)
def model(o): return dict(n=o.n,tri=o.tri,cov=o.cov,delta=o.delta,hull={int(k):float(v) for k,v in (q.split(':') for q in o.hull.split(','))})
def args(a):
    a.add_argument('--n',type=int,default=15); a.add_argument('--hull',default='9:41.299,10:41.961,11:42.455'); a.add_argument('--tri',type=float,default=18.548); a.add_argument('--cov',type=float,default=12.740711121652); a.add_argument('--delta',type=float,default=0.14007904425681422); a.add_argument('--jobs',type=int,default=8)
if __name__=='__main__':
    a=argparse.ArgumentParser(); a.add_argument('words'); a.add_argument('out'); args(a); o=a.parse_args(); mod=model(o); os.makedirs(o.out,exist_ok=True); L=[l.split() for l in open(o.words)]
    with Pool(o.jobs) as p:
        for k,m in p.imap_unordered(job,[(i,int(h),w,mod,o.out) for i,(h,w) in enumerate(L)]): print(k,m,flush=True)
