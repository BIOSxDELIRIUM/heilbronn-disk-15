"""Bridge: builds the rows of a round once and lets bounds.rs (Rust) find the multipliers. Binary: BOUNDS=./build/bounds"""
import math, os, subprocess, tempfile, time, numpy as np
from gen import Word, Prover, E6
def bound_round(n,h,w,mod,lo,hi,xs,anchor,toks,jobs,slack=(0.35,0.2,0.5)):
    t0=time.time(); W=Word(n,h,w); P=Prover(W,mod); P.lo,P.hi=lo,hi; lp=P.build(xs,anchor,slack); k=lp.nv; N=W.N; C=lp.C.tocsr(); l=np.r_[np.log(lo),np.full(k-N,-mod['tri'])]; u=np.r_[np.log(hi),np.full(k-N,mod['tri'])]; v0=np.clip(np.r_[xs[0],np.zeros(k-N)],l,u)
    cp,ci,cv=[0],[],[]
    for tok in toks:
        t=abs(tok)-1; s=1.0 if tok>0 else -1.0
        for j,e in ([(t,1)] if anchor is None else [(N+j,e) for j,e in lp.B[t].items()]): ci.append(j); cv.append(s*e)
        cp.append(len(ci))
    u8=lambda a: np.asarray(a,dtype='<u8').tobytes(); f8=lambda a: np.asarray(a,dtype='<f8').tobytes(); d=tempfile.mkdtemp(prefix='bounds-'); fi,fo=d+'/in',d+'/out'
    with open(fi,'wb') as f:
        for q in (u8([k,C.shape[0],C.nnz,len(toks),len(ci)]),f8([2e-4,0.0] if anchor is None else [0.0,4e-4]),u8(C.indptr),u8(C.indices),f8(C.data),f8(lp.b),f8(l),f8(u),f8(v0),u8(cp),u8(ci),f8(cv)): f.write(q)
    t1=time.time(); print('  matrix %.0f s;'%(t1-t0),subprocess.run([os.environ.get('BOUNDS','./build/bounds'),fi,fo,str(jobs)],check=True,capture_output=True,text=True).stdout.strip(),flush=True)
    D=open(fo,'rb').read(); os.remove(fi); os.remove(fo); os.rmdir(d); p=0; res=[]
    for tok in toks:
        m=int.from_bytes(D[p:p+8],'little'); b=float(np.frombuffer(D,'<f8',1,p+8)[0]); p+=16
        if m==2**64-1: res.append((tok,'?',None)); continue
        ix=np.frombuffer(D,'<u8',m,p); y=np.frombuffer(D,'<f8',m,p+8*m); p+=16*m; z=np.zeros(len(lp.rows)); z[ix.astype(int)]=y; res.append((tok,b,lp.mult(z)))
    rows=[r[0] for r in lp.rows]; nl,nh=lo.copy(),hi.copy(); cl=[]; q=0
    for tok,v,m in res:
        if v=='?': q+=1; continue
        t=abs(tok)-1
        if anchor is None: v=math.exp(min(v,3.2)) if tok>0 else math.exp(-max(v,-3.2))
        elif tok<0: v=-v
        v=max(1,math.ceil((v+2e-6)*E6)) if tok>0 else math.floor((v-2e-6)*E6)
        if tok>0 and v/E6<nh[t]*(1-1e-3): nh[t]=v/E6; cl.append([tok,v,m])
        if tok<0 and v/E6>nl[t]*(1+1e-3): nl[t]=v/E6; cl.append([tok,v,m])
    used=sorted({k for _,_,m in cl for k,_ in m}); re={k:i for i,k in enumerate(used)}
    return nl,nh,dict(anchor=anchor,rows=[rows[k] for k in used],claims=[[t,v,[[re[k],a] for k,a in m]] for t,v,m in cl]),bool((nl>nh).any()),q
