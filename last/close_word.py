"""Drive one sign table to a contradiction (or to a small box around a known arrangement): rounds of bounding (kernel bounds.rs), and a split of the box along the widest triple if the rounds stall.
python3 close_word.py START OUT.json.gz THREADS      START: {"h":..,"word":..} or a record with rounds (its bounds are taken from the exact check)"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import gzip, json, math, sys, time, numpy as np
from fractions import Fraction as F
import check
from gen import *
from bounds import bound_round
mod=dict(n=15,tri=18.548,cov=12.740711121652,delta=0.14007904425681720,hull={9:41.299,10:41.961,11:42.455}); cm=dict(n=15,tri=F('18.548'),cov=F('12.740711121652'),hull={9:F('41.299'),10:F('41.961'),11:F('42.455')}); T0=time.time(); jobs=int(sys.argv[3]); rec=json.load(gzip.open(sys.argv[1],'rt') if sys.argv[1].endswith('.gz') or sys.argv[1].endswith('.tmp') else open(sys.argv[1])); h,w,n=rec['h'],rec['word'],15; W=Word(n,h,w); N=W.N; rec=dict(n=n,h=h,word=w,rounds=rec.get('rounds',[])); say=lambda *a:print('[%5.0f s]'%(time.time()-T0),*a,flush=True)
dead,c,lo,hi=check.verify(rec,cm); assert not dead; say('start verified exactly: rounds',len(rec['rounds']),'claims',c,'total log-width %.2f'%sum(math.log(b/a) for a,b in zip(lo,hi))); v,q,dd=realize(W,1,12); v,q,dd,mu=refine(W,q); mod['w']=[[int(max(1,round(x*10**6))) for x in mu[:h]]]; xr=np.log(np.maximum(dd/v,1)); say('contact weights',np.round(mu[:h],4).tolist()); say('best realisation of this table %.6f of the known value'%(v/mod['delta']))
GL={}
def exact_claim(q):
    """exact integer bound from the multipliers: the least v that check.py accepts. None: the claim gives nothing"""
    tok,_,mu=GL['cl'][q]; rows,B,xl,xh,bm,lo,hi=GL['d']; S,MU,ONE=check.S,check.MU,check.ONE; t=abs(tok)-1; g=1 if tok>0 else -1; res={}; b=0
    if B is None: res[t]=g*S*MU
    else:
        for j,e in B[t].items(): res[-1-j]=g*e*S*MU
    for k,m in mu:
        c,u=rows[k]; b+=m*u
        for i,a in c.items(): res[i]=res.get(i,0)-m*a
    b*=S
    for i,a in res.items():
        if a: b+=max(a*xl[i],a*xh[i]) if i>=0 else abs(a)*bm
    U=S*MU
    if B is None:
        z=b/(U*ONE); 
        if tok>0:
            v=max(1,int(math.exp(min(z,4))*E6)-2)
            while check.ln(v,E6)[0]*U<b: v+=1
        else:
            v=int(math.exp(min(-z,4))*E6)+2 if z<0 else 1
            while v>1 and -check.ln(v,E6)[1]*U<b: v-=1
            if -check.ln(v,E6)[1]*U<b: return None
    else: v=-((-b*E6)//(ONE*U)); v=v if tok>0 else -v
    if tok>0: v=max(v,lo[t]-E6//50); return (q,v) if v<hi[t]*(1-5e-4) else None
    v=min(v,hi[t]+E6//50); return (q,v) if v>lo[t]*(1+5e-4) else None
def exact_round(rc,lo,hi):
    """replace floating-point numbers by exact ones; return (round, lo, hi, is it a contradiction)"""
    from multiprocessing import Pool as MP
    B=None if rc['anchor'] is None else CW.basis(rc['anchor'])[1]; rows=[check.row(CW,B,lo,hi,json.loads(json.dumps(t))) for t in rc['rows']]; tri=cm['tri']; GL['cl']=rc['claims']; GL['d']=(rows,B,[check.ln(a,E6)[0] for a in lo],[check.ln(a,E6)[1] for a in hi],check.ce(tri.numerator*check.ONE,tri.denominator),lo,hi)
    with MP(jobs) as p: ok=[x for x in p.map(exact_claim,range(len(rc['claims'])),chunksize=8) if x]
    cl=[[rc['claims'][q][0],v,rc['claims'][q][2]] for q,v in ok]; bad=[c for c in cl if (c[1]>hi[-c[0]-1] if c[0]<0 else c[1]<lo[c[0]-1])]
    if bad: cl=[min(bad,key=lambda c:len(c[2]))]
    used=sorted({k for c in cl for k,_ in c[2]}); re={k:i for i,k in enumerate(used)}; rc=dict(anchor=rc['anchor'],rows=[rc['rows'][k] for k in used],claims=[[a,v,[[re[k],x] for k,x in m]] for a,v,m in cl]); lo,hi=lo[:],hi[:]
    for a,v,_ in cl:
        if a>0: hi[a-1]=min(hi[a-1],v)
        else: lo[-a-1]=max(lo[-a-1],v)
    return rc,lo,hi,bool(bad)
def one_claim_unused(rc,lo,hi):
    best=None
    for tok,z,m in rc['claims']:
        t=abs(tok)-1
        if tok<0 and z>hi[t]+E6//50: y=hi[t]+E6//100
        elif tok>0 and z<lo[t]-E6//50: y=lo[t]-E6//100
        else: continue
        if best is None or len(m)<len(best[2]): best=(tok,y,m)
    if best is None: return None
    used=sorted({k for k,_ in best[2]}); re={k:i for i,k in enumerate(used)}; return dict(anchor=rc['anchor'],rows=[rc['rows'][k] for k in used],claims=[[best[0],best[1],[[re[k],a] for k,a in best[2]]]])
def step(lo,hi,toks,anchor=10):
    L,H=np.array(lo)/E6,np.array(hi)/E6; mid=np.log((L+H)/2); xs=[np.clip(xr,np.log(L),np.log(H))]+([mid] if anchor is not None else []); nl,nh,rc,inf,bad=bound_round(n,h,w,mod,L,H,xs,anchor,toks,jobs); return rc
def near(lo,hi):
    """table of the known arrangement: is the box already in the ball of uniqueness (final15.py checks this exactly)"""
    if v<mod['delta']*(1-1e-9): return False
    d=dd/v; R=sum(max(d[t]-lo[t]/E6,hi[t]/E6-d[t])**2 for t in range(N) if 10 in W.T[t]); m=max(hi[t]/E6 for t in range(N) if dd[t]<v*(1+1e-6)); say('squared distance to the arrangement %.4f, least triangles at most %.4f'%(R,m)); return R<STOP and m<1.45
STOP=float(os.environ.get('STOP','4'))
def close(lo,hi,depth):
    out=[]; name='  '*depth
    if not rec['rounds'] and depth==0:
        rc,lo,hi,bad=exact_round(step(lo,hi,[s*(t+1) for t in range(N) for s in (1,-1)],None),lo,hi); c=len(rc['claims']); out.append(rc); say('logarithmic round: claims %d, rows %d, total log-width %.2f'%(c,len(rc['rows']),sum(math.log(b/a) for a,b in zip(lo,hi))))
        if near(lo,hi): return out
    for r in range(8):
        wd=[(math.log(b/a),t) for t,(a,b) in enumerate(zip(lo,hi))]; g0=sum(x for x,_ in wd); wd.sort(reverse=True)
        if depth:                                                        # cheap first: 24 targets on the widest triples
            rc,_,_,bad=exact_round(step(lo,hi,[s*(t+1) for _,t in wd[:12] for s in (1,-1)]),lo,hi)
            if bad: say(name+'contradiction at once, total log-width %.2f'%g0); return out+[rc]
        rc,l2,h2,bad=exact_round(step(lo,hi,[s*(t+1) for x,t in wd if x>2e-3 for s in (1,-1)]),lo,hi)
        if bad: say(name+'contradiction, total log-width %.2f'%g0); return out+[rc]
        out.append(rc); lo,hi=l2,h2; g=sum(math.log(b/a) for a,b in zip(lo,hi)); say(name+'round %d: %.2f -> %.2f'%(r,g0,g))
        if near(lo,hi): return out
        if g>0.8*g0: break
    t=max(range(N),key=lambda t:hi[t]-lo[t]); v=(lo[t]+hi[t])//2; say(name+'split: triple',W.T[t],'%.4f..%.4f'%(lo[t]/E6,hi[t]/E6)); parts=[]
    for side in (0,1): a,b=list(lo),list(hi); a[t]=v if side else a[t]; b[t]=b[t] if side else v; parts.append(close(a,b,depth+1))
    return out+[dict(split=[t,v],parts=parts)]
CW=check.Word(n,h,w,cm); rec['rounds']+=close(lo,hi,0)
with gzip.open(sys.argv[2],'wt') as f: json.dump(rec,f)
dead,c,l9,h9=check.verify(rec,cm); say('EXACT CHECK:', 'table excluded' if dead else 'box near the arrangement' if near(l9,h9) else 'NO','claims',c,'size',os.path.getsize(sys.argv[2]))
