"""Shorten a certificate: rewrite every claim by a vertex of the same linear program (at most as many multipliers as variables), keeping the bound v.
python3 compress.py IN.json.gz OUT.json.gz JOBS      the result must pass check.py"""
import gzip, json, sys, time, numpy as np
from fractions import Fraction as F
from multiprocessing import Pool
import check, highspy
INF=highspy.kHighsInf; cm=dict(n=15,tri=F('18.548'),cov=F('12.740711121652'),hull={9:F('41.299'),10:F('41.961'),11:F('42.455')}); G={}; S,MU,ONE,E=check.S,check.MU,check.ONE,check.E
def exact(tok,mu):
    rows,B,xl,xh,bm=G['x']; t=abs(tok)-1; g=1 if tok>0 else -1; res={}; b=0
    if tok:
        if B is None: res[t]=g*S*MU
        else:
            for j,e in B[t].items(): res[-1-j]=g*e*S*MU
    for k,m in mu:
        c,u=rows[k]; b+=m*u
        for i,a in c.items(): res[i]=res.get(i,0)-m*a
    b*=S
    for i,a in res.items():
        if a: b+=max(a*xl[i],a*xh[i]) if i>=0 else abs(a)*bm
    return b
def good(tok,v,b):
    U=S*MU; B=G['x'][1]
    if tok==0: return b<0
    if B is None: return check.ln(v,E)[0]*U>=b if tok>0 else -check.ln(v,E)[1]*U>=b
    return v*ONE*U>=b*E if tok>0 else -v*ONE*U>=b*E
def one(q):
    tok,v,mu=G['cl'][q]
    if len(mu)<700: return mu
    rows,B,xl,xh,bm=G['x']; n=G['n']; M=G['M']; K=[k for k,_ in mu]; h=highspy.Highs(); h.setOptionValue('output_flag',False); h.setOptionValue('threads',1); h.setOptionValue('primal_feasibility_tolerance',1e-9); h.setOptionValue('dual_feasibility_tolerance',1e-9)
    # rows: one per variable; columns: multipliers y>=0 and the charge p,q>=0 on the box for the residual
    c=np.zeros(n); t=abs(tok)-1; g=1 if tok>0 else -1
    if tok:
        if B is None: c[t]=g
        else:
            for j,e in B[t].items(): c[G['N']+j]=g*e
    for a in c: h.addRow(a,a,0,np.array([],dtype=np.int32),np.array([]))
    lo,hi=G['lo'],G['hi']; cost=[];st=[];ix=[];vl=[]
    for k in K: i,w,b=M[k]; cost.append(b); st.append(len(ix)); ix+=i; vl+=w
    for j in range(n):
        cost.append(hi[j]); st.append(len(ix)); ix.append(j); vl.append(1.0); cost.append(-lo[j]); st.append(len(ix)); ix.append(j); vl.append(-1.0)
    m=len(cost); h.addCols(m,np.array(cost),np.zeros(m),np.full(m,INF),len(ix),np.array(st,dtype=np.int32),np.array(ix,dtype=np.int32),np.array(vl)); h.run(); y=np.array(h.getSolution().col_value)[:len(K)]; out=[[K[i],int(round(float(y[i])/G['P'][K[i]]*MU))] for i in np.nonzero(y>1e-13)[0]]; out=[x for x in out if x[1]>0]
    return out if len(out)<len(mu) and good(tok,v,exact(tok,out)) else mu
def pack(R,lo,hi):
    B=None if R['anchor'] is None else CW.basis(R['anchor'])[1]; rows=[check.row(CW,B,lo,hi,t) for t in R['rows']]; tri=cm['tri']; N=CW.N; G['N']=N; G['n']=n=N+(91 if B else 0); G['x']=(rows,B,[check.ln(a,E)[0] for a in lo],[check.ln(a,E)[1] for a in hi],check.ce(tri.numerator*ONE,tri.denominator)); G['cl']=R['claims']; G['lo']=np.r_[np.log(np.array(lo)/E),np.full(n-N,-18.548)]; G['hi']=np.r_[np.log(np.array(hi)/E),np.full(n-N,18.548)]; M=[];P=[]
    for c,u in rows: s=max(abs(a) for a in c.values())/S; P.append(s); M.append(([i if i>=0 else N-1-i for i in c],[a/S/s for a in c.values()],u/ONE/s))
    G['M'],G['P']=M,P
    with Pool(int(sys.argv[3])) as p: mu=p.map(one,range(len(R['claims'])),chunksize=4)
    a=sum(len(c[2]) for c in R['claims']); z=sum(map(len,mu)); cl=[[c[0],c[1],m] for c,m in zip(R['claims'],mu)]; used=sorted({k for c in cl for k,_ in c[2]}); re={k:i for i,k in enumerate(used)}; print('round: multipliers %d -> %d, rows %d -> %d'%(a,z,len(R['rows']),len(used)),flush=True)
    return dict(anchor=R['anchor'],rows=[R['rows'][k] for k in used],claims=[[a,v,[[re[k],x] for k,x in m]] for a,v,m in cl])
rec=json.load(gzip.open(sys.argv[1],'rt')); CW=check.Word(15,rec['h'],rec['word'],cm); tri=cm['tri']; lo=[E]*CW.N; hi=[check.ce(tri.numerator*E,tri.denominator)]*CW.N; out=[]
for R in rec['rounds']: assert 'split' not in R; Q=pack(R,lo,hi); out.append(Q); dead,c,lo,hi=check.play(CW,cm,[Q],lo,hi)
rec['rounds']=out; rec.pop('x',None); rec.pop('lo',None); rec.pop('hi',None)
with gzip.open(sys.argv[2],'wt') as f: json.dump(rec,f,separators=(',',':'))
dead,c,lo,hi=check.verify(rec,cm); print('EXACT CHECK:','contradiction' if dead else 'box','claims',c)
