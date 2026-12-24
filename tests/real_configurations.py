"""Nothing true is thrown out: real configurations in the disk with least determinant >= delta must be present in the lists of words.
1) the arrangement of 15 points and all its subsets obtained by deleting hull vertices down to 11 points; 2) random walks among feasible configurations of 11, 12, 13 points (double, with a margin).
python3 real_configurations.py LISTS_DIR n15.json SECONDS SEED      lists in least form: glue_again N J vid"""
import json, math, sys, time, numpy as np
from itertools import combinations
D15=0.140079044256817196; TRI=18.548
CAPS={11:{4:28.6,5:34.0,6:37.1,7:38.5,8:37.5,9:36.5,10:35.5},12:{4:28.556,5:33.948,6:37.095,7:38.961,8:39.455,9:38.455,10:37.455,11:36.455},13:{4:28.556,5:33.948,6:37.095,7:39.07,8:39.961,9:40.455,10:39.455,11:38.455},14:{4:28.556,5:33.948,6:37.095,7:39.07,8:40.299,9:40.961,10:41.455,11:40.455},15:{4:28.556,5:33.948,6:37.095,7:39.07,8:40.384,9:41.299,10:41.961,11:42.455}}
W=sys.argv[1]; L={n:set(l.strip() for l in open(W+'/list%d'%n)) for n in (11,12,13,14,15)}; print('words',{n:len(v) for n,v in L.items()})
cr=lambda o,a,b:(a[0]-o[0])*(b[1]-o[1])-(a[1]-o[1])*(b[0]-o[0])
def hull(P):
    I=sorted(range(len(P)),key=lambda i:tuple(P[i])); A=[];B=[]
    for i in I:
        while len(A)>1 and cr(P[A[-2]],P[A[-1]],P[i])<=0: A.pop()
        A.append(i)
    for i in I[::-1]:
        while len(B)>1 and cr(P[B[-2]],P[B[-1]],P[i])<=0: B.pop()
        B.append(i)
    return A[:-1]+B[:-1]
T={n:np.array(list(combinations(range(n),3))) for n in range(11,16)}
def signs(P,o):
    Q=np.asarray(P)[o]; t=T[len(o)]; a,b,c=Q[t[:,0]],Q[t[:,1]],Q[t[:,2]]; return (b[:,0]-a[:,0])*(c[:,1]-a[:,1])-(b[:,1]-a[:,1])*(c[:,0]-a[:,0])
def canon(P):
    H=hull(P); h=len(H); inn=[i for i in range(len(P)) if i not in H]; best=None
    for i in range(h):
        for s in (1,-1):
            o=[H[(i+s*j)%h] for j in range(h)]; r=[]
            for j in inn:
                k=len(r)
                while k and s*cr(P[o[0]],P[j],P[r[k-1]])>0: k-=1
                r.insert(k,j)
            w=((s*signs(P,o+r))<0).tobytes(); best=w if best is None or w<best else best
    return h,'%d %s'%(h,''.join('-' if x else '+' for x in best))
def area2(P): H=hull(P); return sum(P[H[i]][0]*P[H[i-1]][1]*-1+P[H[i-1]][0]*P[H[i]][1] for i in range(len(H)))
R=[(float(x),float(y)) for x,y in json.load(open(sys.argv[2]))['points']]; level={tuple(range(15))}
for n in (15,14,13,12,11):
    miss=0
    for q in level:
        P=[R[i] for i in q]; h,w=canon(P); assert h in CAPS[n] and area2(P)/D15<=CAPS[n][h]+1e-9; miss+=w not in L[n]
    print('arrangement without %d vertices: subsets %d, missing from the list %d'%(15-n,len(level),miss)); assert miss==0
    level={tuple(x for x in q if x!=q[v]) for q in level for v in hull([R[i] for i in q])}
rg=np.random.default_rng(int(sys.argv[4])); t0=time.time(); lim=float(sys.argv[3]); seen={n:set() for n in (11,12,13)}; bad=0; steps={11:0,12:0,13:0}; over={11:0,12:0,13:0}
def mind(P): return np.abs(signs(P,list(range(len(P))))).min()
while time.time()-t0<lim:
    n=int(rg.choice([11,11,12,12,13])); start=rg.random()<0.7
    if start: # start from a subset of the arrangement: delete hull vertices one by one
        q=list(range(15))
        while len(q)>n: H=hull([R[i] for i in q]); q.pop(int(rg.choice(H)))
        P=np.array([R[i] for i in q])
    else: P=rg.normal(size=(n,2)); P/=np.maximum(1,np.hypot(P[:,0],P[:,1])*rg.uniform(0.9,1.3,n))[:,None]
    P=np.asarray(P,float); m=mind(P); amp=0.3; ok=start
    for k in range(0 if start else 20000):                              # raise the least determinant to delta
        i=rg.integers(n); Q=P.copy(); Q[i]+=rg.normal(size=2)*amp; r=math.hypot(*Q[i]); Q[i]/=max(1,r); q=mind(Q)
        if q>=m: P,m=Q,q
        if k%200==199: amp=max(amp*0.93,0.003)
        if m>D15*1.0001: ok=True; break
    if not ok: continue
    for k in range(6000):                               # walk among feasible configurations
        i=rg.integers(n); Q=P.copy(); Q[i]+=rg.normal(size=2)*rg.choice([.3,.1,.03,.01]); Q[i]/=max(1,math.hypot(*Q[i]))
        if mind(Q)<=D15*1.00001: continue
        H=hull(Q); fit=len(H) in CAPS[n] and area2(Q)/D15<=CAPS[n][len(H)]-1e-6
        if not fit:
            over[n]+=1
            if not start: P=Q
            continue
        P=Q; steps[n]+=1
        key=(signs(P,list(range(n)))>0).tobytes()
        if key in seen[n]: continue
        seen[n].add(key); h,w=canon(P)
        if w not in L[n]:
            bad+=1; print('MISSING',n,h,area2(P)/D15,w[:40])
print('feasible steps',steps,'above the hull cap',over,'sign tables tested',{n:len(v) for n,v in seen.items()},'missing',bad); assert bad==0
