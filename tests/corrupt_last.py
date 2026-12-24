"""Corruption of the certificates for the last tables: every copy must be rejected (an error, or no contradiction).
PYTHONPATH=last python3 tests/corrupt_last.py FILE.json.gz COUNT JOBS [SEED]"""
import copy, gzip, json, random, sys, time
from collections import Counter
from fractions import Fraction as F
from multiprocessing import Pool
import check
cm=dict(n=15,tri=F('18.548'),cov=F('12.740711121652'),hull={9:F('41.299'),10:F('41.961'),11:F('42.455')}); E=10**6
REC=json.load(gzip.open(sys.argv[1],'rt')); num=int(sys.argv[2]); J=int(sys.argv[3]); seed=int(sys.argv[4]) if len(sys.argv)>4 else 1; REC=dict(n=REC['n'],h=REC['h'],word=REC['word'],rounds=REC['rounds'])
def verdict(rec):
    try: dead,c,lo,hi=check.verify(rec,cm)
    except (ValueError,KeyError,IndexError,TypeError) as e: return 'error: %s'%e
    return 'CONTRADICTION' if dead else 'a box, no contradiction'
def shallow(k):
    """copy of the record with round k copied shallowly: only that round is changed"""
    r=dict(REC); r['rounds']=list(REC['rounds']); q=r['rounds'][k]; r['rounds'][k]=dict(anchor=q['anchor'],rows=list(q['rows']),claims=list(q['claims'])); return r
def m_tighten(g):      # claim a bound better by one millionth than the one that follows from the multipliers (the exact edge is found by bisection)
    k=g.randrange(len(REC['rounds'])); r=shallow(k); q=r['rounds'][k]; i=g.randrange(len(q['claims'])); t,v,m=q['claims'][i]; W=check.Word(REC['n'],REC['h'],REC['word'],cm); tri=cm['tri']; lo,hi=[E]*W.N,[check.ce(tri.numerator*E,tri.denominator)]*W.N; dead,c,lo,hi=check.play(W,cm,REC['rounds'][:k],lo,hi); one=dict(anchor=q['anchor'],rows=[q['rows'][x] for x,_ in m])
    def ok(z):
        try: check.play(W,cm,[dict(one,claims=[[t,z,[[x,a] for x,(_,a) in enumerate(m)]]])],lo,hi); return True
        except ValueError: return False
    assert ok(v); s=-1 if t>0 else 1; d=1
    while ok(v+s*d) and d<10**12: d*=2
    if d>=10**12: return None
    a,b=d//2 if d>1 else 0,d
    while b-a>1: z=(a+b)//2; a,b=(z,b) if ok(v+s*z) else (a,z)
    q['claims'][i]=[t,v+s*b,m]; return r
def m_drop(g):         # drop the heaviest multiplier
    k=g.randrange(len(REC['rounds'])); r=shallow(k); q=r['rounds'][k]; i=g.randrange(len(q['claims'])); t,v,m=q['claims'][i]; j=max(range(len(m)),key=lambda j:m[j][1]); q['claims'][i]=[t,v,m[:j]+m[j+1:]]; return r
def m_scale(g):        # double a multiplier
    k=g.randrange(len(REC['rounds'])); r=shallow(k); q=r['rounds'][k]; i=g.randrange(len(q['claims'])); t,v,m=q['claims'][i]; j=max(range(len(m)),key=lambda j:m[j][1]); q['claims'][i]=[t,v,m[:j]+[[m[j][0],2*m[j][1]]]+m[j+1:]]; return r
def m_negative(g):     # negative multiplier
    k=g.randrange(len(REC['rounds'])); r=shallow(k); q=r['rounds'][k]; i=g.randrange(len(q['claims'])); t,v,m=q['claims'][i]; j=g.randrange(len(m)); q['claims'][i]=[t,v,m[:j]+[[m[j][0],-m[j][1]]]+m[j+1:]]; return r
def m_rowno(g):        # reference to a row that does not exist
    k=g.randrange(len(REC['rounds'])); r=shallow(k); q=r['rounds'][k]; i=g.randrange(len(q['claims'])); t,v,m=q['claims'][i]; j=g.randrange(len(m)); q['claims'][i]=[t,v,m[:j]+[[g.choice([-1,len(q['rows'])]),m[j][1]]]+m[j+1:]]; return r
def m_othertriple(g):  # attach the claim to another triple
    k=g.randrange(len(REC['rounds'])-1); r=shallow(k); q=r['rounds'][k]; i=g.randrange(len(q['claims'])); t,v,m=q['claims'][i]; z=abs(t)%455+1; q['claims'][i]=[z if t>0 else -z,v,m]; return r
def m_rowswap(g):      # replace the heaviest row by another of the same kind
    k=g.randrange(len(REC['rounds'])); r=shallow(k); q=r['rounds'][k]; i=g.randrange(len(q['claims'])); t,v,m=q['claims'][i]; j=max(m,key=lambda x:x[1])[0]; same=[x for x,row in enumerate(q['rows']) if row[0]==q['rows'][j][0] and x!=j]
    if not same: return None
    q['rows'][j]=q['rows'][g.choice(same)]; return r
def m_minusindex(g):   # negative triple number in a row
    k=g.choice([i for i,q in enumerate(REC['rounds']) if q['anchor'] is not None]); r=shallow(k); q=r['rounds'][k]; J=[x for x,row in enumerate(q['rows']) if row[0] in 'DTH']; j=g.choice(J); row=list(q['rows'][j]); row[1]-=455; q['rows'][j]=row; return r
def m_sign(g):         # one sign of the word changed
    r=dict(REC); w=list(REC['word']); i=g.randrange(455); w[i]='-' if w[i]=='+' else '+'; r['word']=''.join(w); return r
def m_skipround(g):    # drop a round
    k=g.randrange(len(REC['rounds'])); r=dict(REC); r['rounds']=REC['rounds'][:k]+REC['rounds'][k+1:]; return r
def m_nolast(g):       # without the claims of the last round, which give the contradiction
    r=shallow(len(REC['rounds'])-1); q=r['rounds'][-1]; q['claims']=[c for c in q['claims'] if False]; return r
def m_zero(g):         # unsupported contradiction
    k=len(REC['rounds'])-1; r=shallow(k); q=r['rounds'][k]; q['claims']=[[0,0,q['claims'][0][2][:1]]]; return r
def m_split(g):        # a split with one closed half
    t=g.randrange(455); r=dict(REC); L=REC['rounds']; r['rounds']=[dict(split=[t,E+E//2],parts=[L,[]])]; return r
def m_splitout(g):     # a split outside the box: an empty half passed off as the whole
    t=g.randrange(455); r=dict(REC); r['rounds']=[dict(split=[t,E-1],parts=[[],[]])]; return r
M=dict(bound_too_good=m_tighten,main_multiplier_missing=m_drop,multiplier_doubled=m_scale,negative_multiplier=m_negative,no_such_row=m_rowno,another_triple=m_othertriple,row_replaced=m_rowswap,negative_index=m_minusindex,sign_changed=m_sign,round_missing=m_skipround,last_claims_missing=m_nolast,unsupported_zero=m_zero,half_of_a_split=m_split,split_outside_box=m_splitout)
def job(a):
    name,i=a; g=random.Random('%s-%d-%d'%(name,i,seed)); r=M[name](g); return name,i,None if r is None else verdict(r)
if __name__=='__main__':
    t0=time.time(); v=verdict(REC); print('original:',v,'%.1f s'%(time.time()-t0),flush=True); assert v=='CONTRADICTION'
    tot=Counter(); rej=Counter(); why={}; acc=[]
    with Pool(J) as p:
        for name,i,v in p.imap_unordered(job,[(n,i) for i in range(num) for n in M]):
            if v is None: continue
            tot[name]+=1
            if v=='CONTRADICTION': acc.append((name,i))
            else: rej[name]+=1; why.setdefault(name,Counter())[v]+=1
    for n in M: print('%-26s rejected %d of %d   %s'%(n,rej[n],tot[n],dict(why.get(n,{}).most_common(3)) if n in why else ''))
    print('TOTAL',sum(tot.values()),'rejected',sum(rej.values()),'accepted',acc)
