"""15 points in a disk: the exact part at the arrangement itself. Integers only (intervals with ends in 2^-240).
1) the system: 13 representatives of the least triangles, 3 contacts, stationarity, sum of the weights = 1; one and only one root in a small cube (Krawczyk);
2) all other triangles are strictly larger, the other points strictly inside, the hull has 11 vertices;
3) the bounds used by the search (single determinant, hull, covariance) hold for this delta;
4) the matrix condition: K + rho P'P + (1/s) A' diag(lam) A - eps I is positive definite (interval LDL'), hence uniqueness in a ball.
The argument of item 4 is due to Rhys Chappell, "Rigid cores and free points in the Heilbronn problem for a disk", Lemma 1; here the core is all 15 points.
Why rho*R^2/4 < eps suffices: the difference of two decomposable 2-forms has rank at most 4, so the squared length of its Pluecker defect is at most |D|^4/4."""
import json, sys
from fractions import Fraction as F
from itertools import combinations
B=240; ONE=1<<B
class I:
    __slots__=('a','b')
    def __init__(s,a,b=None): s.a=a; s.b=a if b is None else b; assert s.a<=s.b
    @staticmethod
    def of(x):
        if isinstance(x,I): return x
        x=F(x); n=x.numerator<<B; return I(n//x.denominator,-((-n)//x.denominator))
    def __add__(s,o): o=I.of(o); return I(s.a+o.a,s.b+o.b)
    __radd__=__add__
    def __neg__(s): return I(-s.b,-s.a)
    def __sub__(s,o): return s+(-I.of(o))
    def __rsub__(s,o): return I.of(o)-s
    def __mul__(s,o): o=I.of(o); p=(s.a*o.a,s.a*o.b,s.b*o.a,s.b*o.b); return I(min(p)>>B,-((-max(p))>>B))
    __rmul__=__mul__
    def inv(s): assert s.a>0 or s.b<0; p=[(ONE*ONE)//s.a,-((-ONE*ONE)//s.a),(ONE*ONE)//s.b,-((-ONE*ONE)//s.b)]; return I(min(p),max(p))
    def __truediv__(s,o): return s*I.of(o).inv()
    def pos(s): return s.a>0
    def abs(s): return I(0,max(-s.a,s.b)) if s.a<=0<=s.b else (s if s.a>0 else -s)
    def mag(s): return max(-s.a,s.b)
    def f(s): return (s.a+s.b)/2/ONE
def det(p,q,r): return (q[0]-p[0])*(r[1]-p[1])-(q[1]-p[1])*(r[0]-p[0])
N=15; H=11; PAIR=[(0,6),(1,5),(2,4),(7,10),(8,9),(11,12),(13,14)]; AXIS=3; MIR=[0]*15
for a,b in PAIR: MIR[a],MIR[b]=b,a
MIR[AXIS]=AXIS; WALL=(1,2,7)                                 # representatives of the contacts; mirror images 5,4,10
def points(u):
    p=[None]*N
    for k,(a,b) in enumerate(PAIR): x,y=u[2*k],u[2*k+1]; p[a]=(x,y); p[b]=(x,-y)
    p[AXIS]=(u[14],0*u[14] if not isinstance(u[14],F) else F(0)); return p
def signword(p):
    w=''
    for t in combinations(range(N),3):
        d=det(*(p[i] for i in t)); assert d!=0; w+='+' if d>0 else '-'
    return w
def start(site):
    """canonical labels, axis turned onto the x axis; double precision start"""
    import math
    d=json.load(open(site)); P=[(float(x),float(y)) for x,y in d['points']]; q=[12,11,6,10,0,8,5,7,13,2,3,4,1,14,9]; P=[P[i] for i in q]; th=math.atan2(P[3][1],P[3][0]); c,s=math.cos(-th),math.sin(-th); P=[(c*x-s*y,s*x+c*y) for x,y in P]
    for i in range(N): assert abs(P[i][0]-P[MIR[i]][0])<1e-9 and abs(P[i][1]+P[MIR[i]][1])<1e-9
    u=[]
    for a,b in PAIR: u+=[F(P[a][0]),F(P[a][1])]
    return u+[F(P[3][0])]
class System:
    def __init__(s,u0):
        p=points(u0); D={t:det(*(p[i] for i in t)) for t in combinations(range(N),3)}; m=min(abs(v) for v in D.values()); tie=[t for t in D if abs(D[t])<m*(1+F(1,10**7))]; s.sg={t:1 if D[t]>0 else -1 for t in D}; rep=[]; done=set()
        for t in tie:
            r=tuple(sorted(MIR[i] for i in t)); assert r in tie
            if t not in done: rep.append(t); done|={t,r}
        s.tie,s.rep=tie,rep; assert len(tie)==25 and len(rep)==13
        # quadratic forms in the 15 parameters: value = u' Q u with symmetric rational Q stored as dict (i<=j)->coefficient of u_i u_j
        def var(i):
            if i==AXIS: return [(14,1)],[]
            for k,(a,b) in enumerate(PAIR):
                if i in (a,b): return [(2*k,1)],[(2*k+1,1 if i==a else -1)]
        def bil(A,B,c,r):
            for i,x in A:
                for j,y in B: k=(min(i,j),max(i,j)); r[k]=r.get(k,0)+c*x*y
        s.form=[]
        for t in rep:
            r={}; V=[var(i) for i in t]
            for a,b in ((0,1),(1,2),(2,0)): bil(V[a][0],V[b][1],s.sg[t],r); bil(V[b][0],V[a][1],-s.sg[t],r)
            s.form.append({k:v for k,v in r.items() if v})
        for i in WALL: r={}; V=var(i); bil(V[0],V[0],1,r); bil(V[1],V[1],1,r); s.form.append(r)
        s.nf=len(s.form); s.dim=15+s.nf+1                      # u, multipliers, delta
    def val(s,f,u): return sum((u[i]*u[j]*c for (i,j),c in f.items()),0*u[0])
    def grad(s,f,u):
        g=[0*u[0]]*15
        for (i,j),c in f.items(): g[i]=g[i]+u[j]*c; g[j]=g[j]+u[i]*c
        return g
    def F(s,z):
        u,l,d=z[:15],z[15:15+s.nf],z[-1]; q=len(s.rep); r=[s.val(f,u)-(d if k<q else 1) for k,f in enumerate(s.form)]; G=[s.grad(f,u) for f in s.form]
        r+= [sum((G[k][i]*l[k]*(1 if k<q else -1) for k in range(s.nf)),0*u[0]) for i in range(15)]; r.append(sum(l[:q],0*u[0])-1); return r
    def J(s,z):
        u,l=z[:15],z[15:15+s.nf]; q=len(s.rep); O=0*u[0]; n=s.dim; G=[s.grad(f,u) for f in s.form]; M=[g+[O]*s.nf+[O-(1 if k<q else 0)] for k,g in enumerate(G)]
        for i in range(15):
            row=[O]*n
            for k,f in enumerate(s.form):
                e=1 if k<q else -1; row[15+k]=G[k][i]*e
                for (a,b),c in f.items():
                    if a==i: row[b]=row[b]+l[k]*(c*e)
                    if b==i: row[a]=row[a]+l[k]*(c*e)
            M.append(row)
        M.append([O]*15+[O+1]*q+[O]*(s.nf-q)+[O]); return M
def rnd(x,d=70): return F(round(x*10**d),10**d)
def inverse(A,d=60):
    n=len(A); M=[[F(x) for x in r]+[F(int(i==j)) for j in range(n)] for i,r in enumerate(A)]
    for j in range(n):
        k=max(range(j,n),key=lambda k:abs(M[k][j])); M[j],M[k]=M[k],M[j]; b=M[j][j]; M[j]=[rnd(v/b,90) for v in M[j]]
        for k in range(n):
            if k!=j and M[k][j]: c=M[k][j]; M[k]=[rnd(x-c*y,90) for x,y in zip(M[k],M[j])]
    return [[rnd(v,d) for v in r[n:]] for r in M]
def isolate(S,u0):
    # least squares start for multipliers through the linear system, then Newton in rationals
    z=u0+[F(1,20)]*S.nf+[F(14007904425681422,10**17)]
    for it in range(12):
        A=inverse(S.J(z)); r=S.F(z); st=[sum(a*b for a,b in zip(row,r)) for row in A]; z=[rnd(x-y) for x,y in zip(z,st)]; e=max(abs(v) for v in st)
        if e<F(1,10**60): break
    A=inverse(S.J(z)); rad=F(1,10**45); X=[I.of(v)+I.of(rad)*I(-ONE,ONE) for v in z]; f=S.F([I.of(v) for v in z]); JX=S.J(X); worst=0
    # Krawczyk operator maps the cube strictly into itself: one and only one root there
    for i in range(S.dim):
        c=sum((I.of(A[i][k])*f[k] for k in range(S.dim)),I(0)); t=-c
        for j in range(S.dim): m=I.of(int(i==j))-sum((I.of(A[i][k])*JX[k][j] for k in range(S.dim)),I(0)); t=t+m*(X[j]-z[j])
        assert t.mag()<I.of(rad).a; worst=max(worst,t.mag())
    return z,X,worst/ONE
def ldl(M):
    n=len(M)
    for j in range(n):
        d=M[j][j]; assert d.pos(),'pivot %d'%j; q=[M[i][j]/d for i in range(j+1,n)]
        for i in range(j+1,n):
            for k in range(j+1,i+1): M[i][k]=M[i][k]-q[i-j-1]*M[k][j]
    return min(M[j][j].a for j in range(n))/ONE
def sin_hi(x): return sum((-1)**k*x**(2*k+1)/fact(2*k+1) for k in range(15))      # odd number of terms: upper bound for 0<=x<=2.1
def fact(n): r=1; [r:=r*i for i in range(2,n+1)]; return r
def pi_bounds():
    at=lambda a,m:sum(F((-1)**k,(2*k+1)*a**(2*k+1)) for k in range(m)); lo=16*at(5,60)-4*at(239,61); hi=16*at(5,61)-4*at(239,60); return lo,hi
CAPS=dict(tri=F('18.548'),cov=F('12.740711121652'),hull={9:F('41.299'),10:F('41.961'),11:F('42.455')},
 low={5:F('33.948'),6:F('37.095'),7:F('39.070')},deg8=F('40.7098'),conv12=F('44.7'))
def main(site,anchor=10,slack=F(1,2),rho=F(1,800),eps=F(1,370),radius2=F('8.6')):   # anything below 4*eps/rho = 8.648 is allowed
    u0=start(site); S=System(u0); z,X,w=isolate(S,u0); u,l,d=X[:15],X[15:15+S.nf],X[-1]; q=len(S.rep); print('one and only one root in the cube of half-width 1e-45')
    dl,dh=d.a,d.b; print('delta in [%s, %s]'%(str(dl*10**36//ONE),str(-((-dh*10**36)//ONE))),'* 1e-36'); assert all(v.pos() for v in l); print('multipliers positive, the least is %.6f'%min(v.f() for v in l)); p=points(u); tie=set(S.tie); nx=None
    for t in combinations(range(N),3):
        D=det(*(p[i] for i in t))*S.sg[t]; assert D.pos()
        if t not in tie: e=D-d; assert e.pos(); r=(D/d).a/ONE; nx=r if nx is None else min(nx,r)
    wall=set(WALL)|{MIR[i] for i in WALL}
    for i in range(N):
        if i not in wall: assert (1-(p[i][0]*p[i][0]+p[i][1]*p[i][1])).pos()
    for i in range(H):
        for k in range(N):
            if k not in (i,(i+1)%H): assert det(p[i],p[(i+1)%H],p[k]).pos()
    print('25 least triangles, the next one is larger by a factor %.6f, 6 contacts, hull 11'%nx)
    # caps used by the search, with delta replaced by its lower end
    D0=F(dl,ONE); pl,ph=pi_bounds(); assert pl<ph and ph-pl<F(1,10**60); poly=lambda h:h*sin_hi(2*ph/h)/D0; assert 3*sin_hi(ph/3)/D0<CAPS['tri'] and F(1,4)/D0**2<CAPS['cov']
    for h,c in {**CAPS['hull'],**CAPS['low'],8:CAPS['deg8'],12:CAPS['conv12'],13:CAPS['conv12'],14:CAPS['conv12'],15:CAPS['conv12']}.items(): assert poly(h)<c,(h,float(poly(h)))
    print('bounds used by the search hold: determinant %.5f<18.548, covariance %.9f, polygons'%(float(3*sin_hi(ph/3)/D0),float(F(1,4)/D0**2)),{h:round(float(poly(h)),4) for h in range(5,13)})
    # full weights
    al={t:I(0) for t in S.tie}
    for t,a in zip(S.rep,l): r=tuple(sorted(MIR[i] for i in t)); 
    for t,a in zip(S.rep,l):
        r=tuple(sorted(MIR[i] for i in t))
        if r==t: al[t]=a
        else: al[t]=al[r]=a/2
    wt=[I(0)]*N
    for i,b in zip(WALL,l[q:]): wt[i]=wt[MIR[i]]=b/(2*d)
    e=sum(wt,I(0)); assert e.a<=ONE<=e.b
    oth=[i for i in range(N) if i!=anchor]; pr={c:i for i,c in enumerate(combinations(oth,2))}; M=len(pr); zz=[det(p[anchor],p[i],p[j])/d for i,j in pr]
    def line(t):
        r={}
        for a,b in ((t[0],t[1]),(t[1],t[2]),(t[2],t[0])):
            if anchor not in (a,b): r[pr[min(a,b),max(a,b)]]=S.sg[t]*(1 if a<b else -1)
        return r
    Z=I(0); K=[[Z]*M for _ in range(M)]
    def outer(r,c):
        for i,x in r.items():
            for j,y in r.items(): K[i][j]=K[i][j]+c*(x*y)
    for t in combinations([i for i in range(N) if i in wall],3): outer(line(t),wt[t[0]]*wt[t[1]]*wt[t[2]])
    lam={t:a/(2*d*d) for t,a in al.items()}; r=[2*sum((K[i][j]*zz[j] for j in range(M)),Z) for i in range(M)]
    for t,a in lam.items():
        for i,x in line(t).items(): r[i]=r[i]-a*x
    n2=sum((x*x for x in zz),Z); chk=list(r)
    for a,b,c,e in combinations(oth,4):
        T=[(pr[a,b],pr[c,e],1),(pr[a,c],pr[b,e],-1),(pr[a,e],pr[b,c],1)]; g={}
        for i,j,s in T: g[i]=zz[j]*s; g[j]=zz[i]*s
        gm=sum((v*r[i] for i,v in g.items()),Z)/n2
        for i,j,s in T: K[i][j]=K[i][j]-gm*F(s,2); K[j][i]=K[j][i]-gm*F(s,2)
        for i,v in g.items(): chk[i]=chk[i]-v*gm
        for i,x in g.items():
            for j,y in g.items(): K[i][j]=K[i][j]+x*y*rho
    assert all(c.a<=0<=c.b for c in chk); print('stationarity in brackets: the residual contains zero, width %.1e'%max((c.b-c.a)/ONE for c in chk))
    for t,a in lam.items(): outer(line(t),a/slack)
    for i in range(M): K[i][i]=K[i][i]-eps
    print('the matrix %dx%d is positive definite, least pivot %.6f'%(M,M,ldl(K))); assert rho*radius2/4<eps; print('UNIQUENESS: in the ball of squared radius %s, slack of the least triangles %s, anchor %d'%(radius2,slack,anchor))
    w=''.join('+' if S.sg[t]>0 else '-' for t in combinations(range(N),3)); ref=[(det(*(p[i] for i in t))*S.sg[t]/d) for t in combinations(range(N),3)]
    json.dump(dict(word=w,h=H,anchor=anchor,slack=str(slack),radius2=str(radius2),ties=[list(t) for t in S.tie],ref=[[str(x.a),str(x.b)] for x in ref],scale=str(ONE)),open(sys.argv[2],'w')); print('word and reference values written')
if __name__=='__main__': main(sys.argv[1])
