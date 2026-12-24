"""Exact derivation of every numerical bound used by run_enumeration.py (integers and fractions only).
Unit: delta, the least determinant of the known arrangement; a competitor has all determinants >= 1 in this unit.
python3 caps.py"""
from fractions import Fraction as F
from math import factorial
from run_enumeration import CAPS, ENUM, TRI, COV
DELTA=F(140079044256817196158986103628,10**30)                       # lower end of the interval proved by last/local_exact.py
at=lambda a,m:sum(F((-1)**k,(2*k+1)*a**(2*k+1)) for k in range(m)); PI=16*at(5,61)-4*at(239,60)      # Machin, upper bound
def P(h):                                                            # twice the area of the regular h-gon in the unit disk; it is the largest h-gon there
    x=2*PI/h; return h*sum((-1)**k*x**(2*k+1)/factorial(2*k+1) for k in range(15))/DELTA            # odd number of terms: from above
CONV11,CONV12,INSIDE8=F('34.5'),F('43.6'),F('22.5')                  # proved by constants.sh: 11 and 12 points in convex position; a triangle with 7 (hence also more) points inside
assert P(3)<F(TRI)/1000<INSIDE8 and F(1,4)/DELTA**2<F(COV)/10**6; print('single determinant %.5f, covariance %.6f'%(P(3),F(1,4)/DELTA**2))
assert P(12)<CONV12; print('no 12 points in convex position: %.4f < %s, so the hull has at most 11 vertices; three hull vertices: %.4f < %s'%(P(12),float(CONV12),P(3),float(INSIDE8)))
U={15:{h:P(h) for h in range(4,12)}}
for n in (15,14,13,12):                                              # deleting a hull vertex which exposes e points: h -> h-1+e, area falls by at least e+1
    U[n-1]={}
    for h in range(4,12): U[n-1][h]=min([P(h)]+[max(U[n][h+1-e]-1-e for e in range(0,h) if h+1-e in U[n])])
for n in (15,14,13,12):
    c=CAPS[n][1]; assert set(c)==set(range(4,12)); assert all(F(c[h],1000)>=U[n][h] for h in c); print('n=%d'%n,{h:'%.4f<=%.3f'%(U[n][h],c[h]/1000) for h in c})
assert all(F(ENUM[h][0],10)>=U[11][h] for h in range(4,11)) and U[11][11]<CONV11; print('n=11',{h:'%.4f<=%.1f'%(U[11][h],ENUM[h][0]/10) for h in ENUM},'hull 11: %.4f < %s'%(U[11][11],float(CONV11)))
print('ALL BOUNDS HOLD')
