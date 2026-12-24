"""Last step for 15 points in a disk: the only word with a box is that of the known arrangement, and the box lies in the ball of uniqueness. Exact arithmetic.
python3 final15.py BOXES.json reference15.json"""
import json, sys
from fractions import Fraction as F
from itertools import combinations
box=json.load(open(sys.argv[1])); ref=json.load(open(sys.argv[2])); S=F(int(ref['scale'])); T=list(combinations(range(15),3)); assert len(box)==1,'boxes: %d'%len(box); b=box[0]
assert b['h']==ref['h'] and b['word']==ref['word'],'the remaining word is not that of the arrangement'
r=[(F(int(x))/S,F(int(y))/S) for x,y in ref['ref']]; lo=[F(x,10**6) for x in b['lo']]; hi=[F(x,10**6) for x in b['hi']]; ties={tuple(t) for t in ref['ties']}
assert all(l<=x[1] and x[0]<=h for l,x,h in zip(lo,r,hi)),'the arrangement is outside its own box: some bound is wrong'
R=sum(max(x[1]-l,h-x[0])**2 for t,l,x,h in zip(T,lo,r,hi) if ref['anchor'] in t); m=max(h for t,h in zip(T,hi) if t in ties)
print('squared distance to the arrangement at most %.6f (needed < %s); least triangles at most %.6f (needed <= %s)'%(float(R),ref['radius2'],float(m),1+F(ref['slack'])))
assert R<F(ref['radius2']) and m<=1+F(ref['slack']); print('15 POINTS IN A DISK: only the known arrangement remains, up to rotation and reflection')
