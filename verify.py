"""Integer checks for the local identities in the mesh-halving argument.
Run with Python 3.10+ and assertions enabled. No external packages.
The optional --spectra switch additionally uses numpy for a finite test.
"""
import sys
import itertools as it
from collections import Counter

if not __debug__:
    raise SystemExit("Enable assertions")
axes = ((1,0), (-1,0), (0,1), (0,-1))
corners = tuple(it.product((-1,1),repeat=2))
normals = axes+corners

def add(a,b):
    return a[0]+b[0],a[1]+b[1]
def times(m,a):
    return m*a[0],m*a[1]
def dot(a,b):
    return a[0]*b[0]+a[1]*b[1]
def local():
    # Units are half a coarse step. The fixed old vertex is the origin.
    # Enumerate all potentially nonzero off-block entries.
    nodes = set(corners)
    for e,c in it.product(axes,corners):
        nodes.add(add(times(2,e),c))
    assert len(nodes)==12
    sample = nodes | {times(2,v) for v in normals}
    # Include queries for missing fine edge midpoints around incident centres.
    sample |= {add(c,e) for c,e in it.product(corners,axes)}
    assert max(dot(x,d) for x in sample for d in normals)==4
    # Positive integer slacks greater than 2 all agree here.
    lookup={x:tuple(dot(x,d) for d in normals) for x in sample}
    cross,slack = Counter(), Counter()
    for b in it.product((2,4,6),repeat=8):
        inside={x for x,v in lookup.items() if all(u<w for u,w in zip(v,b))}
        for z in nodes&inside:
            # Direct computation of (BD - DE)[0,z]. Sum over old vertices
            # at distance 1, or over centres sharing an edge with z.
            L=sum(times(2,e) in inside and add(z,times(-2,e)) in corners for e in axes)
            R=sum(c in inside and add(z,times(-1,c)) in [times(2,e) for e in axes]
                  for c in corners)
            if z in corners:
                L+=4
                R+=sum(add(z,e) in inside for e in axes)
            assert L>=R,(z,b,L,R)
            cross[L-R]+=1
        # Check row diagonal dominance in 2[4I+2H+(XY+YX)/2-DD*].
        diag=2*(4-sum(c in inside for c in corners))
        off=0
        # A missing centre must use exactly two charges in a saturated
        # row, one to a strictly lower vertex and one to a higher one.
        missing=set(corners)-inside
        charges={c:[] for c in missing}
        for d in normals:
            z=times(2,d)
            if z not in inside:continue
            if d in corners:
                for e in ((d[0],0),(0,d[1])):
                    f=add(d,times(-1,e))
                    if times(2,e) not in inside:
                        centre=add(e,times(-1,f))
                        assert centre in missing
                        charges[centre].append(d[1])
            dd=sum(c in inside and add(c,times(-1,z)) in corners for c in corners)
            xy=sum(times(2,e) in inside and add(d,times(-1,e)) in axes
                   and dot(e,add(d,times(-1,e)))==0 for e in axes)
            data=4*(d in axes)+xy-2*dd
            assert data<=0
            off+=abs(data)
        assert diag>=off,(b,diag,off)
        assert sum(len(v) for v in charges.values())==off
        if diag==off:
            assert all(sorted(v)==[-1,1] for v in charges.values())
        slack[diag-off]+=1
    print("Local configurations:",sum(slack.values()))
    print("BD - DE, histogram over retained centres:",sorted(cross.items()))
    print("Twice the diagonal excess:",sorted(slack.items()))

def spectra():
    import numpy as np
    stats=Counter()
    def matrices(vertices):
        if not vertices:return 0.,None
        pts=np.asarray(vertices)
        graph=(np.abs(pts[:,None,:]-pts[None,:,:]).sum(axis=2)==1).astype(int)
        return np.linalg.eigvalsh(graph)[-1],graph
    for w,h in it.product(range(2,6),repeat=2):
        for a,b,c,d in it.product(range(min(w,h)+1),repeat=4):
            # Cut off the corners LL, LR, UR, UL respectively.
            if max(a+b,c+d)>w or max(a+d,b+c)>h: continue
            def verts(s):
                return [(i,j) for i in range(1,w*s) for j in range(1,h*s)
                        if i+j>s*a and w*s-i+j>s*b and w*s-i+h*s-j>s*c and i+h*s-j>s*d]
            old=verts(1)
            if not old:continue
            pts=verts(2)
            fine,J=matrices(pts)
            coarse,H=matrices(old)
            idx=[k for k,(i,j) in enumerate(pts) if (i+j)%2==0]
            idx.sort(key=lambda k:pts[k][0]%2)
            m=len(old)
            Q=(J@J)[np.ix_(idx,idx)]
            B=Q[:m,:m]
            E=Q[m:,m:]
            D=Q[:m,m:]//2
            assert np.array_equal(B,4*np.eye(m,dtype=int)+H)
            assert np.array_equal(2*D,Q[:m,m:])
            assert np.all(B@D>=D@E)
            assert np.linalg.eigvalsh(B@B-4*D@D.T)[0]>-1e-10
            assert fine*fine<=8+2*coarse+1e-10
            if abs(fine*fine-8-2*coarse)<1e-10:stats['one-step equality']+=1
            if w==h and a+b+c+d==0:
                assert abs(fine*fine-8-2*coarse)<1e-10
                stats['squares']+=1
            stats['polygons']+=1
    print("Floating-point cross-check:",dict(stats))
if __name__ == "__main__":
    local()
    if "--spectra" in sys.argv:spectra()
