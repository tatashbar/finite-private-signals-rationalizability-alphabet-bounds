#!/usr/bin/env python3
"""Exact arithmetic checks of the constructions in Sections 3, 4 and 5 (program of the original text).

Standard library only (fractions). It checks the label laws and funding identities of
the fixed-game construction (Theorem 2) for L = 2, 5, 8, 30, 100 and, for L <= 8,
iterates the least and greatest best responses; the prior of the partially correlated
example and the loss 1/(18 K^2) of equal bins (Theorem 3); the rational endpoints of
the three-state reference chart (Theorem 4(2)); the second-order agreement of the
symmetric splitting; and two scalar inequalities on grids. It checks instances only:
no lower bound is tested.
"""
from fractions import Fraction as F

def check_icr(L):
    """Verify exact labels, and directly iterate ICR for short schedules."""
    e, debt = F(2, 3)**L, F(3, 4)**L
    low = L + 2
    n = L + 3
    init = [F(2, 3)**(L-l) for l in range(L+1)]
    tail = [F(3, 4)**l for l in range(L+1)]
    leader = [init[0]]+[init[l]-init[l-1] for l in range(1,L+1)]+[F(0)]*2
    follower = [F(0)]+[tail[l-1]-tail[l] for l in range(1,L+1)]+[debt,F(0)]
    good = [e/F(L+2)]*(L+2)+[1-2*e]
    good[0] += e
    dormant = [F(0)]*(n-1)+[F(1)]
    debtor = dormant.copy()
    debtor[-1], debtor[-2] = 1-debt,debt
    laws = [(F(1,5),leader,follower,((-1,0),(0,2))),
            (F(1,5),follower,leader,((0,2),(-1,0))),
            (F(1,5),good,good,((1,1),(1,1))),
            (F(1,5),dormant,dormant,((-2,-2),(-2,-2))),
            (F(1,10),debtor,dormant,((F(-1,2),F(-1,2)),(-1,-1))),
            (F(1,10),dormant,debtor,((-1,-1),(F(-1,2),F(-1,2))))]
    assert all(sum(arr)==1 and all(a>=0 for a in arr) for _,*rest in laws for arr in rest[:2])
    assert good[low]==1-2*e and sum(leader[:-1])==sum(follower[:-1])==1
    for l in range(1,L+1):
        assert -tail[l-1]*(init[l]-init[l-1])+2*init[l-1]*(tail[l-1]-tail[l])==0
    assert 2*debt/F(5)-debt/F(20)==F(7,20)*debt
    assert debt/(2*e)==F(9,8)**L/2
    if L<=8:
        def gain(i,k,b):
            # Unnormalized expected gain against known rival type-action flags.
            return sum(p*ls[i][k]*sum(ls[1-i][z]*ls[2][i][b[z]] for z in range(n))
                       for p,*ls in laws)
        forced = [[0]*n for _ in range(2)]
        possible = [[1]*n for _ in range(2)]
        for _ in range(L+5):
            forced, possible = (
                [[int(gain(i,k,forced[1-i])>0) for k in range(n)] for i in range(2)],
                [[int(gain(i,k,possible[1-i])>=0) for k in range(n)] for i in range(2)])
        assert forced == possible == [[1]*(L+2)+[0]]*2
    return n

def ipcr():
    # Polynomials use ascending powers.
    def integral(poly, a=F(0), b=F(1)):
        return sum(F(c,i+1)*(b**(i+1)-a**(i+1)) for i,c in enumerate(poly))
    q1=(1,-1,-1,1)
    q2=(0,1,-2,1)
    assert integral(q1)==F(5,12) and integral(q2)==F(1,12)
    N = 1 + integral(q1)+integral(q2)
    assert N==F(3,2)
    assert [F(1,2)/N,F(1,2)/N,integral(q1)/N,integral(q2)/N]==[F(1,3),F(1,3),F(5,18),F(1,18)]
    assert tuple(a-b for a,b in zip(q1,q2))==(1,-2,1,0)
    for K in (1,2,3,8,32):
        uniform = F(0)
        for j in range(K):
            a,b=F(j,K),F(j+1,K)
            m=(a+b)/2
            uniform += integral((m*m,-2*m,1),a,b)
            # There is a type at the interior bin midpoint with positive loss.
            best = sum(F(2,K)*max(F(0), F(2*l+1,2*K)-m) for l in range(K))
            assert best < (1-m)**2
        assert uniform/N==F(1,18*K*K)
    return N

def opposed_boundary():
    s=F(1,10000)
    a1,a2,b1,b2,d1,d2=3*s/4,3*s/32,F(7,2),F(127,128),F(7,8),F(127,128)
    u,v=b1*s/(4*b1),b2*s/(32*b2)
    assert (b2/d2,b1/d1)==(1,4)
    start=(a1+u,a2+v)
    def pure1(UV, attenuation):
        U,V=UV
        return attenuation*U,V+(1-attenuation)*U
    p=pure1(start,F(3,4))
    assert p==(3*s/4,3*s/8) and p[0]/p[1]==2
    q=tuple(8*x for x in p)
    assert q==(6*s,3*s)
    end=pure1(q,F(1,12))
    assert end==(s/2,17*s/2) and sum(end)/sum(start)==8
    assert F(4,3)*8*12 == 128 and (1-d2,1-d1)==(F(1,128),F(1,8))
    y2=(end[0]/(1-d2)-a1)/b1
    y1=(end[1]/(1-d1)-a2)/b2
    assert 0<y1<1 and 0<y2<1
    assert (a1+b1*y2,a2+b2*y1)==(64*s,68*s)
    assert F(3)*2/(4+2)==1
    return y1,y2

def strang():
    # Check coefficients of exp(tA/2) exp(tB) exp(tA/2) against exp(t(A+B)).
    I=(F(1),F(0),F(0),F(1))
    A=(F(-1),F(0),F(1),F(0))
    B=(F(0),F(4),F(0),F(-1))
    def add(a,b): return tuple(x+y for x,y in zip(a,b))
    def scale(a,t): return tuple(t*x for x in a)
    def prod(a,b):
        return tuple(sum(a[i*2+k]*b[k*2+j] for k in range(2))
                     for i in range(2) for j in range(2))
    def ep(a): return (I,a,scale(prod(a,a),F(1,2)),scale(prod(prod(a,a),a),F(1,6)))
    def mul(a,b):
        state=[(F(0),)*4 for _ in range(4)]
        for d in range(4):
            for j in range(d+1):
                state[d]=add(state[d],prod(a[j],b[d-j]))
        return tuple(state)
    h=ep(scale(A,F(1,2)))
    symmetric=mul(mul(h,ep(B)),h)
    assert symmetric[:3]==ep(add(A,B))[:3]
    assert symmetric[3]!=ep(add(A,B))[3]

def four_color_and_ring():
    # Exact checks of the two-state scalar contribution and ring curvature scale.
    for q in (F(1,9),F(1,2),F(2),F(5)):
        for k in (F(1,1000),F(2,5),F(7,4)):
            for t in (F(0),F(1,3),F(1)):
                pair=(1/(q+k*t), k*t/(q*(q+k*t)))
                assert sum(pair)==1/q
                assert 1/(q+k)<=pair[0]<=1/q
    for B in (F(0),F(1,1000),F(3,4)):
        for D in (F(1,1000000),F(1,4),F(1)):
            for f,d,g in ((F(1),F(1),F(1)),(F(2,3),F(2),F(1,2))):
                h=B+D
                curvature=2*B*D*f/d**2+2*g*D*D*f*f/d**3
                assert curvature>=min(2*f/d**2,2*g*f*f/d**3)*D*h>0

if __name__=="__main__":
    print("Fixed-game construction, labels per player for L = 2, 5, 8, 30, 100 (ICR iterated for L <= 8):",[check_icr(L) for L in (2,5,8,30,100)])
    print("IPCR raw normalization:",ipcr(),"; equal-bin loss 1/(18 K^2) checked for K in 1, 2, 3, 8, 32 (optimality not checked)")
    y1,y2=opposed_boundary()
    print("Rational three-state costly adoption targets (growth factor 8 of the simultaneous step entered, not derived):",str(y1),str(y2))
    strang()
    print("Symmetric step coefficients agree through second order.")
    four_color_and_ring()
    print("Four-color scalar identities and scaled inverse-affine curvature checks passed.")
