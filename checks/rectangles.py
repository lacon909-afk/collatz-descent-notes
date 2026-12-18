"""Numerical checks for RECTANGLES.md. Python 3.9+ with assertions.
The companion pressure.py supplies the rational quadrature and log bounds.
The asymptotic proof and its denominator hypotheses are in the note.
"""
from argparse import ArgumentParser
from collections import defaultdict, Counter
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise SystemExit('run with assertions')
quad = run_path(str(Path(__file__).with_name('pressure.py')))
S = quad['S']
l2,u2,l3,u3 = (F(quad[key], S) for key in ('L','U','M','V'))
tau=F(1,10**6)
xi=F(3,1000)
eta=F(2470991,10**6)
A=F(9,4)


def positive_sum(x, terms=12):
    term=total=F(1)
    for i in range(1,terms+1):
        term=term*x/i
        total+=term
    return total


def rates():
    (lower, upper),_=quad['integrate'](36,eta,A)
    (lower_t, upper_t),_=quad['integrate'](30,(1+xi)*eta,A)
    P,Pt=lower[0],upper_t[1]
    print('P and tilted P, enclosures x10^15',
          quad['show'](P,upper[1],10**15),quad['show'](lower_t[0],Pt,10**15))
    H=((1+xi)*P-Pt)/xi
    assert H>F(54872492055,10**11)
    k0=F(49,100)
    Blo=(k0*l3+100*tau)/250
    Bhi=(k0*u3+100*tau)/250
    G=249*Bhi+530*tau
    # V/n >= (2/3) exp(-10 tau (ln3+ln2) k). The 40 tau below
    # covers BOTH factors of V/n in the lower mixed difference.
    up_gap=248*Blo-u3/2+F(3,5)*l2/25
    low_gap=l3/2-u2/125-252*Bhi
    assert l3>1 and u2+u3<2
    assert min(up_gap,low_gap)>100*tau and low_gap>40*tau
    assert 250*Blo-k0*u3>10*tau*u2
    assert 250*Blo-k0*u3>0
    assert G<F(536796342,10**9)
    assert 2*u3-2*l2<1 and positive_sum(eta/4)>A/(A-1)
    drift=F(1023,2048)*eta
    assert (6**317)*(20**200)<343**200 and 3**200<2**317
    assert positive_sum(drift,9)>F(343,100)
    gain={
        'layer':10*tau*(P+eta/(4*u2)-u3),
        'large advance':10*tau*(3*l2-u3),
        'active':tau/2,
        'empty':k0*P-280*tau,
        'sparse':xi/(1+xi)*(2*k0*H-G),
    }
    assert min(gain.values())>F(4,10**7)
    assert gain['sparse']>F(28536,10**10)
    assert P+eta/(4*u2)-u3/(1+xi)>0
    print('floors x10^15, mixed upper/lower slack, H, ceil G',
          int(10**15*up_gap),int(10**15*low_gap),int(10**15*H),-int((-10**15*G)//1))
    print('individual gain lower floors x10^15',
          {key:int(10**15*v) for key,v in gain.items()})
    # Track the last color and the set of colors used on the reflected levels.
    # bits 1 and 2 mean i in 251-I and i in J. Adjacency is forbidden.
    dp={(0,0):0}
    for _ in range(250):
        new={}
        for (p,used),count in dp.items():
            for side in (0,1,2):
                if p+side==3:
                    continue
                key=(side,used|side)
                new[key]=max(new.get(key,-1),count+bool(side))
        dp=new
    peaks=[max(count for (p,seen),count in dp.items() if seen==u) for u in range(4)]
    assert peaks==[0,250,250,249]
    print('activity maxima neither / one / other / both',peaks)


def path(x,s):
    times=[0]
    ys=[x]
    for i in range(1,s):
        y=3*ys[-1]+1
        e=(y&-y).bit_length()-1
        times.append(times[-1]+e)
        if times[-1]>(3**i).bit_length():
            return None
        ys.append(y>>e)
    return tuple(times),tuple(ys)


def generate(s):
    # Enumerate the entire dyadic modulus, without branching on compositions.
    end=1<<(1+(3**(s-1)).bit_length())
    cls={}
    for x in range(1,end,2):
        p=path(x,s)
        if p is None:
            continue
        dates=p[0]
        V=2<<dates[-1]
        if dates not in cls:
            cls[dates]=[x,0]
        a,count=cls[dates]
        assert 0<a<V and x==a+count*V
        cls[dates][1]+=1
    assert all(n*(2<<w[-1])==end for w,(_,n) in cls.items())
    return cls


def offset(W):
    # W consists of dates including 0 and the end. Compute by summation.
    s=len(W)
    assert W[0]==0
    return sum(3**(s-2-j)<<W[j] for j in range(s-1))


def coordinate(num,r,V):
    # solve 3^r a == num mod V, via a remainder modulo 3^r
    t=3**r
    v=(num+((-num)*pow(V,-1,t)%t)*V)//t
    a=v%V
    assert (a*t-num)%V==0
    return a


def cell(x,L,q,Q):
    return tuple((pow(x,L*d).bit_length()-1)%L for d in (q,Q))


def coverage(n,s,r,cls,q,Q,want):
    # On an overlap the prefix owns the coincident spacing. We check
    # the shorter right word instead of charging it twice.
    J=max(r,s-1-r)
    grids=defaultdict(dict)
    raw=defaultdict(lambda:defaultdict(list))
    joint=defaultdict(set)
    akeys=defaultdict(dict)
    bkeys=defaultdict(dict)
    positive=0
    hit={}
    cuts=sorted({F(1),F(2)}|{F(1<<(3**i).bit_length(),3**i) for i in range(1,s)})
    cells=[]
    for l,z in zip(cuts,cuts[1:]):
        top=tuple((l*3**i//1).bit_length()-1 for i in range(s))
        cells.append((top,z))
    # Track Cartesian products of legal words BEFORE the height constraint.
    cart=defaultdict(lambda:[set(),set(),set(),0])
    for w,(a0,_) in cls.items():
        u,v,T=w[r],w[J],w[-1]
        V=2<<T
        Fw=w[:r+1]
        Gw=tuple(t-u for t in w[r:J+1])
        Rw=tuple(t-v for t in w[J:])
        if s-1-r<r:
            assert w[s-1-r:r+1]==Fw[s-1-r:]
        cf,cg,cr=map(offset,(Fw,Gw,Rw))
        cp=3**(J-r)*cf+(cg<<u)
        assert cp==offset(w[:J+1]) and offset(w)==3**(s-1-J)*cp+(cr<<v)
        a=coordinate(-cf,r,V)
        b=coordinate(-(cr<<v),s-1,V)
        c=coordinate((1<<T)-(cg<<u),J,V)
        assert a0==(a+b+c)%V
        assert akeys[u,T].setdefault(a,Fw)==Fw
        assert bkeys[v,T].setdefault(b,Rw)==Rw
        # Compute the two congruences by enumerating its possible Z values in the half-open
        # height interval from the 3-adic side. No CRT inverse of 3 mod 2.
        M=3**J
        left=cp*pow(2,-v,M)%M
        right=coordinate((1<<(T-v))-cr,s-1-J,V>>v)
        zmin=(n*M+cp+(1<<v)-1)>>v
        zmax=(3*n*M+cp+(1<<v)-1)>>v
        xs=[]
        for z in range(zmin+(left-zmin)%M,zmax,M):
            if z%(V>>v)!=right:
                continue
            x=((z<<v)-cp)//M
            assert x*M+cp==z<<v
            assert n<=x<3*n and x%2==1
            times,ys=path(x,s)
            assert times==w and ys[J]==z
            xs.append(x)
        assert xs==list(range(n+(a0-n)%V,3*n,V))
        positive+=bool(xs)
        for ci,(top,z) in enumerate(cells):
            if any(t>d for t,d in zip(w,top)):
                continue
            box=cart[ci,u,v,T]
            box[0].add(Fw)
            box[1].add(Gw)
            box[2].add(Rw)
            box[3]+=1
            # Loss at the left limit of this right endpoint, each arrival once.
            loss=[((1<<d)-(1<<t))*3**(s-1-i) for i,(d,t) in enumerate(zip(top,w))]
            assert loss[0]==0
            totals=[sum(loss[1:r+1]),sum(loss[r+1:J+1]),sum(loss[J+1:])]
            assert min(totals)>=0 and sum(totals)==sum(loss)
            assert all(1<=z*3**i/(1<<d)<=2 for i,d in enumerate(top))
        for x in xs:
            carry,rem=divmod(x-a-b-c,V)
            assert rem==0 and x not in hit
            hit[x]=w
            row=grids[u,v,T,Gw,carry]
            assert (a,b) not in row
            row[a,b]=x
            raw[u,v,T,Gw][a,b].append((x,carry))
            joint[u,v,T,Fw,Rw].add(cell(x,16,q,Q))
    assert all(len(a)*len(b)*len(c)==t for a,b,c,t in cart.values())
    assert {x:p[0] for x in range(n|1,3*n,2) if (p:=path(x,s))}==hit
    assert not set.intersection(*joint.values())
    count=excluded=exact=0
    for grid in grids.values():
        for points in squares(grid):
            count+=1
            t,ev=measure(points,q,Q)
            excluded+=t
            exact+=ev
    # A deliberately incorrect relaxation with carry chosen per corner.
    control=None
    for key,grid in raw.items():
        for vals in squares(grid):
            for points in product(*vals):
                (a,i),(b,j),(c,k),(d,l)=points
                if i+l!=j+k:
                    assert a+d-b-c==(2<<key[2])*(i+l-j-k)
                    control=(a,b,c,d,i,j,k,l)
                    break
            if control:
                break
        if control:
            break
    answer=(len(cls),positive,len(hit),len(joint),count,excluded)
    print('n,s,r; all/nonempty/atoms/joint/rectangles/coarse; exact, bad lift',
          n,s,r,answer,exact,control,flush=True)
    assert answer==want
    assert excluded<=exact<=count
    assert exact=={(8,3):2,(11,4):8,(11,5):66,(11,3):1,(10,4):141,(10,5):393}[s,r]
    return hit

def squares(grid):
    # Pick opposite corners in increasing order on both axes.
    keys=sorted(grid)
    for (a,b),(d,e) in combinations(keys,2):
        if a<d and b<e and (a,e) in grid and (d,b) in grid:
            yield grid[a,b],grid[a,e],grid[d,b],grid[d,e]


def measure(points,q,Q):
    a,b,c,d=points
    assert a+d==b+c and a<min(b,c)<=max(b,c)<d
    p=(b-a)*(c-a)
    assert p==b*c-a*d and p>0
    # Mixed difference has negative sign. Bound log(bc/ad) directly by
    # 1-1/x <= log x <= x-1, then a tighter rational log interval.
    assert b*c<4*a*d
    l,u=quad['logpair'](b*c,a*d)
    R=S
    assert l*b*c>=R*p and u*a*d<=R*p
    assert p*Q>0
    coarse=(8*p*Q>d*d*u2 and 2*p*Q<a*a*l2)
    exact=(8*l*Q>R*u2 and 2*u*Q<R*l2)
    assert exact or 8*u*Q<R*l2 or 2*l*Q>R*u2
    if exact:
        assert len({cell(x,16,q,Q)[1] for x in points})>1
    assert not coarse or exact
    return int(coarse),int(exact)


def replay():
    tests=[
        (703,8,3,12,41,(331,143,167,143,21,1)),
        (10087,11,4,53,306,(4072,1313,1492,1139,1187,8)),
        (10087,11,5,53,306,(4072,1313,1492,1313,4741,62)),
        (10087,11,3,53,306,(4072,1313,1492,540,265,1)),
        (10087,10,4,53,306,(1966,1213,1796,1213,4859,127)),
        (10087,10,5,53,306,(1966,1213,1796,1213,9881,339))]
    cache={}
    support={}
    for n,s,r,q,Q,answer in tests:
        if s not in cache:
            cache[s]=generate(s)
        hit=coverage(n,s,r,cache[s],q,Q,answer)
        assert support.setdefault((n,s),hit)==hit
    for n,q,Q in ((703,12,41),(10087,53,306)):
        labels=Counter(x for (a,b),words in support.items() if n==a for x in words)
        for L in (2,16):
            boxes=defaultdict(list)
            for x,v in labels.items():
                boxes[cell(x,L,q,Q)].append(v)
            raw=sum(len(u)*(len(u)-1)//2 for u in boxes.values())
            expanded=sum((sum(u)**2-sum(v*v for v in u))//2 for u in boxes.values())
            assert (raw,expanded)=={(703,2):(3559,3559),(703,16):(87,87),
                         (10087,2):(403209,1352505),(10087,16):(7847,26946)}[n,L]
            print('paired',n,L,raw,expanded)


if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('--part',choices=('all','rates','tables'),default='all')
    args=p.parse_args()
    if args.part!='tables':
        rates()
    if args.part!='rates':
        replay()
