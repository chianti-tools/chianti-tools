"""Strict read-only parsers of the supplied Cloudy C25 reference formats.

No interpolation, rate evaluation, excited-state solve, population access,
network, or physical-domain authorization. Raw log values and reduced
quantities are retained in their source units.
"""
from pathlib import Path
import math
import numpy as np


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def records(path):
    """Yield numeric/text tokens, ignoring blank lines and # comments."""
    with Path(path).open(encoding="ascii") as f:
        for line in f:
            t = line.split("#", 1)[0].split()
            if t:
                yield t


def take(it, expected=None):
    try:
        row = next(it)
    except StopIteration as exc:
        raise ValueError("truncated table") from exc
    if expected is not None:
        require(len(row) == expected, "row width")
    return row


def end(it):
    require(next(it, None) is None, "trailing records")


def integer(s):
    return int(s)


def reals(t):
    a = np.array([float(x) for x in t], dtype=np.float64)
    require(np.all(np.isfinite(a)), "nonfinite value")
    return a


def scalar(it, expected=None):
    v = integer(take(it, 1)[0])
    if expected is not None:
        require(v == expected, "header mismatch")
    return v


def read_rr(path, sequence="H"):
    """Return Z-indexed (level log10 alpha, total log10 alpha) and log10 T.

    H sequence resolved n,l order: n increasing, l=0..n-1.
    He sequence retains opaque source indices; no H-like mapping.
    C25 temperature grid last increment is a float literal in source.
    """
    require(sequence in ("H", "He"), "sequence")
    it = iter(records(path))
    header = take(it)
    first = 1 if sequence == "H" else 2
    counts = {z: (820 if z <= 2 else 210) if sequence == "H"
              else (1641 if z == 2 else 421) for z in range(first, 31)}
    want = [130216, counts[first], counts[first+1], 41]
    require(list(map(integer, header[:4])) == want, "RR header")
    logt = np.arange(41, dtype=np.float64) * .25
    # TeRRCoef is double; the source adds a binary32 literal.
    logt[-1] += float(np.float32(.01))
    blocks = {}
    for z, nlevel in counts.items():
        a = np.empty((nlevel+1, 41))
        for i in range(nlevel+1):
            row = take(it, 43)
            require(list(map(integer, row[:2])) == [z-1, i], "RR row identity")
            a[i] = reals(row[2:])
        require(np.all(a < 0), "unexpected RR log10 rate")
        # Use log-relative values for a robust finite level-sum bound.
        frac = np.power(10., a[:-1] - a[-1]).sum(axis=0)
        require(np.all(frac <= 1.000003), "RR total smaller than level sum")
        blocks[z] = (a[:-1], a[-1])
    require(list(map(integer, take(it)[:4])) == want, "RR footer")
    end(it)
    return logt, blocks


def hydrogenic_nl(index):
    """Map a zero-based H-like resolved level index to (n,l)."""
    require(isinstance(index, (int, np.integer)) and index >= 0, "level index")
    n = (math.isqrt(8*int(index)+1)-1)//2+1
    return n, int(index)-n*(n-1)//2


def iter_tpn(path, resolved=False):
    """Read n<=100 reduced A in cm/s, no conversion to physical A."""
    it = iter(records(path))
    scalar(it, 201809271 if resolved else 201809260)
    nmax = scalar(it)
    require(2 <= nmax <= 100, "n max")
    if resolved:
        require(scalar(it) == nmax-1, "lower max")
    for nu in range(2, nmax+1):
        for nl in range(1, nu):
            for lu in range(nu) if resolved else (None,):
                for ll in ((lu-1, lu+1) if resolved else (None,)):
                    if resolved and not 0 <= ll < nl:
                        continue
                    row = take(it, 5 if resolved else 3)
                    key = (nl, ll, nu, lu) if resolved else (nl, nu)
                    require(tuple(map(integer, row[:-1])) == key, "transition order")
                    a = float(row[-1])
                    require(math.isfinite(a) and a >= 0, "invalid reduced A")
                    yield key, a
    end(it)


def iter_pcs(path):
    """Read per-(n,l) blocks of ln(E/E_threshold), ln(sigma Z^2/cm²)."""
    it = iter(records(path))
    scalar(it, 201810020)
    nmax, nodes = scalar(it), scalar(it)
    require(1 <= nmax <= 100 and 2 <= nodes <= 200, "PCS dimensions")
    for n in range(1, nmax+1):
        for l in range(n):
            a = np.empty((nodes, 2))
            for i in range(nodes):
                row = take(it, 4)
                require(tuple(map(integer,row[:2])) == (n,l), "PCS level identity")
                a[i] = reals(row[2:])
            require(a[0,0] >= 0 and np.all(np.diff(a[:,0]) > 0), "PCS energy order")
            yield (n,l), a
    end(it)


def iter_same_shell(path):
    """Z-specific same-shell reduced fine-structure groups, A in s^-1, wavenumber cm^-1."""
    it = iter(records(path))
    scalar(it, 201809281)
    nz, nmax = scalar(it), scalar(it)
    require(1 <= nz <= 36 and 2 <= nmax <= 100, "same shell dimensions")
    for z in range(1,nz+1):
        scalar(it,z)
        for n in range(2,nmax+1):
            for l in range(n-1):
                row=take(it,5)
                require(tuple(map(integer,row[:3])) == (n,l,l+1), "same shell identity")
                a,w=reals(row[3:])
                require(a>=0 and w>=0,"same shell values")
                yield (z,n,l,l+1),a,w
    end(it)


def read_energies(path):
    """H-like level energies in cm^-1 with separate ionization sentinels."""
    it=iter(records(path)); scalar(it,20190102)
    result={}
    for z in range(1,31):
        levels={}
        while True:
            row=take(it,5)
            key=tuple(map(integer,row[:4])); e=float(row[4])
            require(math.isfinite(e) and e>=0,"energy value")
            if key==(-1,-1,-1,-1):
                require(e>0 and levels and all(v<e for v in levels.values()),"ionization threshold")
                result[z]=(levels,e)
                break
            n,l,s,j=key
            require(n>=1 and -1<=l<n and key not in levels,"energy key")
            levels[key]=e
    end(it)
    return result


def read_2s(path):
    it=iter(records(path));scalar(it,20231106);n=scalar(it)
    require(1<=n<=110,"Z limit")
    a=[]
    for z in range(1,n+1):
        row=take(it,2)
        require(integer(row[0])==z,"Z order")
        v=float(row[1]);require(math.isfinite(v) and v>0,"2s energy");a.append(v)
    end(it)
    return np.array(a)


def read_fit(path, kind="rr"):
    """Raw fits only: RR 9 coefficients / photo fit 5 / threshold sigma 1."""
    widths={"rr":9,"photo":5,"threshold":1}
    require(kind in widths,"fit type")
    it=iter(records(path));scalar(it,20061204)
    a=np.array([reals(take(it,widths[kind])) for _ in range(401)])
    end(it)
    if kind=="threshold":
        require(np.all(a>0),"cross section")
    return a


def read_collisions(path):
    """H I Anderson effective collision strengths; no extrapolation."""
    it=iter(records(path));scalar(it,20061204)
    a={}
    while True:
        row=take(it)
        if row==["-1"]:
            break
        require(len(row)==12,"collision width")
        nu,lu,nl,ll=key=tuple(map(integer,row[:4]))
        require(1<=nl<nu<=5 and 0<=lu<nu and 0<=ll<nl and key not in a,"collision key")
        v=reals(row[4:]);require(np.all(v>=0),"collision strength")
        a[key]=v
    end(it)
    return np.array([.5,1,3,5,10,15,20,25]),a


def read_sh95(path, z, case):
    """SH95 tabulated coefficients, erg cm³/s; shell order upper descending.
    No interpolation or density clamp. Separate A/B, never inferred.
    """
    require(1<=z<=8 and case in ("A","B"),"SH95 selector")
    tokens=(v for row in records(path) for v in row)
    def token():
        try:
            return next(tokens)
        except StopIteration as exc:
            raise ValueError("truncated SH95") from exc
    nt,nd=integer(token()),integer(token())
    require(1<=nt<=15 and 1<=nd<=15,"SH95 dimensions")
    ts=[];ds=[];rows=[]; nmax=None
    for ti in range(nt):
        for di in range(nd):
            density=float(token()); zz=integer(token()); temp=float(token())
            cc=token(); origin_index=integer(token()); nn=integer(token())
            require(zz==z and cc==case and 2<=nn<=25,"SH95 header")
            require(math.isfinite(temp) and math.isfinite(density) and temp>0 and density>0,"SH95 axis")
            if nmax is None: nmax=nn
            require(nmax==nn,"SH95 ncut change")
            if di==0: ts.append(temp)
            require(ts[ti]==temp,"SH95 T axis")
            if ti==0: ds.append(density)
            require(ds[di]==density,"SH95 density axis")
            a=reals([token() for _ in range(nn*(nn-1)//2)])
            require(np.all(a>=0),"SH95 coefficient")
            rows.append(a)
    # Cloudy consumes only the line blocks; archive contains one extra
    # scalar per T/density node. Preserve as opaque, not a line or RR total.
    trailer=reals([token() for _ in range(nt*nd)]).reshape(nt,nd)
    require(np.all(trailer>=0),"SH95 trailer")
    end(tokens)
    require(np.all(np.diff(ts)>0) and np.all(np.diff(ds)>0),"SH95 monotonic axes")
    keys=[(nu,nl) for nu in range(nmax,1,-1) for nl in range(1,nu)]
    return np.array(ts),np.array(ds),keys,np.array(rows).reshape(nt,nd,len(keys)),trailer
