"""Standard IQP samplers. A gate is (integer mask, Fraction of pi)."""
from fractions import Fraction as Q
from functools import lru_cache
from random import SystemRandom


def atan_reciprocal(q, tolerance):
    value, power, k = Q(0), Q(1, q), 0
    while abs(power) / (2*k+1) > tolerance:
        value += power / (2*k+1)
        power /= -q*q
        k += 1
    return value


@lru_cache(maxsize=32)
def pi_approx(tolerance):
    return 16*atan_reciprocal(5, tolerance/32) - 4*atan_reciprocal(239, tolerance/32)


@lru_cache(maxsize=512)
def rotation(angle, eps):
    """Rational unit-circle point within eps of exp(i*pi*angle)."""
    angle %= 2
    quarter_turns = (2*angle + Q(1,2)) // 1
    fraction = angle - Q(quarter_turns, 2)
    tol = eps / 64
    step = 1 << (tol.denominator.bit_length()+1)
    # Round pi here so Taylor powers have bounded denominators.
    a = fraction * Q(int(pi_approx(tol)*step), step)
    sine, cosine = Q(0), Q(0)
    term = Q(1)
    k = 0
    while abs(term) > tol:
        if k % 2:
            sine += term * (-1 if k % 4 == 3 else 1)
        else:
            cosine += term * (-1 if k % 4 == 2 else 1)
        k += 1
        term *= a / k
    t = Q(int(step*sine/(1+cosine)), step)
    c, s = (1-t*t)/(1+t*t), 2*t/(1+t*t)
    for _ in range(quarter_turns % 4):
        c, s = -s, c
    return c, s


def relation_blocks(masks):
    """Partition columns into disjoint relation blocks; supply local kernel bases."""
    parent = list(range(len(masks)))
    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    pivots, relations = {}, []
    for j, mask in enumerate(masks):
        path = 1 << j
        while mask:
            i = mask.bit_length()-1
            if i not in pivots:
                pivots[i] = mask, path
                break
            v, w = pivots[i]
            mask ^= v
            path ^= w
        if not mask:
            relations.append(path)
            bits = path
            while bits:
                bit = bits & -bits
                parent[find(bit.bit_length()-1)] = find(j)
                bits ^= bit
    groups = {}
    for j in range(len(masks)):
        groups.setdefault(find(j), []).append(j)
    local_bases = {key: [] for key in groups}
    for path in relations:
        key = find(path.bit_length()-1)
        local_bases[key].append(sum(1 << i for i,j in enumerate(groups[key]) if path >> j & 1))
    return [(sites,local_bases[key]) for key, sites in groups.items()]


def xor_masks(path, masks):
    out = 0
    while path:
        bit = path & -path
        out ^= masks[bit.bit_length()-1]
        path ^= bit
    return out


def all_relations(basis):
    words = [0]
    for v in basis:
        words += [w ^ v for w in words]
    return words


def accept_probability(path, rotations, relations):
    """Exact probability of acceptance conditional on the path coset."""
    re = im = norm = Q(0)
    for h in relations:
        b = path ^ h
        amplitude = Q(1)
        for i,(c,s) in enumerate(rotations):
            amplitude *= s if b >> i & 1 else c
        phase = bin(b).count("1") % 4
        if phase in (2,3):
            amplitude = -amplitude
        if phase % 2:
            im += amplitude
        else:
            re += amplitude
        norm += amplitude**2
    if not norm:
        return Q(0)
    return (re*re+im*im)/(len(relations)*norm)


def make_sampler(n, gates, K, mode="independent", log_factor=1):
    """Return draw(rng=None) -> integer sample; K is the unary input length.

    Independent mode needs a promised moment bound. Coherent mode enforces
    per-block nullity <= log_factor * ceil(log2(n+m+K+1)) for fixed log_factor.
    A draw uses a bounded number of fair bits even if all rejections fail.
    """
    if n < 1 or K < 2 or mode not in ("independent","coherent") or log_factor < 1:
        raise ValueError("invalid sampler parameters")
    gates = list(gates)
    if any(not isinstance(a,Q) or a.denominator & (a.denominator-1)
           or g < 0 or g.bit_length() > n for g,a in gates):
        raise ValueError("expected n-bit masks and dyadic fractions of pi")
    gates = [(g,a) for g,a in gates if g]  # zero masks give only global phases
    m = len(gates)
    masks = [g for g,_ in gates]
    rotations = [rotation(a,Q(1,128*max(1,m)*K)) for _,a in gates]
    layout = relation_blocks(masks) if mode == "coherent" else [([j],[]) for j in range(m)]
    blocks = []
    calls = 0
    for sites,basis in layout:
        if len(basis) > log_factor*(n+m+K).bit_length():
            raise ValueError("block nullity exceeds the requested polynomial regime")
        words = all_relations(basis)
        attempts = 1 if not basis else len(words)*(8*m*K).bit_length()
        blocks.append(([masks[i] for i in sites],[rotations[i] for i in sites],words,attempts))
        calls += attempts*(len(sites)+1)
    bits = (16*K*max(1,calls)).bit_length()
    resolution = 1 << bits
    def draw(rng=None):
        if rng is None:
            rng = SystemRandom()
        def coin(p):
            return rng.getrandbits(bits) < (p.numerator*resolution)//p.denominator
        out = 0
        for local_masks, rot, words, attempts in blocks:
            for _ in range(attempts):
                path = sum(1 << i for i,(_,s) in enumerate(rot) if coin(s*s))
                if len(words) == 1 or coin(accept_probability(path,rot,words)):
                    out ^= xor_masks(path, local_masks)
                    break
            # Exhaustion uses the zero output for this block.
        return out
    return draw
