"""Independent Hadamard-diagonal-Hadamard check of all parities."""
from fractions import Fraction
from itertools import combinations
from math import expm1, pi, sin
from random import Random

import numpy as np
from samplers import make_sampler, rotation


def hadamard(values):
    out = values.copy()
    span = 1
    while span < len(out):
        rows = out.reshape(-1,2*span)
        left = rows[:,:span].copy()
        right = rows[:,span:].copy()
        rows[:,:span] = left+right
        rows[:,span:] = left-right
        span *= 2
    return out


def moments(n, masks, angles):
    size = 1 << n
    signs = np.array([[(-1)**((j&g).bit_count()%2) for j in range(size)] for g in masks])
    if not masks:
        return np.ones(size),np.ones(size)
    waves = hadamard(np.exp(1j*np.array(angles) @ signs))/size
    output = abs(waves)**2
    assert abs(sum(output)-1) < 1e-12
    classical = np.prod(np.where(signs < 0, np.cos(2*np.array(angles))[:,None], 1),axis=0)
    return hadamard(output), classical


def xor(seq):
    v = 0
    for x in seq:
        v ^= x
    return v


def even_circuit(masks):
    minimal = []
    for length in range(1,len(masks)+1):
        for subset in combinations(masks,length):
            b = frozenset(subset)
            if xor(subset)==0 and not any(h <= b for h in minimal):
                if length%2==0:
                    return b
                minimal.append(b)
    return set()


def check():
    rng = Random(932)
    exact_classes = fails = 0
    for maskset in range(1<<7):
        masks = [i+1 for i in range(7) if maskset>>i&1]
        cycle = even_circuit(masks)
        if cycle:
            angles = [pi/4 if g in cycle else 0 for g in masks]
            q,p = moments(3,masks,angles)
            assert abs(np.max(abs(q-p))-1)<1e-13
            fails += 1
        else:
            for _ in range(4):
                angles = [pi*rng.randint(-8,8)/16 for g in masks]
                q,p = moments(3,masks,angles)
                assert np.max(abs(q-p))<1e-13
            exact_classes += 1
    print(f"All 128 simple three-bit mask sets: {exact_classes} exact classes, {fails} unit-error witnesses")
    edges = [(i,(i+1)%5) for i in range(5)] + [(i,5+i) for i in range(5)]
    edges += [(5+i,5+(i+2)%5) for i in range(5)]
    masks = [(1<<i)^(1<<j) for i,j in edges]
    # The Petersen graph has no cycles of length 3 or 4.
    zero_lengths = [k for k in range(3,7) if any(xor(z)==0 for z in combinations(masks,k))]
    assert zero_lengths == [5,6]
    theta = pi/64
    q,p = moments(10,masks,[theta]*len(masks))
    r = 2*sin(2*theta)
    graph_bound = expm1(10*3*r**6/(2*6*2*(1-r)))
    error = np.max(abs(q-p))
    assert 0<error<graph_bound
    print(f"Petersen circuit: 1024 parity errors, largest {error:.10f}, graph bound {graph_bound:.10f}")
    for ell in (4,8,12):
        masks = [(1<<i)^(1<<((i+1)%ell)) for i in range(ell)]
        q,p = moments(ell,masks,[pi/8]*ell)
        delta = 2**(-ell/2)
        assert abs(np.max(abs(q-p))-delta)<1e-13
    for exponent in (0,1,7,32,128,256):
        for k in (-19, 0, 1, (1<<exponent)-1):
            angle = Fraction(k,1<<exponent)
            eps = Fraction(1,1<<35)
            c,sn = rotation(angle,eps)
            assert c*c+sn*sn == 1
            assert abs(complex(c,sn)-np.exp(1j*pi*float(angle%2))) < eps
    masks = [1,2,4,7]
    fractions = [Fraction(1,8)]*4
    q,_ = moments(3,masks,[pi*float(a) for a in fractions])
    draw = make_sampler(3,list(zip(masks,fractions)),8,"coherent")
    rng = Random(9348)
    counts = np.bincount([draw(rng) for _ in range(1200)],minlength=8)/1200
    assert max(abs(hadamard(counts)-q)) < 0.10
    print("Rational rotations: 24 comparisons up to denominator 2^256")
    print("Coherent draw routine: all eight empirical moments within 0.10 over 1200 fixed-seed draws")
    blocks = 65536
    delta = Fraction(1,16)
    print(f"{blocks} disjoint 8-cycles: maximum moment error {delta}, certified TV distance >= {1-8/(blocks*delta**2)}")


if __name__ == "__main__":
    check()
