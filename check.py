"""Exhaustive exact checks with rational unit-circle rotations."""
import importlib.util
import itertools
from fractions import Fraction as Q
from pathlib import Path
from random import Random

spec = importlib.util.spec_from_file_location("samplers", Path(__file__).with_name("samplers.py"))
sam = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sam)


def path_distributions(masks, rotations, n):
    size = 1 << n
    real = [Q(0)]*size
    imag = real.copy()
    independent = real.copy()
    for path in range(1 << len(masks)):
        a = Q(1)
        for i,(c,s) in enumerate(rotations):
            a *= s if path >> i & 1 else c
        out = sam.xor_masks(path,masks)
        phase = bin(path).count("1") % 4
        (imag if phase%2 else real)[out] += a*(-1 if phase>=2 else 1)
        independent[out] += a*a
    return [r*r+i*i for r,i in zip(real,imag)], independent


def characters(dist):
    return [sum((-p if bin(s&y).count("1")%2 else p) for y,p in enumerate(dist))
            for s in range(len(dist))]


def kernel_formula(masks, rotations, S):
    active = [j for j,g in enumerate(masks) if bin(g&S).count("1")%2]
    targets = [masks[j] for j in active]
    result = Q(0)
    for h in range(1 << len(active)):
        if sam.xor_masks(h,targets):
            continue
        assert bin(h).count("1")%2 == 0
        term = Q((-1)**(bin(h).count("1")//2))
        for i,j in enumerate(active):
            c,s = rotations[j]
            term *= 2*c*s if h >> i & 1 else c*c-s*s
        result += term
    return result


def examples():
    yield [1,2,3], 2
    yield [1,2,4,7], 3
    yield [1,2,3,4,8,12], 4
    yield [1,2,4,7,8,16,24], 5
    yield [1,2,3,4,5,6,7], 3
    yield [3,5,6,3,9], 4
    rng = Random(271828)
    for _ in range(18):
        yield [rng.randrange(1,16) for _ in range(7)], 4


def check_prefix_resampling(masks, rotations, n):
    # A parity-mask rotation is block diagonal on output pairs y, y xor g.
    prior = [Q(1)] + [Q(0)]*((1<<n)-1)
    for k,g in enumerate(masks,1):
        current,_ = path_distributions(masks[:k], rotations[:k], n)
        reconstructed = [Q(0)]*len(current)
        for y in range(len(current)):
            other = y^g
            if other <= y:
                continue
            mass = prior[y]+prior[other]
            assert mass == current[y]+current[other]
            if mass:
                prob = current[y]/(current[y]+current[other])
                reconstructed[y],reconstructed[other] = mass*prob,mass*(1-prob)
        assert reconstructed == current
        prior = current


def check():
    count = 0
    rational_rot = [(Q(3,5),Q(4,5)),(Q(12,13),Q(-5,13)),(Q(-7,25),Q(24,25))]
    for masks,n in examples():
        rot = list(itertools.islice(itertools.cycle(rational_rot),len(masks)))
        check_prefix_resampling(masks,rot,n)
        exact,ind = path_distributions(masks,rot,n)
        assert sum(exact) == sum(ind) == 1
        chars = characters(exact)
        for S in range(1 << n):
            assert kernel_formula(masks,rot,S) == chars[S]
            count += 1
        independent_block_output = [Q(1)]+[Q(0)]*((1<<n)-1)
        for sites,basis in sam.relation_blocks(masks):
            words = sam.all_relations(basis)
            gg = [masks[j] for j in sites]
            rr = [rot[j] for j in sites]
            q,p = path_distributions(gg,rr,n)
            for path in range(1<<len(sites)):
                y = sam.xor_masks(path,gg)
                acc = sam.accept_probability(path,rr,words)
                assert 0<=acc<=1 and len(words)*acc*p[y] == q[y]
            nxt = [Q(0)]*(1<<n)
            for x,a in enumerate(independent_block_output):
                if a:
                    for y,b in enumerate(q):
                        nxt[x^y] += a*b
            independent_block_output = nxt
        assert independent_block_output == exact
    rng = Random(1234)
    for mode in ("coherent","independent"):
        draw = sam.make_sampler(4, [(1,Q(1,8)),(2,Q(-1,4)),(3,Q(1,2)),(7,Q(0))], 8, mode)
        assert all(0<=draw(rng)<4 for _ in range(80))
        assert sam.make_sampler(3,[(0,Q(1,2)),(3,Q(1,2))],4,mode)(rng)==3
    for length in (4,8,12,16,20):
        d = Q(1,2**(length//2))
        assert max((2**j-1)*d**j for j in range(1,70)) == d
    print("Exact Fourier autocorrelations checked:",count)
    print("All 24 test circuits: proposal, coset acceptance and block convolution verified")
    print("All 24 test circuits: every prefix agrees with the pairwise gate-by-gate update")
    print("Finite-bit samplers exercised in both modes")
    print("Repeated-cycle moment discrepancies checked for 5 lengths and 69 multiplicities")


if __name__ == "__main__":
    check()
