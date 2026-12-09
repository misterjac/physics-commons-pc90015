# A circuit-only sampler for simultaneous IQP parity moments

Let G be the binary n by m matrix of gate masks g_j. Zero masks supply only global phases and may be dropped. Write R=ker G. All binary inner products and sums of masks are over GF(2). The sampler draws independent b_j with probabilities sin² θ_j and returns Gb. Call its law P. It uses no measurements or supplied moment list. The following conditions specify when it works, and when its independence assumption must fail. A second sampler can retain interference exactly in small relation spaces.

## A necessary and sufficient condition for all-angle equality

For S let A be the gate indices with S·g_j=1. The IQP parity moment is the uniform average over x of the phase difference between x and x+S. Expanding exp(2i θ_j (−1)^(x·g_j)) and averaging each character gives

    μ_Q(S) = Σ_{h∈R, supp h⊆A} (−1)^(|h|/2)
             ∏_{j∈h} sin(2θ_j) ∏_{j∈A outside h} cos(2θ_j).           (1)

Here |h| is even since 0=S·Gh=|h| mod 2. Reversing the sign convention for the phase difference gives the same real sum. The term h=0 equals μ_P(S) by independence. This is the weighted, unequal-angle version of the established X-program character and binary-code expansion. [Shepherd and Bremner](https://arxiv.org/abs/0809.0847) · [Shepherd](https://arxiv.org/abs/1005.1744)

A circuit of the binary mask matroid means an inclusion-minimal nonempty dependent set of columns. P matches Q for all parities and **every** dyadic angle assignment on this fixed list if and only if there is no even-cardinality matroid circuit. In fact if the active columns are dependent they contain a circuit, necessarily even by the argument above, and if they are independent only h=0 survives. Conversely, for an even circuit D the system S·g_j=1, j∈D, is consistent. Its only nonzero dependency is the full even set. Assign θ_j=π/4 on D and zero elsewhere. For this S the empty term vanishes, and the sole surviving term h=D gives moment ±1. The independent sampler gives zero. This statement concerns this particular sampler. For example Clifford-angle circuits also admit stabilizer simulation. At all-angle equality, Fourier inversion even gives P=Q.

## A uniform error certificate beyond equality

Let w_j=|sin(2θ_j)|. For any circuit D put w(D)=∏_{j∈D} w_j. Write W for the sum of w(D) over all even matroid circuits. Then

    max_S |μ_Q(S)−μ_P(S)| ≤ exp(W)−1.                                  (2)

Every nonempty kernel support inside A can be partitioned into disjoint circuits: delete a minimal dependent subset and repeat, using that subtraction is deletion on a contained binary support. Each circuit in the partition is even. Ignoring the cosine factors in (1), a support's absolute weight is bounded by the product of its circuit weights. Choose one fixed partition per support; distinct supports give distinct families, since the union recovers the support. Sum over all nonempty families, even allowing overlaps. This is bounded by ∏_D(1+w(D))−1≤exp(W)−1. One may restrict to circuits inside A when bounding one specified parity. The ideal sampler itself requires no circuit enumeration.

For two-bit masks from the edges of a simple graph on n vertices, the circuits are simple cycles. Suppose its maximum degree is Δ≥2, all even cycles have length at least g≥4 and w_j≤s with r=(Δ−1)s<1. Then

    W ≤ nΔ r^g / [2g(Δ−1)(1−r)].                                       (3)

For length l the number of oriented nonbacktracking sequences starting at a vertex is at most Δ(Δ−1)^(l−1). Divide the total by 2l for the starting vertex and orientation of a simple cycle. Bounding 1/l by 1/g and summing the geometric series over every l≥g proves (3). One can always take g=4 or supply a proved larger lower bound. If a resulting upper bound for W is ≤log(1+1/(2K)), the bounded-bit implementation below meets the all-parity target. Evaluating the exact W on arbitrary masks is not asserted to take polynomial time.

## Separating the parity and variation guarantees

Consider a cycle of length l divisible by four, l≥4, with angle π/8 on every edge. Its only nonzero relation is the whole cycle. All parities agree except cuts crossing every edge, where μ_P=δ and μ_Q=2δ with δ=2^(−l/2). Such a cut exists by alternation. On k vertex-disjoint copies the circuit and sampler both factor. A parity mask crossing every edge on t≥1 copies has discrepancy at most (2^t−1)δ^t; the other copies multiply it by common factors of magnitude at most one. Since δ≤1/4 and (2^(t+1)−1)/(2^t−1)≤3, the maximum occurs at t=1 and is exactly δ for every k. Taking the sample mean of the k alternating cut signs distinguishes the two product laws: its means differ by δ, and its variance under either law is ≤1/k. Thresholding halfway and applying Chebyshev gives TV≥1−8/(kδ²). Thus one reusable circuit-only sampler can have uniformly small parity error independently of k while its total variation distance tends to one. The example uses ordinary two-qubit parity phases.

## A coherent sampler for logarithmic block nullity

Expand the X-basis rotations as cos θ_j I+i sin θ_j X^(g_j), acting on the all-zero state. Define a_b=i^|b| ∏_{j:b_j=1} sin θ_j ∏_{j:b_j=0} cos θ_j. The exact amplitude of y is Σ_{b:Gb=y} a_b. The proposal above assigns y mass Σ_{b:Gb=y} |a_b|². If a block has nullity h, each nonempty coset has 2^h words. Draw independent gate paths and their y. Accept with probability

    |Σ a_b|² / (2^h Σ |a_b|²),                                         (4)

where both sums range over the proposed coset. Cauchy–Schwarz bounds (4) by one. Summing over y gives success probability 2^(−h); conditional on success the law is the quantum output. Zero-proposal cosets never contribute. All sums can be computed given the candidate path and a binary kernel basis, without enumerating the image.

Split masks into blocks whose joint kernel is the direct sum of their individual kernels. Gaussian elimination finds such a partition: each dependent column gives a fundamental relation involving itself and earlier independent columns. Merge indices in every fundamental relation. These relations are an independent spanning family for the kernel, each supported in exactly one block. The images of different blocks form a direct sum: a zero sum of block outputs is a kernel relation and must vanish within each block. Hence each y in the full image has a unique decomposition into block outputs. Its amplitude factors across the blocks and the XOR of independent quantum block samples has the full law. The global nullity can be extensive even when the largest block nullity is one.

Truncate a block after 2^h ceil(log₂(8mK+1)) proposals and return zero there on exhaustion. For h=0 the first proposal already has the desired law. For h>0 the failure probability is ≤1/(8mK). Coupling before any exhaustion gives total variation error ≤1/(8K). Construction uses binary elimination and at most 2^h kernel words per block. A draw needs at most polynomially many bit operations for h≤c ceil(log₂(n+m+K+1)) in each block, for any fixed c: each of the polynomially many proposals costs O(2^h m) rational arithmetic operations. Neither a per-circuit advice string nor a list of tested moments is needed.

## Finite-bit uniformity

The supplied code accepts binary dyadic rational multiples of π and uses finite fair-bit draws. For m positive masks approximate each exp(iθ_j) by a rational unit complex number within ε=1/(128mK). Reduce to a quadrant and a residual of magnitude at most π/4. The code approximates π by Machin's identity with alternating arctangent series, computes sine and cosine by Taylor terms, and rounds t=sin(a)/(1+cos(a)) to a binary grid. It uses tolerance ε/64. Each alternating sine or cosine tail is bounded by the first omitted absolute exponential-series term since |a|<1. Rounding π contributes at most two tolerances before multiplying by the fractional residual (at most 1/4). The denominator 1+cos(a) exceeds 1.7 before rounding; propagated errors in t and grid rounding are below ε/4. The rational pair ((1−t²)/(1+t²),2t/(1+t²)) has norm one and is Lipschitz with constant 2 as a function of t. These operations need polynomially many bits, including the input rational angle. Products of m rational gate coefficients have a common denominator of polynomial bit length because the sine and cosine for each gate share a denominator before reduction. Squaring, coset summation and exact comparison therefore also have polynomial bit cost.

The product-unitary telescoping bound gives state-vector error ≤mε and measurement TV error ≤mε. For the independent proposal each Bernoulli parameter changes by ≤2ε. Bound the total number of coin flips used in one truncated draw by D, known at construction. Round every rational coin probability down to a multiple of 2^(−b) with 2^(−b)≤1/(16K max(D,1)); independent fair bits implement the resulting coins exactly. An adaptive coupling gives aggregate TV error ≤1/(16K). Thus the coherent sampler has parity error ≤2(mε+1/(8K)+1/(16K))<1/K. For independent mode add 2(2mε+1/(16K)) to the ideal parity discrepancy, which suffices whenever that discrepancy is ≤1/(2K). An empty gate list gives the zero word. The construction is deterministic, so it succeeds with probability one on these promised families.

The primary literature distinguishes circuit-only matching on a supplied parity list, approximation in a kernel loss, total variation, and the worst-case simultaneous all-parity question. The results here address only the stated mask and angle regimes of standard IQP. Outside them one cannot infer hardness from (1), from a failure of the independent sampler or from a large sufficient bound. [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/10) · [Generative modeling and parity matching](https://arxiv.org/abs/2612.02404) · [Classical deployment under kernel losses](https://arxiv.org/abs/2612.00529) · [IQP sampling complexity in total variation](https://arxiv.org/abs/1504.07999)
