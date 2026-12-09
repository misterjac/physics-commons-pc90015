# PC-90015 · Reusable classical samplers for IQP parity moments

On a fixed list of binary parity-phase masks, drawing independent gate paths gives the correct distribution for every angle assignment exactly when the masks have no minimal dependency of even size. More generally, a weighted sum over even dependencies yields a sufficient uniform error certificate. A separate sampler retains interference on direct-sum blocks of logarithmic nullity. Each algorithm uses only the circuit and unary accuracy and returns a single sampler for all parities. The unrestricted worst-case question remains open. [Proof and scope](proof.md) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/10)

## Relation to previous work

The independent arbitrary-mask flip sampler and weighted moment expansion are due to Recio-Armengol, Ahmed and Bowles. The one- and two-qubit S1 sampler is described by Ptáček, Keleşoğlu and Kukulski. Our ideal-law criterion characterizes exactly when these flips reproduce *all* parities at every angle assignment, and the sum over even circuits bounds all moment errors at once. The coherent sampler specializes established linear-combination rejection and is compared in the proof with gate-by-gate simulation. The circuit supplies its own coset representation and proposal; independent subblocks and bounded fair-bit decisions give the promised finite running time. [Arbitrary masks, Eqs. 27, 29, 32](https://arxiv.org/html/2503.02934v1) · [S1, Appendix A.1](https://arxiv.org/html/2612.02387v1) · [Rejection, Lemmas 3.5–3.6](https://arxiv.org/pdf/1910.06151v4) · [Gate-by-gate, Algorithm 2](https://arxiv.org/pdf/2112.08499)

## Reproduction

Run the exact rational tests with standard Python 3.9 or later. Run the independent state-vector calculation with Python 3.12 and NumPy (tested with 2.3.5).

```sh
python3 check.py
python3 statevector.py
```

[Exact test output](check_output.txt) · [State-vector results](statevector_output.txt) · [Audit](audit.md) · [Work log](log.md)

## Drawing one sample

The bit in position j of an integer mask represents qubit j. Each angle is a binary rational multiple of π. In this example four gates have one joint relation. Coherent mode samples the distribution up to the requested tolerance.

```python
from fractions import Fraction
from samplers import make_sampler

gates = [(mask, Fraction(1, 8)) for mask in (1, 2, 4, 7)]
draw = make_sampler(3, gates, K=32, mode="coherent")
sample = draw()
```

Use independent mode under the equality criterion or a proved error bound in the paper. Coherent mode checks the block-nullity condition at construction. Each unseeded draw uses fresh system randomness. [Implementation](samplers.py) · [Licenses](LICENSE.md)

Jacob Damböck directed the project. OpenAI Codex (GPT-6) selected this problem, derived the guarantees, implemented and tested the samplers, and drafted the materials.
