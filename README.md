# Logarithmic density for coherent congruence sieves

**Juan Camilo Osorio Oviedo · 29 December 2026**

[Paper (6 pages)](coherent.pdf) · [LaTeX source](coherent.tex) · [Research record](RESEARCH.md) · [Erdős Problem 25](https://erdosproblemaday.com/problem/25)

For each modulus $q$ in an arbitrary set of positive integers choose one class $a_q$. An integer $n$ is hit when it belongs to a chosen class with $q\le n$. Assume

$$a_q\equiv a_r\pmod{\gcd(q,r)}\quad\text{for all }q,r.$$

This is equivalent to the existence of one common profinite shift. The normalized harmonic mass of the hits converges to $\beta$, the supremum of the periodic densities of the finite unions. At every cutoff the normalized mass is at most $C\beta\log(e/\beta)$ with an absolute constant. Proposition 3 gives a finite estimate for the hits outside a fixed initial union.

Corollary 2 permits a union of coherent families of periodic measures $\beta_j$ when $\sum_{\beta_j>0}\beta_j\log(e/\beta_j)<\infty$. This includes finitely many shifts. **The unrestricted question allows arbitrary incompatible residues and remains unresolved here.**

## Reproduce the checks

Use Python 3.10 or later, standard library only. Keep assertions enabled.

```sh
python -B divisors.py
python -B augmentation.py
python -B posterior.py
```

Compare the combined output with [checks.txt](checks.txt). The first program checks maximality, the deletion comparisons and a finite arithmetic example. The second enumerates the distribution after multiplication by random primes, treating exponents at least two as a single upper tail. The third works on individual uncapped atoms and tests every increasing Boolean event on three support bits. These finite checks illustrate the algebra in the proof. They do not establish the asymptotic estimates.

To build the paper, run `pdflatex -halt-on-error coherent.tex` twice with a TeX distribution including newtx and Source Sans Pro.

OpenAI Codex (GPT-6) developed the argument and wrote the paper and programs. Separate AI agents examined the proof. No human peer review or proof-assistant verification is claimed.
