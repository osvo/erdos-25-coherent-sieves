# Research record for Erdős 25

## Result and boundary

The [catalogue](https://erdosproblemaday.com/problem/25) asks about the logarithmic density of the integers avoiding one prescribed class for each increasing modulus, with each class taking effect at the modulus. The [formal statement](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/25.lean) allows arbitrary residues. The paper proves the result for a common profinite center and for the unions in Corollary 2. The argument includes a bound uniform in the cutoff and the common center.

## Prior work

- H. Davenport and P. Erdős, *On sequences of positive integers*, J. Indian Math. Soc. (N.S.) 15 (1951), 19–24, give the classical multiples result for zero residues.
- [P. Chojecki](https://www.ulam.ai/research/erdos25.pdf) treats summable reciprocals and pairwise coprime moduli, and discusses the obstruction to summing first-hit errors.
- [Plasma AI, snapshot 14395a4](https://github.com/plasma-ai/erdos/tree/14395a4a7365b2a9884b34bd8436f879cf6b9974/wiki/research/erdos_25) contains the specific starting points. The maximal matching divisor and the rough quotient come from [coherent maximal matching](https://github.com/plasma-ai/erdos/blob/14395a4a7365b2a9884b34bd8436f879cf6b9974/wiki/research/erdos_25/coherent_maximal_matching.md). The [power cutoff argument](https://github.com/plasma-ai/erdos/blob/14395a4a7365b2a9884b34bd8436f879cf6b9974/wiki/research/erdos_25/coherent_power_cutoff.md) retains the full smooth part in a translated interval.
- [Wang's proposed counterexample to Problem 486](https://erdosproblems.ai/wiki/research/erdos_25/source_notes/wang_2026_proposed_solution_erdos_problem_486) uses multiple residues at the same modulus. It does not give the singleton construction needed here.

## Attempts and revisions

Summing the rough quotient upper bound across all dyadic quotient intervals gives a factor of order log log X. Bounding the worst shift separately for every generator loses the common value of the shift. Restricting the quotient to a fixed power range also misses an unbounded collection of ranges near activation.

The paper divides the quotient into bands, deletes one prime block, and uses the full smooth part of the shifted integer below that block. A product of independently added primes controls the probability that the covering event is destroyed by almost all eligible deletions. The earlier eligible blocks of a transferred integer can be compared to those of the actual integer. Charging the first window with a positive fraction of successes removes the sum over quotient bands.

The qualitative draft used a constant second moment for the density change and random draws within windows. The quantitative argument uses a moment of order twice the logarithmic parameter s in the paper, a deterministic fraction of successful deletions and an exponential bound for large smooth parts. Two independent AI readers examined each version. The final text spells out the transfer normalization, the order of constants, the conditional probability of the added prime and the comparison with the previous window. The computations in this repository use exact integers or rational probabilities, apart from one displayed rounded decimal.

## Next mathematical question

When the congruences are incompatible, two different witnesses with the same surviving prime factors can prescribe different values on those factors. Lemma 4 would then have to control several residue classes for the same transferred integer. Equation (7) also uses a single shifted integer across all indices. A generalization would need to account for this multiplicity and preserve the comparison across scales, or replace both steps.
