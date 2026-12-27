# A finite-state ρ-mixing process that is not Bernoulli

**Zhouding Liu** · Independent researcher · 27 December 2026

[Paper](Ornstein_Mixing.pdf) · [LaTeX source](Ornstein_Mixing.tex) · [Finite checks](check_ornstein.py)

AI-assisted research preprint. It has not undergone independent peer review.

## Ornstein’s question

Does Rosenblatt strong mixing of a stationary finite-state process imply that its shift is Bernoulli?

- [Bradley (2005), Question 4, page 117](https://arxiv.org/pdf/math/0511078#page=11) attributes the question to D. S. Ornstein in the 1970s and also asks about maximal correlation.
- [Weiss (2025), page 1](https://arxiv.org/pdf/2507.21620#page=1) identifies this as the problem motivating his work on generic partitions.

## Result

Theorem 1 gives a negative answer even for ordinary past–future maximal correlation. The process has a finite alphabet and satisfies

$$\rho(n)\le C\exp(-c\sqrt{\log(n+1)}).$$

For arbitrarily large lengths, every coupling of a pair of adjacent words to two independent words with the same individual laws has expected normalized Hamming cost at least one quarter. Consequently the process cannot be a factor of an iid shift. The argument does not resolve the interlaced coefficient ρ* variant.

## Reading the proof

- Section 1 gives a necessary coupling property by finite-window approximation.
- Section 2 changes the joint law of sums across consecutive children while preserving every child marginal.
- Section 3 handles cuts inside a child. The conditional distribution on either side depends only on the marks on that side. This matters for square-integrable tests concentrated on rare configurations.
- Sections 4–5 bound agreements for arbitrary relative positions of the subdivisions. The observer sees only the letters. The block boundaries and auxiliary labels need not be decoded.

## Verification

With TeX Live and Python 3, run

~~~sh
pdflatex -halt-on-error Ornstein_Mixing.tex
pdflatex -halt-on-error Ornstein_Mixing.tex
python3 check_ornstein.py
~~~

The script checks the centered transition bound, 21,872 weighted configurations in a small model, 896 pairs of lists of distinct contexts and the size estimates through level 1,000. The infinite construction uses the probabilistic method. These finite checks neither verify the theorem formally nor produce a sample from the infinite process.

**MSC 2020** 60G10, 37A35, 37A25, 60J10

**Keywords** Donald Ornstein, Benjamin Weiss, Bradley Question 4, Rosenblatt strong mixing, alpha mixing, rho mixing, maximal correlation, stationary processes, Bernoulli shift, factor of iid, Hamming distance.
