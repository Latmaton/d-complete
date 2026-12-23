# Density and *d*-completeness of exponential type sequences

Yuchen Ding, Huixi Li, Honghu Liu and Zihan Zhang

**[Read the preprint (PDF)](manuscript.pdf)** · [Computations for the earlier lower bounds](lower-bounds/README.md)

For coprime integers $p$ and $q$ with absolute values greater than one, a $d$-representation is a finite sum of distinct terms $p^a q^b$, with nonnegative integer exponents, in which no summand divides another.

For $(-3,2)$, every nonzero integer has infinitely many $d$-representations (Corollary 3.1). For $(-2,3)$, by contrast, the representable integers have density $1/2$. In this case, removing all factors of $3$ from a nonzero representable integer leaves an integer congruent to $1$ modulo $3$. Conjecture 3.1 asserts that this necessary condition is also sufficient.

## Density results

Theorem 4.2 gives a criterion for positive lower density. Theorem 4.3 gives a criterion for determining the density, which we apply in Section 4.3 to the following eight pairs.

| Bases | Density | Reference |
| --- | ---: | --- |
| $(2,5)$ | $1$ | Theorem 1.1 |
| $(-5,2)$ | $1$ | Theorem 2.1 |
| $(-2,\pm 5)$ and $(-2,\pm 7)$ | $1$ | Theorem 4.1 |
| $(-2,\pm 3)$ | $1/2$ | Theorem 4.1 |

For positive bases, density is taken among the positive integers. For signed bases, the same density holds on the positive and negative sides separately.

Theorem 2.2 shows that when the absolute values of the two bases are primes and each base is a primitive root modulo the absolute value of the other, every residue class modulo every positive integer contains a $d$-representable integer.

For three pairwise coprime bases of absolute value greater than one, Theorem 5.2 gives a $d$-representation of every nonzero integer whenever at least one base is negative.

## Computations for the earlier lower bounds

The [November 2026 package](lower-bounds/README.md) verifies **lower bounds** for the same eight pairs, sometimes with the bases listed in reverse order. For example, the program for $(5,2)$ establishes a lower density greater than $9/10$, whereas Theorem 1.1 gives density $1$. The package does not include the separate computations used in Section 4.3 of the current preprint.

[Mathematical notes](lower-bounds/docs/00_overview.md) · [Parameter tables](lower-bounds/supplement/README.md) · [Saved results](lower-bounds/results/README.md) · [Verification record](lower-bounds/validation/README.md)

To check the saved records with Python 3.10 or later, run these commands from the repository root:

```bash
cd lower-bounds
python -m pip install -r requirements.txt
python check_saved_results.py --require-all
```

This checks the consistency of the saved records and recomputes the arithmetic from the recorded counts. It does not repeat the searches. For instructions on recomputing the bounds, see the [program guide](lower-bounds/README.md). The [original layout from 27 November 2026](https://github.com/Latmaton/d-complete/tree/81e621f38c3829662643fa675d04fa870f840a43) is also available.

The authors describe the use of ChatGPT in the [preprint](manuscript.pdf) (p. 26) and in the [program guide](lower-bounds/README.md).
