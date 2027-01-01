# The minima of the normalized Turán expression of Ferrers functions

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

The paper is on Hexagon: [hexagon:2612.11699](https://hexagonmath.org/2612.11699).

In December 2026 Á. Baricz, M. M. Rudrappa and S. Singh made a conjecture about Ferrers functions [1]. The paper in this
repository, [paper.tex](paper.tex), proves it.

## An example

The Legendre polynomials begin with P_1 = x, P_2 = (3x^2 - 1)/2 and P_3 = (5x^3 - 3x)/2. P. Turán found that P_n(x)^2 is never
smaller than P_{n-1}(x) P_{n+1}(x) if x is between -1 and 1 [2]. To measure the difference, look at

    T_n(x) = 1 - P_{n-1}(x) P_{n+1}(x) / P_n(x)^2.

Between two neighboring zeros of P_n this function has one lowest point. These are the lowest values, rounded. The first
column belongs to the two largest zeros, the second one to the second and the third zero, and so on.

| n | | | | | | |
| --- | --- | --- | --- | --- | --- | --- |
| 2 | 1 | | | | | |
| 3 | 0.7959 | 0.7959 | | | | |
| 4 | 0.5661 | 1 | 0.5661 | | | |
| 5 | 0.4099 | 0.9180 | 0.9180 | 0.4099 | | |
| 6 | 0.3067 | 0.7789 | 1 | 0.7789 | 0.3067 | |
| 7 | 0.2367 | 0.6483 | 0.9560 | 0.9560 | 0.6483 | 0.2367 |

In every column the numbers grow until they reach 1, and then they fall.

## The question and the answer

The Ferrers functions are a larger family. They have a degree, which can be any real number, and an order, which is written
as -mu with mu >= 0. For mu = 0 and the degrees 0, 1, 2, ... they are the Legendre polynomials. If the degree is larger than
mu + 1, there are at least two zeros, and [1] shows that there is again one lowest point between two neighboring zeros. What
happens to the lowest value if the degree grows? The authors of [1] proved:

- If the lowest point is to the left of 0, the value grows.
- If it is to the right of 0 and mu is at most 1/2, the value falls.

They conjectured that the second statement is true for every mu. It is.

The paper also shows that the lowest points always move to the right. So all these values have the same history: each one
appears at the left end with the value 0, grows until its point is at 0 and the value is 1, and then falls to 0 on its way to
the right end.

## The idea of the proof

By a formula from [1], the value falls if the integral of the squared function from the lowest point to 1 is large enough.
There are quadratic polynomials W(x) for which the integral of W times the squared function has a simple closed form. Dividing
it by the largest value of W gives a lower bound for the integral. With the right W, what remains is to show that a quadratic
polynomial in one variable is positive.

## Check it

    python3 verify.py

This needs Python 3.8 or later and no other packages, and it takes a few seconds. The last line has to be CONFIRMED. The
program expands all algebraic identities of the proofs. Then it tests the statements for ten families of polynomials, without
rounding.

    python3 second_check.py

This takes about four minutes. It shares no code with the first program, computes Ferrers functions of real degree with at
least 64 digits, and compares the formulas of the paper with difference quotients. It also tests the open question below for
degrees whose difference to mu is not an integer. The file [curves.json](curves.json) has the
points of the figure in the paper.

That the statements hold for all orders and degrees rests on the proofs in the paper, not on the programs.

## What was known, and what is open

- The conjecture is in [1], after Theorem 2.2. That there is exactly one lowest point, the two statements in the list above, and the
  formula for the derivative with respect to the degree are from [1].
- For Bessel functions I. Aktaş and Á. Baricz proved that the corresponding values fall if the order grows [3].
- Not settled here: if mu grows and the difference between the degree and mu stays fixed, do the lowest values grow? They did in
  all tests of the two programs.

How the work was made is stated in the Acknowledgments of the paper.

1. Á. Baricz, M. M. Rudrappa and S. Singh, [Turán type inequalities for oscillatory Ferrers
   functions](https://arxiv.org/abs/2612.23107v2), preprint, version 2, 17 December 2026.
2. P. Turán, [On the zeros of the polynomials of Legendre](https://dml.cz/handle/10338.dmlcz/123879), *Časopis pro pěstování
   matematiky a fysiky* 75 (1950), 113-122.
3. I. Aktaş and Á. Baricz, [Turán type inequalities for oscillatory special functions](https://arxiv.org/abs/2609.39008),
   preprint, 2026.

The paper has the full list of references.

## License and citation

Programs: MIT License. Paper and text: CC BY 4.0. See [LICENSE](LICENSE) and
[LICENSE-TEXT.md](LICENSE-TEXT.md). To cite this work, use [CITATION.cff](CITATION.cff) or the "Cite this
repository" button on GitHub.
