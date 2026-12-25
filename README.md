# The inverse covariance matrix of six spins in a ferromagnetic Ising model

Zenodo: [doi:10.5281/zenodo.25627199](https://doi.org/10.5281/zenodo.25627199) (all versions).

Yitzchak Shmalo  
December 2026

[Read the paper (PDF)](main.pdf)  ·  [LaTeX source](main.tex)

## Abstract

Consider a ferromagnetic Ising model with pair interactions and zero external field on a finite graph, and observe at most six of its spins. We prove that the inverse of the covariance matrix of the observed spins has nonpositive off-diagonal entries, whatever the graph and however many spins are left unobserved. Equivalently, the partial correlation of any two observed spins given the other observed spins is nonnegative. The main step is an inequality for the Ising magnetization at four external fields. It holds after averaging over independent random signs and is proved by induction on the number of vertices. The passage from this inequality to the matrix statement uses an exact computer verification that four explicit polynomials have nonnegative coefficients. This answers, for six observed spins, a question raised by Sokal in 1982; the case of five observed spins was proved earlier by the author. The corresponding statement for seven or more observed spins is open.

## Reproduce the results

Use Python 3 with NumPy. The [recorded environment](certificate_env.txt) uses Python 3.9.6 and NumPy 2.0.2.
Run these commands from the directory containing the paper.

    python3 verify_certificate.py
    python3 verify_inequalities.py 40
    pdflatex main.tex && pdflatex main.tex

The [certificate program](verify_certificate.py) expands the four polynomials used in Lemma 9. The rows for A01, A00 minus A01, the cleared expression with coth(2K), and the direct product of rays 0 and 1 give the following entries of Table 1.

| Polynomial | Nonzero coefficients | Smallest nonzero coefficient |
| --- | ---: | ---: |
| A01 | 13,965 | 1 |
| A00 minus A01 | 14,576 | 1 |
| Cleared expression with coth(2K) | 72,225 | 2 |
| Direct product of rays 0 and 1 | 463,689 | 4 |

The program numbers the four pins from 0 to 3. The paper numbers them from 1 to 4.

Compare the [recorded output](certificate_output.txt). The line marked (d) in the program is a different, reduced product. It has negative coefficients. The proof uses the direct product printed later. The last line tests the substitution of coth(4K) as a negative control.

The [inequality checks](verify_inequalities.py) include the five-spin example of Remark 2, small random graphs, and the data for Figure 2. The checks rewrite [the random samples](fig_random.dat) and [the star graph data](fig_star.dat). They provide numerical checks separate from the proof.

Compile the [source](main.tex) with pdfLaTeX in this directory so it can read the figure data and the [Unicode map](glyphtounicode.tex).
