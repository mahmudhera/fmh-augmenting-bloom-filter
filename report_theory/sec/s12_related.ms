.H1 "Related work and what is new"
.LP
This section places each result against the literature. The search covered the work of Solomon and Kingsford and
of Ertl, and the literature on minwise hashing, containment and sketch lower bounds cited below (December 2026).
.IP \(bu 0.2i
\f[B]Theorem 1 combines known results.\f[R] The correction (8) is Rogan and Gladen's estimator of prevalence from
an imperfect test [17], with sensitivity 1 and specificity $1 - eps prime$. Its binomial variance,
$pi (1 - pi ) / ( N (1 - eps prime ) sup 2 )$ with $pi = theta + (1 - theta ) eps prime$, equals the sampling and
false-positive term of (9) as $s -> 0$. The process term is that of Blanca et al. [7], and the factor $1 - s$ comes
from FracMinHash sampling [5]. In genomics, Koslicki and Zabeti [18] probed a MinHash sample of one set against a
Bloom filter of the other. They estimated containment as $Y/k - p$, which has mean $C(1 - p)$ rather than $C$,
and bounded its error with Chernoff bounds at $p = 0.001$ rather than a variance. Theorem 1 contributes the
combination: the full affine correction, unbiasedness given the mutation process, and one closed-form variance
with all three sources.
.IP \(bu 0.2i
\f[B]Theorem 2 and bits per sample.\f[R] Many cheap, noisy samples beating fewer exact ones at high similarity is
the argument of b-bit minwise hashing [21] and odd sketches [22]. Pagh, St\[:o]ckel and Woodruff [23] showed
b-bit minwise hashing optimal up to a constant factor for two sets. Solomon and Kingsford's sequence Bloom
tree [19] makes the same trade at its leaves: FPR 0.5 with one hash function, justified because a query must find a
large fraction of its $k$-mers. Their Theorem 2 bounds false query hits by a binomial tail, assuming independent
$k$-mers. $J$ is a memory\(envariance product, the figure of merit for cardinality sketches [25, 26], divided by
the binomial variance $theta (1 - theta )$. What is new here is the asymmetric setting, a filter of the
reference probed by every query element. In that setting the optimal FPR moves with identity, a hedge has a
measurable regret (Table 6), and Section 11's lower bound applies.
.IP \(bu 0.2i
\f[B]Sketch against sketch.\f[R] Ertl's SetSketch [24] estimates joint quantities of two sets from their sketches
by maximum likelihood, with Fisher information, and notes that b-bit and odd sketches pay off when only high
similarities matter. That setting is symmetric. aif holds the query in full, which makes a membership filter of the
reference the natural sketch and is the setting of Theorem 5.
.IP \(bu 0.2i
\f[B]Propositions 2 and 4, Theorem 4.\f[R] The FPR of a built filter from its fill is standard, and blocking
is analysed in [9]. Inverse-variance weighting is the Gauss\(enMarkov argument. Theorem 4 is Markov's
inequality, and Ville's [13] for prefixes, applied to a likelihood ratio whose null expectation is at most 1,
the device of universal inference [29].
.IP \(bu 0.2i
\f[B]AF from positions on the query.\f[R] We found no precedent for estimating AF from the order of probe hits
along the query, or for Theorem 3's absorption of unaligned stretches. The nearest relative is the $k$-mer Bloom
filter [20], which uses the hits of a query $k$-mer's neighbours to reject false positives, for membership rather
than estimation. The change-point resolution of Proposition 7 is classical [12].
.LP
In short, the following appear to be new: the asymmetric bits-per-sample analysis, with an optimal FPR that
depends on identity and the regret of a hedge (Theorem 2, Table 6); the lower bound for probe sketches with an
explicit constant (Theorem 5, Proposition 16); and the theory of AF from query positions (Theorem 3,
Proposition 8). Theorem 1 is a synthesis, and Propositions 2, 4, 7 and 9 and Theorem 4 apply standard results.
We did not search for precedents of the database results (Propositions 12\(en14).
