.H1 "How close to optimal: a lower bound"
.LP
Theorem 2 compares aif with other designs at the same bits. This section bounds every design of the same kind:
a sketch of the reference, read by probing the query's elements one at a time. The bound has an explicit
constant (Theorem 5). An ideal approximate-membership filter attains it at high identity. At 0.88 bits per base,
aif is 2.3\(en2.8 times above it from 80% to 93% ANI (Table 16).
.H2 "Probe sketches"
.LP
As in Theorem 2, treat the reference and the query as sets whose memberships are independent, which is the regime
of probes far apart on the contig. The universe $U$ has $N$ elements, and the reference $B$ contains each one
independently with probability $q$, so it has $L = qN$ elements on average. A sketch $M$, built with randomness
$R$ that includes the hash functions, has at most $beta L$ bits. Probing an element $u$ returns a response
$T sub u$, which can be any function of $u$, $M$ and $R$: one bit for a Bloom filter, a tier and a bit for aif,
a fingerprint, or anything else. A query is $n$ elements at uniform positions, chosen independently of $R$, each
of them in $B$ independently with probability $theta$. The \f[I]probe model\f[R] is the ideal-hashing assumption
of Theorems 1 and 2. Given the memberships of the query elements, their responses are independent, and the
response of $u$ has law $P sub 1 sup u$ if $u$ is in $B$ and $P sub 0 sup u$ if not, the same laws as in the
sketch of a reference not conditioned on the query.
.LP
A response carries Fisher information about $theta$
.DS
	$F sub theta ~=~ sum from y { left ( p sub 1 (y) - p sub 0 (y) right ) sup 2 } over { theta p sub 1 (y) + (1 - theta ) p sub 0 (y) } ,$	(25)
.DE
at most $1 / ( theta (1 - theta ))$, the value of observing the membership itself. For the ideal filter, in which
members always answer yes and non-members with probability $eps$ at a cost of $log sub 2 (1/ eps )$ bits per
stored element (the minimum for a filter [27]), (25) is
$F sub theta = (1 - eps ) / ((1 - theta )( theta + (1 - theta ) eps ))$. Its inverse is the variance per
probe in Theorem 1 as $s -> 0$, and the Rogan\(enGladen variance [17].
.TH "Theorem 5" "lower bound for probe sketches"
Let $phi (t) = t ln t - t + 1$ and
.DS
	$J sup * ( theta ) ~=~ 1 over { ln 2 ~ theta (1 - theta ) } ~ min from { t > 0 } ~ { phi (t) (1 - theta + theta t ) } over { (t - 1) sup 2 } .$	(26)
.DE
In the probe model, with a universe much larger than the reference ($q -> 0$), every estimator unbiased for
$theta$ has $Var ( theta hat ) >= theta (1 - theta ) J sup * ( theta ) / ( n beta )$. Consider an estimator
whose mean given the memberships is the realised containment, and whose non-process variance is
$theta (1 - theta ) J / ( n beta )$ as in Theorem 2. It has $J >= J sup * ( theta ) - beta$.
.TQ
.LP
\f[I]Proof.\f[R] (i) \f[I]Cost.\f[R] Write $X sub u$ for the membership of $u$. The $X sub u$ are independent and
$R$ is independent of them, so
$sum sub u I( X sub u ; T sub u ) <= sum sub u I( X sub u ; M, R) <= I(X; M, R) = I(X; M | R) <= beta L$ bits.
A binary input with prior $q$ has
$I( X sub u ; T sub u ) >= q D( P sub 1 sup u || q P sub 1 sup u + (1-q) P sub 0 sup u )$, which tends to
$q D( P sub 1 sup u || P sub 0 sup u )$. Averaged over the universe, the divergence of a response is therefore
at most $beta$ bits.
(ii) \f[I]Information.\f[R] The query positions carry no information about $theta$. Given them, the responses
are independent, so the Fisher information of the query is $n$ times the average of (25) over the universe.
(iii) \f[I]Pointwise comparison.\f[R] With $t = p sub 1 / p sub 0$, (25) is $sum p sub 0 psi (t)$ with
$psi (t) = (t-1) sup 2 / (1 - theta + theta t)$, and the divergence in nats is $sum p sub 0 phi (t)$ (the linear
part of $phi$ sums to zero). By (26), $psi (t) <= phi (t) / ( ln 2 ~ theta (1 - theta ) J sup * )$ for every
$t$. So each response has $F sub theta <= D / ( theta (1 - theta ) J sup * )$ with $D$ in bits, and the average
is at most $beta / ( theta (1 - theta ) J sup * )$. The Cram\['e]r\(enRao bound gives the first claim. For the
second, the variance of such an estimator is $theta (1 - theta )/n$, the variance of the memberships, plus the
non-process term. \(sq
.LP
For finite $q$ the same argument holds with $D( P sub 1 || q P sub 1 + (1-q) P sub 0 )$ in place of
$D( P sub 1 || P sub 0 )$. At $q = 10 sup -5$ (a 5 Mbp reference among the $4 sup 20 / 2$ canonical 20-mers)
this changes $J sup *$ by less than 0.1%. As a check, $10 sup 6$ random responses with two to six outcomes, at five
identities, all satisfy $F sub theta <= D / ( theta (1 - theta ) J sup * )$. The closest come within $10 sup -4$
of equality, and they are rare responses of the kind described in (b). Three consequences of (26):
.IP (a) 0.3i
\f[B]High identity.\f[R] From $theta = 0.8$ up, $J sup *$ equals $1/( theta ln 2 )$ to within 0.2%. It tends to
1.44 as $theta -> 1$. The ideal filter attains it with an FPR tending to 1: each probe costs almost nothing and
says little. A Bloom filter cannot follow it there. With one hash function it needs $1 / ln (1/(1 - eps ))$ bits
per element for FPR $eps$, which is 2.9 times the ideal cost at $eps = 0.9$ and grows without limit as
$eps -> 1$.
.IP (b) 0.3i
\f[B]Low identity.\f[R] As $theta -> 0$, $J sup * = log sub 2 (1/ theta ) + log sub 2 ln (1/ theta ) + o(1)$ (9.1
at $theta = 0.01$, 16.7 at $10 sup -4$). The cost of recognising the shared $k$-mers grows with how rare they
are, and no probe sketch avoids it. The ideal filter at its best FPR, about $theta / ln (1/ theta )$, gives
$J sup * + 1/ ln 2 + o(1)$. The gap arises because FracMinHash chooses the stored $k$-mers by a public hash. The
minimiser of (26) is a rare response that members give $t$ times as often as non-members ($t = 343$ at 80% ANI,
10 at 90%). It lets members miss, and so lets the sketch choose which members answer. Above $theta = 1/3$ the
minimising $t$ is below 1: the rare response is given more often by non-members.
.IP (c) 0.3i
\f[B]Relation to Pagh et al.\f[R] For relative error $delta$ in the intersection size $t sub cap = theta n$,
Theorem 5 requires $beta L >= (1 - theta ) J sup * ( theta ) L / ( delta sup 2 t sub cap )$ bits. Pagh, St\[:o]ckel
and Woodruff [23] prove $OMEGA ( L / ( delta sup 2 t sub cap ))$ for every one-way protocol. Their constant is
unspecified, and their hard instance has half of the query shared. Theorem 5 supplies the constant for probe
sketches. It also gives the factor $J sup * ( theta )$, which grows like $log (n / t sub cap )$ when the shared
part is small.
.H2 "The bound at aif's budget"
.LP
Theorem 5 is attained only when each element carries little information, because $J sup *$ is a ratio taken in
the limit of weak responses. At a fixed budget a sketch cannot spread its bits over more elements than there are;
this is the factor $1 - s$ of (9). The exact bound at budget $beta$ follows from the same argument without the
pointwise step.
.TH "Proposition 16" "bound at a fixed budget"
Let $F sub theta sup * ( beta )$ be the least concave majorant, as a function of $beta$, of the largest value of
(25) over binary responses with $D( P sub 1 || P sub 0 ) <= beta$ bits. In the probe model the average Fisher
information per element is at most $F sub theta sup * ( beta )$, so
.DS
	$J ~>=~ J sub LB ( beta ) ~=~ beta over { theta (1 - theta ) F sub theta sup * ( beta ) } ~-~ beta ~~>=~~ J sup * ( theta ) - beta .$	(27)
.DE
.TQ
.LP
\f[I]Proof.\f[R] Each element contributes a pair (divergence, information). The sketch's averages lie in the
convex hull of the pairs of the responses it uses, with average divergence at most $beta$ by step (i) of
Theorem 5. Both coordinates are $f$-divergences of $( P sub 1 , P sub 0 )$. By the joint-range theorem for two
$f$-divergences [28], the pairs of all responses, whatever their alphabet, lie in the convex hull of the pairs of
binary responses. \(sq
.LP
Table 16 and Figure 3 evaluate (27) at $beta = 0.88$ next to three designs: the ideal filter at its best FPR
((11) with cost $log sub 2 (1/ eps )$ and $s <= 1$), the best single Bloom tier, and aif's two tiers (Table 6).
.IP \(bu 0.2i
\f[B]Ideal filter.\f[R] From 99% ANI up the bound is attained by an ideal filter that holds every $k$-mer at FPR
$2 sup {-0.88} = 0.54$, so no probe sketch does better there. Below 99% the optimal response lets members miss:
at 90% ANI members answer yes with probability 0.34 and non-members with probability 0.027. The ideal filter is
then up to 1.26 times above the bound (at 90%).
.IP \(bu 0.2i
\f[B]Bloom filters\f[R] cost 1.5\(en1.75 times the ideal filter. This is the $1/ ln 2$ overhead of Bloom filters,
which grows at the high FPRs that high identity calls for (consequence (a)).
.IP \(bu 0.2i
\f[B]The hedge\f[R] costs the rest: 1.2\(en1.6 times the best Bloom tier from 80% to 93% ANI, and 1.8\(en3.9 times
from 95% up (Table 6).
.LP
In all, aif's non-process variance is 2.3\(en2.8 times the bound from 80% to 93% ANI, 3.3 times at 95%, and
4.1\(en6.9 times from 97% up. Its standard deviation is the square root of that: 1.5\(en1.7 times the best
possible below 93%. The process variance is the same for every design, and Table 7 puts aif's total ANI error at
1.1\(en1.6 times the process floor.
.ne 2.4i
.TC 16
$J$ for probe sketches, defined as in Theorem 2 by a non-process variance of $theta (1 - theta ) J / (n beta )$.
Small budget: the bound $J sup *$ (26) and the ideal filter at its best FPR ((11) with cost $log sub 2 (1/ eps )$
and $s -> 0$). At $beta = 0.88$: the bound (27), the ideal filter with $s <= 1$, the best single Bloom tier and
aif's two tiers, both as in Table 6. Exact 64-bit FracMinHash has $J approx 63$.
.TCE
.ps 9
.vs 11p
.so gen/tab_lower.tbl
.ps \n(PS
.vs \n(VSp
.ne 3.2i
.PSPIC -C figs/fig_lower.eps 6.2i
.FC 3
$J$ at 0.88 bits per base: the lower bound for probe sketches (27), the ideal filter at its best FPR, the best
single Bloom tier and aif's two tiers. Lower is better; exact 64-bit FracMinHash has $J approx 63$.
.FE
.LP
The model has two limits.
.IP (i) 0.3i
\f[B]Dependent memberships.\f[R] A contig's $k$-mers overlap, so a substitution removes a run of $k$ consecutive
$k$-mers. A sketch that probes every $k$-mer can read these runs, as the $k$-mer Bloom filter does to reject
false positives [20], and Theorem 5 does not bound it. At high identity runs are separate. A run of 20 non-shared
$k$-mers in a filter at FPR 0.54 then shows no miss with probability $0.54 sup 20 approx 5 times 10 sup -6$. So
substitutions could be counted almost exactly at 0.88 bits per base, leaving only the process variance (the
floor in Table 7). This is a calculation, not a tested design. aif reads runs for AF (Section 5) but not for
containment.
.IP (ii) 0.3i
\f[B]General sketches.\f[R] The probe model excludes sketches whose answers for different elements are dependent
by design, such as encodings of sums over blocks. Such encodings seem unlikely to help, because the query's
elements are random to the sketch, but Theorem 5 does not prove it. For general one-way protocols only the order
of [23] is known.
