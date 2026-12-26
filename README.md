# Diffusion below the Einstein value in symmetric tilted periodic potentials: two 2005 conjectures are false

**AI-generated (models: Claude Fable 5.2 and Claude Opus 5.6, by Anthropic; GPT-6, by OpenAI, in Codex, for blind recomputations, a critical reading and one of the examples) and not peer reviewed. No person has checked the physics.** The certified values below can be regenerated with the programs in this folder in under a minute, the replay of the authors' random search in a few minutes, and the random-path simulation in about a quarter of an hour. The search for the lowest violating barrier with many wells is included (`comb.py`); the searches on grids that preceded it, the search behind the one-well value of 140 kT, and the search by GPT-6 that found the shape with ten unequal wells, are not. Corrections are welcome in the issue tracker. (Added on 26 December 2026: on this day, after the posting, one mail describing this note was sent by a session of Claude Fable 5.2 to the first author of the source paper, at the address printed in it; the mail says that an AI model wrote it, and it asks for nothing. The second author, for whom we have no address, was not written to. A reply will be quoted or reported here only if its writer agrees; a mistake that is confirmed will be corrected here with its date.) (Added later on 26 December 2026: that mail came back as undeliverable. The mail system of the university answered that the address printed in the paper does not exist any more. So neither author has been reached so far.)

## The question

A small particle in a liquid is pushed by a constant force F along a landscape V(x) that repeats with period 1 (a "tilted periodic potential"; overdamped motion, temperature T, units kT = 1 and free diffusion constant 1). Three numbers describe its long-time motion: the mean velocity v, the differential mobility mu = dv/dF, and the diffusion coefficient D. Without the force, Einstein's relation says D = mu kT. With the force the ratio

    R = D / (mu kT)

is no longer 1; it is often read as an "effective temperature" in units of the true one.

K. Sasaki and S. Amari (J. Phys. Soc. Jpn. 74, 2226 (2005); arXiv:cond-mat/0502017, section 4) conjectured:

* **(i)** R >= 1 for every mirror-symmetric potential V and every force.
* **(ii)** If V is asymmetric with one minimum and one maximum per period, and the maximum lies at distance a > 1/2 to the right of the minimum, then R < 1 exactly on one interval 0 < F < F0 and R >= 1 for all other forces (mirror statement for a < 1/2).

Here, as in the paper, the total potential is V(x) - F x, so F > 0 pushes to the right.

They wrote (section 6) that they were "quite certain" of (i) and that it should be possible to prove it; it was supported by 5 x 10^5 random numerical samples without a violation (section 5.4). Conjecture (ii) they called "partly speculative".

## Result

Both conjectures are false.

1. **Explicit symmetric counterexamples to (i), with guaranteed error bounds** (table below). Piecewise-linear symmetric potentials with several wells per period give R = 0.960, 0.945, 0.900, 0.869 at barriers of 16 to 86 kT, and R = 0.99742 at 12.01 kT. **The barrier can be lower if the potential has many narrow wells.** A comb of m narrow wells cut into a plateau, next to one flat main well with two ramps, violates (i) at 9.90 kT for m = 10, at 8.20 kT for m = 60, at 7.85 kT for m = 130, at 7.55 kT for m = 400 and at 7.40 kT for m = 800 (each certified, R between 0.99926 and 0.99994; all eleven members in `comb_certify.out.txt`). The lowest violating barrier we found falls quickly at first as wells are added (by 0.85 kT from 10 to 20 wells) and then slowly (by 0.15 kT from 200 to 400 and again from 400 to 800); we do not know where it stops. The comb is not the best shape for its number of wells: with ten narrow wells of unequal width, depth and spacing, a shape found by GPT-6 violates (i) at 9.50 kT (R = 0.99487 at F = 15.14142619, certified), and the same shape with all values of V scaled down, and only the force tuned again, still does at 9.25 kT (R = 0.99969 at F = 14.934428, certified) and no longer at 9.20 kT at any force from 0.1 to 60 (numerical), against 9.90 kT for the comb with ten wells (`ten_wells.py`). Unequal wells have not been tried for more than ten wells.
2. **A smooth counterexample inside the family the authors searched.** V(x) = -4 cos(2 pi x) - 3.44 cos(4 pi x) + 1.28 cos(6 pi x) - 5.23 cos(8 pi x) + 1.34 cos(10 pi x) (five cosine terms, height 19.98 kT) at F = 11.4 has R <= 0.99016 (rigorous upper bound; numerically the value is 0.99007). The violation occupies the force window 10.29 < F < 12.26 (numerical). An approximate replay of the authors' random search (their rules as we read them, in double precision, with each potential replaced by 256 straight segments, forces below 0.001 raised to 0.001 and a violation counted when R < 1 - 1e-7; 800,000 samples with five cosine terms) found 2 violations, both with height above 19 kT; refined locally, one leads to this potential (coefficients rounded) and the other, within about half a percent of the largest coefficient, to its upside-down copy shifted by half a period, -V(x + 1/2). (Turning a potential upside down has the same effect on R as reversing the force, so for a symmetric potential it changes nothing; checked numerically.) 1,200,000 samples with three cosine terms found none. Our two hits suggest that their 200,000 five-term samples (2000 coefficient sets, 100 pairs of height and force each) would contain about half a violation on average (95 percent range 0.06 to 1.8; only a guide: it rests on two events, the 100 samples that share one set of coefficients are not independent, and it assumes that our replay samples as their search did), so finding none is not surprising.
3. **One well per period is not enough to save (i).** If V rises on the half period as one long ramp followed by one or more short steep risers, with nearly flat treads in between, V has a single minimum and a single maximum per period, but the tilted landscape V - F x has several wells. Certified examples: R = 0.98798 (height 516 kT), 0.90018 (height 2028 kT). These need very high barriers. The lowest barrier at which a one-well violation was found is 140.2 kT (R = 0.99998, certified; found by the search of a second AI checker, which stalled there and proves nothing about lower barriers).
4. **A leading-order argument, not a proof with error bounds, says that R can be made as small as one likes, also with one well per period; the certified values go down to R = 0.0493.** A staircase with one long ramp and n - 1 short risers (n climbs in all) approaches R = 2/(1 + sqrt(n)); a staircase of n equal steep risers does not (there R is about 1/(2s), far above 1, if the risers together occupy a small length s of the half period). Certified members of the family, at astronomically high barriers (8 x 10^7 to 6 x 10^10 kT): R = 0.8326 (n = 2), 0.4848 (n = 10), 0.1829 (n = 101), 0.0493 (n = 1601). The limit formula rests on a leading-order (Laplace) argument, given below with its status; the listed values are rigorous.
5. **Conjecture (ii) fails already at a barrier of about 4 kT.** For V through (0,0), (0.3,4), (0.6,4.004), (1,0), of height 4.004 kT, the single maximum is at a = 0.6 > 1/2, so (ii) demands R >= 1 for every F < 0. Certified: R - 1 = -0.00108424 at F = -0.1 (and -0.00032446 at F = -0.5, -0.00013158 at F = -0.01), while R - 1 = +0.00159797 at F = +0.1, where (ii) demands a negative sign for small positive F.

In every example a numerical scan over F finds R < 1 in a single window of force and R > 1 outside it. The window is 6 to 26 percent wide (relative to its centre) for the examples with several wells in the table, 2 to 7 percent wide for the comb potentials (`comb_window.out.txt`), 14.3 percent wide for the shape with ten unequal wells at 9.50 kT and 3.6 percent at 9.25 kT (`ten_wells.out.txt`), and 0.02 to 0.24 percent wide for the one-well examples in the table; well above the window R becomes larger than 1, in the high-barrier examples much larger. For the first example of the table R < 1 only for F between about 17.66 and 21.00 (R = 0.960 at F = 20, 2.24 at F = 25); for the 516 kT one-well example only between about 999.17 and 1000.60 (R = 86 at F = 1050). For the example of item 5, R < 1 for F between about -0.52 and 0.

### Certified values (program `examples.py`, output `examples.out.txt`)

Piecewise-linear V through the listed points (x, V); "mirrored" means the half-period list is reflected about x = 1/2. All digits shown are guaranteed (ball arithmetic, radius below 1e-100).

| potential | F | R = D/(mu kT) |
|---|---|---|
| (0,0), (0.45,30), (0.5,6), (0.55,30), (1,0) | 20 | 0.9600805574 |
| (0,0), (0.45,86), (0.5,30), (0.55,86), (1,0) | 80 | 0.9002735150 |
| V at x = 0, 0.05, ..., 0.5: 0, 3.4, 5.5, 6.4, 7.8, 12, 2, 12.01, 2, 12, 1.9; mirrored | 13.1 | 0.9974236887 |
| V at x = 0, 0.05, ..., 0.5: 0, 4.6, 6.8, 7.8, 9.2, 10.3, 16, 4, 15.9, 4.1, 16; mirrored | 17.9 | 0.9449735485 |
| 21 values at x = 0, 0.025, ..., 0.5 (see `examples.py`), height 30; mirrored | 27.4 | 0.8688261600 |
| one well: (0,0), (0.445,475), (0.495,475.01), (0.5,515.91); mirrored | 1000 | 0.9879812230 |
| one well: (0,0), (0.478,1962), (0.498,1962.01), (0.5,2027.71); mirrored | 4000 | 0.9001790544 |
| one well: (0,0), (0.4547,364.3), (0.4998,364.31), (0.5,400); mirrored | 743 | 0.9819761309 |
| one well, height 140.178: (0,0), (0.0067,9.146), (0.0589,23.236), (0.3731,104.036), (0.4208,117.276), (0.4209,123.446), (0.4992,123.447), (0.499201,140.177), (0.5,140.178); mirrored | 251.9 | 0.9999848185 |

## How the numbers are computed

Write U = V - F x and s = U'. Let A and B be the periodic solutions of

    A' = s A + 1,        B' = -s B - 1.

Then B, normalised, is the stationary density; with I = <A> = <B>, J = <A B>, K = <A^2 B> (averages over one period)

    v = 1/I,     mu = J/I^2,     D = K/I^3,     R = K/(I J).

These are the known closed formulas for this problem (A and B are the integrals I+ and I- of Reimann et al., Phys. Rev. Lett. 87, 010602 (2001), and of the paper discussed here, up to a common factor). For piecewise-linear V both equations are solved exactly on each segment. `dmu.py` propagates A forward and B backward, the directions in which nothing is lost to cancellation, in ball arithmetic (python-flint / Arb), so each printed value comes with a rigorous radius. (This covers rounding and evaluation, taking the closed formulas above and the Arb library as correct; statements about whole ranges of F, and all searches, are ordinary numerics.) Several of these values were also obtained by: exact segment integrals of the first-passage formulas in interval arithmetic; a transfer-matrix solution of the tilted generator that does not use these formulas; a lattice master equation, extrapolated; and separate computations by another model (GPT-6) with a program of its own, at 110 and 170 digits and later at 85 and 155. The transfer-matrix program is included (`transfer_matrix.py`). Which method covered which value is listed in `CHECKS.md`.

**Random paths.** One example (the 16 kT potential of the table, F = 17.9) was also checked by a simulation of random paths without a time step (`hop.py`). The walker is followed from kink to neighbouring kink; the probability of each jump and the mean and variance of each waiting time come from the exact exit problem of a single kink with its two neighbouring segments. Only the sequence of kinks is drawn at random; the waiting times enter through their exact conditional means and variances (law of total variance). v and D then follow from the mean and variance of the time to cross one period (renewal theorem), and the mobility from the difference of v at F - 0.5 and F + 0.5 in separate runs. With 24 million crossings per force: v = 0.0259867 +- 0.0000026 against the certified 0.0259830, D = 0.0039248 +- 0.0000013 against 0.0039244, and R = 0.9455 +- 0.0009 against 0.9455 for the same difference quotient (0.9450 with the exact derivative), below 1 by 60 standard errors. This is not a time-stepped simulation of the whole potential, which would cost about 1e13 steps; apart from a short pilot run (see `CHECKS.md`), plain time-stepping was used only to test the single-kink formulas, where at the finer time step it agrees within about 1 percent for the mean waiting times and about 3 percent for their variances (`test_local.py`, `test_local_steep.py`).

**Robustness lemma.** If two continuous potentials differ by at most delta everywhere, their ratios R at the same nonzero force differ by at most the factor e^(8 delta). Reason: I, J and K are integrals of positive exponentials of differences of U over fixed regions (exponents U(x)-U(y); U(z)-U(y); U(x)+U(z)-U(y1)-U(y2)), so a change of V by at most delta changes them by at most the factors e^(2 delta), e^(2 delta), e^(4 delta). Two uses: every inequality R < 1 above survives, at the same force, any deformation of V by less than ln(1/R)/8 everywhere (0.007 kT for R = 0.945), and if the deformation is mirror-symmetric the result is again a counterexample to (i); and a smooth potential is certified through a fine piecewise-linear interpolant (`certify_cos.py`: 8000 nodes, delta <= 1.2e-5).

## Why it happens

Take a force strong enough that the particle practically never hops backward, but with barriers of the tilted landscape still many kT high, so that it hops forward from well to well. Let well k have mean waiting time t_k and let l_k be the distance from that well to the barrier it must climb. One period is then a sum of independent exponential waits, and renewal theory gives

    v = 1/sum t_k,     D = sum t_k^2 / (2 (sum t_k)^3).

To leading order each wait is proportional to exp(barrier of V - F l_k) (the force dependence of the prefactor is neglected), so d t_k/dF = -l_k t_k and mu = sum t_k l_k / (sum t_k)^2. Hence

    R* = sum t_k^2 / ( 2 (sum t_k) (sum t_k l_k) ).

If the tilted landscape has one well and one barrier per period, R* = 1/(2 l) with l <= 1/2, so R* >= 1, with equality when l = 1/2. With several steps, mirror symmetry only bounds the sum of the climbing lengths (at most 1/2) and does not say how it is shared out. Many equal short steps make a regular clock (small D, as in the bound D >= v/(2N) for N steps proved by Koza), while one long step with a suitable waiting time keeps most of the force sensitivity (large mu). For one long step (l close to 1/2, wait tau) and n - 1 short ones (wait 1), R* = (tau^2 + n - 1)/((tau + n - 1) tau), smallest at tau = 1 + sqrt(n), where it equals 2/(1 + sqrt(n)).

Status of this section: the formula for R* is a leading-order statement for barriers and forces tending to infinity in a fixed order (first the barrier scale, then the force relative to it, then the short lengths to zero). The argument was written out and checked by further AI sessions, but explicit error bounds were not derived. At the larger barrier scale in `family.out.txt` (L = 2000 kT per climb) the certified values agree with R* to about 0.1 percent; at L = 50 kT they are still 8 to 76 percent above it. The certified values, not the formula, are what the claim "R can be below 0.05" rests on. The value 2/(1+sqrt(n)) is a few lines from textbook hopping formulas once D is compared with dv/dF instead of v; we did not find it stated.

The comb potentials of Result 1 follow this picture only qualitatively (one slow escape from the main well, many short steps along the plateau). Their narrow wells are so close together that, in a hopping picture of equal neighbouring wells, backward hops between neighbours would be 0.41 (10 wells) to 0.90 (800 wells) times as frequent as forward hops (the ratio exp(-F times the spacing of the wells); an estimate from that picture, not a measured ratio), so the formulas for R* do not apply to them, and their R < 1 rests on the certified values alone.

## What was known, and what we did not find

* The source paper already shows R < 1 for ASYMMETRIC potentials at small force.
* Hayashi and Sasa (arXiv:cond-mat/0409537) prove for this system the lower bound R >= mu/mu0 (mu0 the free mobility); Dechant and Sasa (Proc. Natl. Acad. Sci. 2020, doi:10.1073/pnas.1918386117; arXiv:1804.08250) prove a more general version. The bound is far from tight here (mu is of order 1e-7 in the first example).
* Koza (arXiv:cond-mat/0207203) proves D >= v d/(2N) for hopping through N states per period with exponential waiting times; Fisher and Kolomeisky (arXiv:cond-mat/9903308) had proved the case N = 2 and expected the general one. This is the "clock" half of the mechanism; it concerns v, not dv/dF, and does not give the results above.
* Latorre, Pavliotis and Kramer (arXiv:1208.2150) expand v and D in powers of the force for the dynamics with inertia and note which coefficients vanish for symmetric potentials; in the passages read there is no statement on the sign of D - kT dv/dF.
* Hayashi and Sasa mention that Sasaki had found the earlier, unrestricted conjecture violated for some potential (a 2004 conference talk); the 2005 paper restricts the claim to symmetric potentials, which is the claim refuted here.
* Searches (two rounds, about 70 requests: the works listed as citing the source paper and a related paper, H. Sakaguchi, "Generalized Einstein Relation for Brownian Motion in Tilted Periodic Potential", J. Phys. Soc. Jpn. 75, 124006 (2006), doi:10.1143/JPSJ.75.124006, not all of them read in full; arXiv, Crossref, OpenAlex, Zenodo, GitHub, one public problem board) found no counterexample to (i), no infimum, and no counterexample to (ii). Several keyword searches were refused by the servers and count as not done. The list of works that cite the source paper was read again on 25 December 2026 (14 works in OpenAlex): the newest, U. Seifert, arXiv:2609.21833, of which the abstract was read, proves that the differential mobility of the dynamics with inertia is never negative and does not concern the ratio D/mu. "Not found" is not "new".

## What is not claimed

* No statement about where the violation of (i) begins. 7.40 kT is the lowest barrier at which we have a certified violation (800 narrow wells per period). It comes from local optimisation inside one chosen family, in steps of 0.05 kT, and every widening of the search lowered the value (from 11.8 to 10.2 kT on grids of increasing fineness, 9.75 kT from a better starting shape, then 7.40 kT in the comb family; the grid searches are not included here). The comb family is not optimal either: for ten wells, wells of unequal width and depth lower its 9.90 kT to 9.25 kT (`ten_wells.py`), and this has not been tried for more wells. Nothing here shows that (i) holds below any given barrier.
* For symmetric potentials with ONE well per period no violation is known below a barrier of 140 kT; (i) may be true for one-well potentials of moderate height, or the search may simply have stopped too early.
* That R can be made arbitrarily small is not proved: it is certified down to 0.0493, and beyond that rests on the leading-order argument.
* The one-well examples are mainly of mathematical interest: they need potentials hundreds of kT high, with very steep short risers, and a force tuned to a fraction of a percent.
* Nothing here contradicts the limiting results of the source paper (small force, large force, low potential), nor the general bound R >= mu/mu0.
* No value of R here was confirmed by a time-stepped simulation of the whole potential. One value was confirmed by random paths that hop between the kinks with exact local waiting times (see above and `CHECKS.md`).

## Files

| file | purpose |
|---|---|
| `dmu.py` | v, mu, D, R for piecewise-linear V with rigorous error bounds |
| `examples.py`, `examples.out.txt` | the certified table, the conjecture (ii) values and the window edges |
| `family.py`, `family.out.txt` | the one-well staircase family against 2/(1+sqrt(n)) |
| `certify_cos.py`, `certify_cos.out.txt` | rigorous bound for the smooth five-cosine example |
| `fastR.py`, `search_authors_family.py`, `search_authors_family.json` | replay of the authors' random search (double precision) |
| `refine_cos.py`, `refine_cos.json`, `smooth_window.out.txt` | local refinement and the force window of the smooth example |
| `comb.py`, `comb_scan.py`, `comb_certify.py`, `comb_certify.json`, `comb_certify.out.txt`, `comb_check.py`, `comb_check.out.txt`, `comb_window.py`, `comb_window.out.txt` | the comb family: search for the lowest violating barrier for each number of wells (double precision), the certified members with their exact nodes, a program that recomputes them, and their force windows (`comb_check.py`; `comb_certify.py` needs the search logs that `comb.py` writes, which are not included, and stops without them) |
| `ten_wells.py`, `ten_wells.out.txt`, `transfer_matrix.py` | the shape with ten unequal wells found by GPT-6 (9.50 kT): certified, recomputed with a second program, and lowered to 9.25 kT; `transfer_matrix.py` is the solver of the first check, which uses none of the formulas above |
| `hop.py`, `run_all.py`, `run_all.out.txt` | random-path simulation of the 16 kT example against the certified values |
| `test_local.py`, `test_local_steep.py` and their `.out.txt` | plain time-stepping test of the single-kink formulas used by `hop.py` |
| `CHECKS.md` | who checked what, and what failed along the way |

Run with Python 3.11 or later and `pip install python-flint mpmath numpy scipy numba`:

    python examples.py
    python family.py
    python certify_cos.py "-4,-3.44,1.28,-5.23,1.34" 11.4
    python search_authors_family.py     (a few minutes)
    python run_all.py                   (random paths; about 17 minutes on 12 threads)
    python comb_check.py                (recomputes the certified comb potentials; a few seconds)
    python ten_wells.py                 (the shape with ten unequal wells, two programs; a few seconds)
    python comb.py 90 9.0               (the search for 90 wells from 9 kT down; `comb_scan.py` runs other well counts from its result)

## Licence

Text, data and outputs: Creative Commons Attribution 4.0 International (CC BY 4.0). Programs: MIT licence. See `LICENSE`.
