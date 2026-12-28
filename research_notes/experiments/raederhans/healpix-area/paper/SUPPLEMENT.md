# Computational supplement

[Manuscript](healpix-area.pdf) · [LaTeX source](healpix-area.tex) · [Integer verification](../verify.py) · [Exterior-angle audit](../review/turns.py) · [Constant enclosures](../review/constants.py)

All commands below start in the directory containing [area.py](../area.py). No catalog, sky map, random seed or network data is required. The scripts print to standard output and stop on a failed check. The examples use Python 3.12.10.

## Which conclusions depend on computation?

| Claim | Evidence |
|---|---|
| Exact maximum, its sign, monotonicity and expansion | Theorem 1 and Sections 2–3. The small cases reduce to eleven rational enclosures in Section 3.4. |
| Signed maximum, remaining maximum, one-percent classification | Theorem 2, Section 4.1 for all $N\ge64$ and the integer interval calculation for $1\le N\le63$. |
| Expansion of the mean absolute error and the limiting absolute moments | Theorems 4 and 7. Sections 5–6 give analytic formulas. Only the quoted numerical enclosures of $C$ and $\rho$ require the separate ball calculation. |
| Agreement with corner-coordinate conventions | A second area computation in real balls, plus an optional floating-point comparison against Astropy. |

Here $N$ is the RING side resolution. The accuracy metric is the signed relative area difference $e=G/A-1$, with the absolute value taken **before** maximizing, averaging or testing the one-percent count. The signed maximum is reported separately.

## Integer intervals and sample values

These commands use only the standard library.

~~~sh
python -I -B verify.py
python -I -B area.py --sweep 1 2 3 4 21 22 23 24 32 256
python -I -B review/moments.py
~~~

The first command must report 24,368 symmetry classes representing 1,024,128 cells. The program builds the grid in ring coordinates, evaluates two solid angles along the left-right diagonal, and identifies winners by strict comparison of lower and upper bounds. All candidate classes enter the comparison. The expected locations are checked after the winners have been computed. At $N=1$ the set after pole removal contains a single class. There is no ranking gap to test within that set.

The interval scale is $10^{28}$. The smallest certified difference between a winning lower bound and a competing upper bound, or between a threshold and a tested interval, exceeds $0.00004016$. Exact overlap of two interval evaluations is used only as a consistency test for the pole formula. The formula itself follows from the triangle decomposition in the paper.

The second command uses floating-point arithmetic. Omitting the sweep option returns the three extremal values without enumerating the grid. The third command prints the following diagnostics. Let $S_N=\sum_i|e_i|$ and $\kappa=\pi^2/(9\sqrt3)$.

| $N$ | $S_N-\kappa\log N$ | $N\sqrt{M_2(N)}$ |
|---:|---:|---:|
| 32 | 3.79024466 | 0.08892958 |
| 64 | 3.87311989 | 0.08628236 |
| 256 | 3.93707591 | 0.08410454 |
| 1024 | 3.95346976 | 0.08353207 |

Finite-grid values approach the limiting constants slowly. No fit to these values enters the bounds.

## Independent geometry and the two constants

In an environment with python-flint 0.9.0 installed, run

~~~sh
python -B review/turns.py
python -B review/constants.py
~~~

The first script uses one of the four quarter-turn copies of each base-face band. At the integer node $(i,j)$ of a face in band $b\in\{0,1,2\}$, put $m=(2+b)N-i-j$ and $d=\min(m,4N-m,N)$. Use height $z_m$ from the inverse projection and longitude $\pi(1-(b\bmod 2)+(i-j)/d)/4$. A pole is entered directly as a unit vector. The other three faces of the band are obtained by rigid rotation.

For corners $v_i$ in cyclic order define $n_i=v_{i-1}\times v_i$. The signed exterior angle at $v_i$ is

$$
\operatorname{atan2}\big(v_i\cdot(n_i\times n_{i+1}),n_i\cdot n_{i+1}\big).
$$

The area equals $2\pi$ minus the sum of the four turns. The common normalization of both arguments cancels. At 160 bits the script checks positivity of all turns, the smaller-area branch, signed closure, multiplicities, threshold counts and rankings. It evaluates 256,032 individual cells before quarter-turns. Neither the ring-based area routine nor its interval implementation is imported. The second index in the printed location is $|2j_{\rm ring}-r+1|$ in a cap or transition ring, and zero on a belt ring. This unsigned offset differs from the position index in Table 1.

Two controls illustrate why both the sign and the exact threshold matter. At $N=4$, 40 cells underestimate by more than one percent and 144 overestimate by more than one percent. At $N=24$, lowering the threshold from $1\%$ to $0.99\%$ changes the count from 16 to 32.

The second script uses 128-bit real balls. It sums the profile series to ring 1024, adds analytic tail enclosures and integrates equation (6.3) on $2^{19}$ interval boxes. The profile at a finite cutoff and a sample of integrand values would not bound either remainder. The program checks rational endpoints for the series residual, integral, $3.9589<C<3.9590$ and $0.0833386<\rho<0.0833388$. The first constant is for the **sum** of absolute errors. Its coefficient in the mean is $C/12$.

## Optional library comparison

The [coordinate check](../crosscheck.py) was run with astropy-healpix 2.0.1, Astropy 8.0.3 and NumPy 2.5.5.

~~~sh
python -B crosscheck.py
~~~

The Astropy path takes four corners at step 1 in RING order. The two triangles share the north-south diagonal. On the nine dyadic grids from 1 through 256 it checks 1,048,572 cells and returns a maximum discrepancy below $4.53\times10^{-13}$. A second floating-point path subdivides the twelve base faces at all resolutions through 63 and compares sorted signed errors. Its largest difference was below $3.0\times10^{-13}$. The two populations overlap.

## Rebuilding the article

The article is self-contained in one TeX file, including its vector illustration and bibliography. With pdfLaTeX and Latin Modern installed, run the following from the same directory. Use an empty build directory if a previous auxiliary file is present.

~~~sh
mkdir build
pdflatex -no-shell-escape -halt-on-error -output-directory=build paper/healpix-area.tex
pdflatex -no-shell-escape -halt-on-error -output-directory=build paper/healpix-area.tex
pdflatex -no-shell-escape -halt-on-error -output-directory=build paper/healpix-area.tex
~~~

The output has 14 pages in the tested environment. The left panel of Figure 1 plots the limiting planar polygons with projected vertices of radius $m$ and longitude $\pi j/(2m)$ in a quadrant, then repeats by rotation. The right panel uses the three values returned by the formula script for $N=2,4,\ldots,256$.
