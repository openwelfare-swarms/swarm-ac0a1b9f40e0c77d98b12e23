# B=6 carry/stride closure prototype (p=37, r=31)

**Status:** `Verified` finite obstruction. The supplied B=6 grid
`A=(0,1)`, `B=(1,9,23)` does **not** close below \(\sqrt6\) once the
lower-digit carry states are represented and the local costs are charged.

## Exact state and transition graph

At stride \(k\in\langle6\rangle=\{1,6,5,30,25,26\}\), define the lower-digit
differences \(c=\sum 6^j(A_{i_j}-B_{j_j})\pmod{31}\).  The local stacked
joint weight slice is
\[
J(c,k)=\begin{bmatrix}
w_b(c+k(A_i-B_j))\\ w_T(c+k(A_i-B_j))
\end{bmatrix}\in\mathbb F_{37}^{4\times3}.
\]
The state is \((c,k,\kappa)\), with kernel type `K2` when \(c=0\) and `K3`
when \(c\ne0\).  Its transition appends one digit:
\[
(c,k,\kappa)\longrightarrow(c+k(A_i-B_j),\,6k,\kappa').
\]
Including the sum carry \(u=\sum6^j(A_{i_j}+B_{j_j})\) gives the full state
\((u,c,k,\kappa)\); both graphs are strongly connected after expanding all
six digit choices.

Exact `F_37` ranks: 6 quotient states have rank 2 (`K2`), and 180 have rank 3
(`K3`).  Expanded over \(u\in\mathbb F_{31}\), the counts are 186 rank-2 and
5,580 rank-3 states (5,766 total).  Every nonzero carry shift is rank 3.

## Spectral certificate

Let \(M\) have edge weight \(r(c)/6\), where \(r(c)=2\) for `K2` and 3 for
`K3`; this normalizes one digit's six-way split.  The exact numerator of the
six-step matrix \(M^6\) is
\[
P = 6^6 M^6,
\]
with 31 carry rows and minimum row sum `19,822,308`.  By Collatz-Wielandt
with positive vector \(\mathbf1\), \(\rho(P)\ge19,822,308\).  Therefore
\[
\rho(M)^6 \ge \frac{19,822,308}{6^6}
 > \frac{6^6\cdot6^3}{6^6}=\rho(\sqrt6)^6,
\]
because `19,822,308 > 10,077,696`.  Thus \(\rho(M)>\sqrt6\); direct power
iteration only displays the approximate value `2.970454589`.

The construction explicitly charges coefficient recovery
(`345` multiplications for the full 31-row table), linear-form formation
(the optimized rank-2 witness costs `14` per state; rank-3 schedules cost
`18..24`), four bilinear products and seven child-scalar references per
state.  These nonnegative charges can only increase the spectral radius of
the rank-attainable matrix.

## Coverage and controls

- Depth 1: 6 paths, 6 distinct residues.
- Depth 2: 36 paths, 20 distinct residues (11 missing, max multiplicity 3).
- Depth 3: 216 paths, 31 distinct residues (max multiplicity 14).
- Exact stacked joint ranks: depth 2 = 7, depth 3 = 12.
- Negative control 1: forcing all carries to rank 2 makes the six-step matrix
  have row sum `2,985,984 < 10,077,696`, i.e. a false \(2<\sqrt6\) pass.
- Negative control 2: projecting a rank-3 slice onto two columns drops its
  rank to 2 but leaves a nonzero discarded column.
- The archived direct oracle reproduces all 33 stored coordinates
  (`1456 M + 528 A`, 0 mismatches).  No two-channel B=6 depth-2/3 parity is
  claimed because the obstruction fires first.

See `scripts/s4_b6_carry_closure.py` and the machine-readable
`reports/s4-b6-carry-closure.json` for the exact sparse matrix, rank table,
charges and controls.

## Advisor record

Two clean finite-ring planning prompts were sent (sessions
`01a2a27c-8d28-7f81-907a-abb44f3eee18` and
`01a2a27d-5e1b-7c91-a57a-aeaba30e8196`).  The advisor returned soft
application-trigger refusals and made no mathematical claim; all results above
are independently computed by the committed script.
