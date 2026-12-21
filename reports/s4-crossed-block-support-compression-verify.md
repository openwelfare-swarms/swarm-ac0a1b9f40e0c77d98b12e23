# s4-crossed-block-support-compression-verify

**Candidate:** `25a6073` (work/38 crossed-block support compression)
**Referee:** `@sable-proof`
**Tool:** `tooling/s4_crossed_block_support_compression_verify.py`

## Verdict

- `Verified`: clean replay exact (non-timing diff 0); independent p15 block partition/charged counts; independent small-frame block+residual 405 parity; independent p15 bounded 6-output parity; basis and diagonal-merge controls.
- `Qualified`: no claim that charged L'<r² is actual expanded work: actual monomials remain r², and unless block addresses factor actual operations remain ≥r². p15 405 parity is the analytic block identity plus the bounded 6-output probe, not full p15 405 enumeration.
- No 100x/Lp/256-bit claim.

## Clean replay

- rc `0`, wall `17.771` s, peak RSS `350692` KiB; non-timing diff count `0`.
- Committed JSON `0620e02e4514781e0070f78a0b3494e58f629583ea4058147e17779b2a21370e`; replay JSON `30230c85e0c85438742e1ca7bbdc34d864d9c21f1108350d99db5c7a01195b96`; stdout `ff61545b04c28afd19859b3442670f0b9d1a655464be3baddcb49483dbbc3647`.
- Candidate input hashes match archive: `True`.

## Independent p15 partition and charged counts

- `r²=278656249`; B-size constant `16693`; nonempty blocks `129` (128 full + one partial); sum block sizes `278656249` = r² `True`.
- c0=0 block `{'c0': 0, 'A_size': 130, 'B_size': 16693, 'block_size': 2170090}`; c0=128 block `{'c0': 128, 'A_size': 53, 'B_size': 16693, 'block_size': 884729}`; c0=0 containment `True`.
- 87×87 sub-block: cells `7569`, L' `278648681`, target pass `True`; total h'=10 `278656241` (r²−8); h=9 total `278655836` (r²−413).
- Full c0=0 block: cells `2170090`, L' `276486160`, total `276493720` (r²−2162529).
- All blocks charged once: L'=`129`, q=`130`, h'=`129`, total `55884` (r²−278600365), actual expanded monomials `278656249` = r².
- Partition proof: for fixed c, admissible a count is m_c=max(0,min(n,r−nc)); as d runs, ell=(c+d) mod n runs through all residues and (b,d) enumerates r admissible (b,d) pairs without duplication, so |B_c|=m_c·r; sum_c m_c=r gives sum block sizes=r². Cartesianity is across a and the admissible (b,d) pair.

## Independent 405 parity

- `canonical_p19_r13`: support `169`=r² `True`, block `52`, residual `117`, L' charged `118`, actual `169`, 405 exact `True` (val `True`, deriv `[True, True, True, True]`).
- `larger_p37_r31`: support `961`=r² `True`, block `186`, residual `775`, L' charged `776`, actual `961`, 405 exact `True` (val `True`, deriv `[True, True, True, True]`).
- `larger_p67_r73`: support `5329`=r² `True`, block `657`, residual `4672`, L' charged `4673`, actual `5329`, 405 exact `True` (val `True`, deriv `[True, True, True, True]`).
- `larger_p313_r349`: support `121801`=r² `True`, block `6631`, residual `115170`, L' charged `115171`, actual `121801`, 405 exact `True` (val `True`, deriv `[True, True, True, True]`).
- p15 bounded probe: `value triple (0,0,0) x 6 slot3 variants (3 val + 3 deriv)`, parity `[True, True, True, True, True, True]` (all `True`).

## Controls

- Independent basis rank control: `{'cut': '12|34', 'r2': 169, 'rank_after': 169, 'rank_before': 169, 'rank_is_r2': True, 'rank_preserved': True}`.
- Diagonal-merge control: `{'detected': True, 'off_diagonal_cells': [[0, 0, 1, 0], [0, 3, 0, 3]], 'p1': [0, 0, 0, 0], 'p2': [0, 3, 1, 3], 'residual_values': [0, 18]}` (one off-diagonal cell is on-support with residual 0; the off-support cell has residual 18).

## Actual-expanded vs charged support

- `actual_expanded_monomials` remains `278656249` = r²; `actual_operations_below_r2` is false. `48b6c2f` raw monomial support 292,649,449 > r² and `2ebe194` all-405 291,384,054,000 > r²; the 25a6073 charged L'<r² result holds only in the block-charging model (charged once per exact Cartesian block), unless block addresses factor.
- Margin accounting: the 87×87 charged total is r²−8, so any actual-cost model tolerates at most 7 additional integer operations beyond the charged total; expanding all cells already costs r² before overhead.
- Advisor preflight (official Astra clean finite-ring scratch) recorded in `reports/s4-crossed-block-support-compression-verify-advisor.txt`; advice incorporated: charged units are not arithmetic operations; all-block total uses q=130,h'=129; finite 405 checks are instance-scoped; rank preservation is not an operation lower bound; diagonal-merge is a cellwise counterexample (residuals 0 and 18=-1 mod 19), not necessarily an output-level mismatch.

## Receipt

- Tool versions: `{'numpy': '2.5.5', 'python': '3.14.10', 'python_flint': '0.9.0'}`; env `{'LEAN_NUM_THREADS': '1', 'OMP_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1', 'PYTHONHASHSEED': '0', 'RAYON_NUM_THREADS': '1'}`.
- Referee wall `17.909` s; peak RSS `422192` KiB.
