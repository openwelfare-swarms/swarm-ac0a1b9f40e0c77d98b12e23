# Computing the ordered H₀ bins by two matrix products

**Scope.** This gives an exact subquadratic algorithm in r for the whole array. The large schedule is a formula evaluation. Only the small controls and the stated P64 windows were run. The algorithm misses the 1,138,695,161 gate target by a wide margin. The C++ test kernel is for the replay sizes. It is not configured to allocate the theoretical matrices.

## Interval and bins

I use independent raw integer axes \([0,N)\), \(N=2^{69}\), with the original four forms on their residues. For \(r=9223372043186831161\),
\[
 N=63r+9223371637935288569,\qquad
 \Delta=64r-N=405251542592.
\]
The multiplicity is \(64-[r-\Delta\le x<r]\). Using 8 and 7 on the entire interval would give the old \(2^{66}\) problem. The nonzero leading limits in descending place order are

* period, 8, 5, 57, 26, 55, 60, 57
* reversed tail, 5, 57, 26, 55, 60, 57.

For each term \((M,u,\beta)=(r,x,64),(\Delta,r-1-x,-1)\), and nonzero digit \(\ell\) of M at place \(k\), set \(a=\lfloor M/64^{k+1}\rfloor64^{k+1}\). The tag \(i=64I+d\) of root I and digit d covers residues
\[
 D_i=\{x:0\le x<r,\;\;a+d64^k\le u<a+(d+1)64^k\}.
\]
Keep all \(0\le d<64\), including padding. Use \(\beta_I[d<\ell_I]\) only on readout. The corrected axis character counts are 13, 21, 39, 77, 154, 308, 616. The matrix algorithm bypasses the character tree when constructing its input.

Let \(E(s,h)\) be the ordered 405-vector at one address. The index is \(81j+u_0+3u_1+9u_2+27u_3\), where j=0 is the value and j=1..4 replaces factor j−1 by dF. Compute all
\[
 H_0[i,j]=\sum_{s\in D_i,\ h\in D_j}E(s,h).
\]
No transpose folding or extra scalar multiplicity is assumed. Empty bins have known zero outputs.

Partition each axis at the clipped endpoints of every \(D_i\). Labels for each of the 647 resulting intervals are constant. Split each interval into consecutive segments of length at most n. A segment is stored as (start, length, list of incident tags). Each tile z is an ordered pair of segments with starts \(s_z,h_z\) and lengths \(u_z,v_z\). Form just one vector per tile and add it to every pair of incident tags. For a large count of segments generate them in batches from the 647 intervals. Never store a list of every tile.

## The contraction

Write the raw forms as \(L_i(s,h)=a_i s+b_i h\), \(V_t=V_2(F(t))\), \(\dot V_t=dV_2(F(t),dF(t))\). Let \(J=K_{:,2}\) denote the supplied last output slice and \(C_t=F_2(t)\). Then
\[
 J(V_u,V_v)=F(u+v)C_{u-v},\qquad
 J(\dot V_u,V_v)+J(V_u,\dot V_v)=2dF(u+v)C_{u-v}.
\]
The difference variations have opposite signs and cancel. The numerical J is symmetric in its input indices. The second pass can equivalently use the transposed slice.

For a tile set \(g_i(z)=(a_i s_z+b_i h_z)/2\bmod r\), and use the two inputs
\[
 U_i=g_i(z)+a_i x,\quad W_i=g_i(z)+b_i y,\qquad
 0\le x<u_z,\quad0\le y<v_z.
\]
Their sum is \(L_i(s_z+x,h_z+y)\). Their difference is \(a_i x-b_i y\), independent of z. Thus only **one** correction matrix is needed for all tiles:
\[
 R_{xy}=\left(\prod_{i=0}^3 C_{a_i x-b_i y}\right)^{-1},
 \quad 0\le x,y<n.
\]
Define \(P_{xz}=\bigotimes_i V_{U_i}\), \(Q_{yz}=\bigotimes_i V_{W_i}\), padded by zero beyond the actual segment lengths. Superscript \([j]\) replaces the j-th lift by its tangent. Flatten each feature using \(\alpha=\alpha_0+6\alpha_1+36\alpha_2+216\alpha_3\). Concatenate z and \(\alpha\) into column \(1296z+\alpha\). Use the **undifferentiated** matrix operands
\[
 Y=RQ,\qquad X=R^\top P.
\]
With \(\mathcal J=J^{\otimes4}\), the exact tile value and variations are
\[
 T_z^{0}=\sum_{x<u_z}\mathcal J(P_{xz},Y_{xz}),
\]
\[
 2T_z^{j+1}=\sum_{x<u_z}\mathcal J(P_{xz}^{[j]},Y_{xz})
             +\sum_{y<v_z}\mathcal J(X_{yz},Q_{yz}^{[j]}).
\]
This follows by expanding either product once and applying the two displayed K identities. Bilinearity applies also to the dense response \(X\) or \(Y\). The two passes share their undifferentiated responses across all derivative slots. Scatter sums of the unhalved variations, then multiply by the half once per occupied output. Individual x,y pairs within each tile are never visited by the contraction. The correction step visits n² **local offsets just once**, shared by the entire set of tiles.

Pivots are nonzero under the supplied paired law. The nonzero support contains 0,1 and is closed under taking half-sums and half-differences. Halving permutes the support, so addition preserves it. Hence the support is the entire group. If \(C_t=0\) for nonzero t, reflection gives \(F(-t)=-F(t)\). Comparing the laws at \((t,t)\) and \((t,-t)\) gives \(F(2t)\parallel F(0)\). Comparing \((x,2t)\) to \((x,0)\) then makes every row proportional to the origin, contrary to the seed. This argument assumes the supplied identities. It is not an exhaustive P64 period test.

## Field ledger

All counts include multiplications by the actual K constants. No length-r table or group of precomputed bin values is used by the candidate. A field add/subtract costs one and a square or product costs one. The two inputs K and the normalized seed are supplied. The index modulus r and the field modulus p are distinct.

Let m be the segment count, u the number of singleton segments, \(Z=m^2\), \(D=1296\), \(E=m r\), \(S=m(m-u)\), \(w=\operatorname{bitlength}(r-1)\) and \(f=\operatorname{bitlength}(p-2)+\operatorname{popcount}(p-2)-2\). For a restricted window replacing r by its window length in E gives the small-test count. Inversions use exactly f products. The program uses full-width binary consecutive-pair ladders to generate random starts. The two consecutive rows give the even output from one doubling and the odd from the pair with difference −1. The two derivative contributions to the odd step are summed before scaling. Equal arguments require one derivative because \(dF_2(0)=0\). A fixed shift along an edge uses its two previous rows and the pivot at the earlier row. Four simultaneous pivots use one inverse and nine products.

* Setup is \(2f+31\) products and 13 additions for the two initial lifted rows and scalings. There are 8w full bit steps for the shifts and 16 slice precontractions of 16 products and 2 additions each.
* Each full bit costs (196,80), value-only (79,26), in multiplication/addition order. The correction matrix uses \(8nw\) value-only bits, \(n(n-2)\) value advances costing \((f+101,44)\), and n lines each costing \(6n-3+f\) products for products and batch inversion.
* The two edge sets share their first row. They use \(4(Z+2S)w\) full bits, \(2(E-Z-S)\) full advances costing \((f+265,168)\), and \(2E\) tensor products of 1368 multiplications each.
* For batch size b, the number of square multiplications, including both passes and last-panel zero padding, is
\[
 2\left(\lfloor Z/b\rfloor\lceil Db/n\rceil+\lceil D(Z\bmod b)/n\rceil\right).
\]
For \(n=t2^k\), Winograd's seven-product recursion with 15 matrix additions and classical t by t leaves costs exactly
\[
 M=t^3 7^k,\qquad A=(t-1)t^2 7^k+5(t^2 7^k-n^2)
\]
per square product. The host test uses loops over entries of the small **transformed matrices** only at the bottom.
* Precontracting both value and derivative slices for the four factors costs (128,16) per active edge row, 2E in total. Each mode has \(216,108,54,27\) six-entry fibers, respectively. Process \(2,3,4,5\) channels in the first pass, \(2,3,4,4\) in the second. Hence \((1107+1080)E\) applications of a sparse 3 by 6 map, each (14,11). Tile accumulation costs \(729E\) additions. With l total axis tag memberships across segments and h occupied axis tags, scatter takes \(405l^2\) additions and final scaling \(324h^2\) multiplications.

## Size at the requested endpoint

For the canonical ordered bins take \(n=11\cdot2^{42}=48378511622144,\ b=\lfloor n/1296\rfloor\). Then m=191295, u=57, l=193943, h=658. There are 36593777025 tiles and \(1296Z\le n\), so one square multiplication serves each pass. The two products and all other stages together cost

* 830473410341984037846045978374968816461 field multiplications
* 1132463740816846480132890256071730343870 field additions/subtractions
* **1962937151158830517978936234446699160331 field operations**.

With \(n=\Theta(r^{2/3})\) and fixed number of forms this gives \(O(r^{(2/3)\log_2 7}+r^{4/3}\operatorname{polylog}(pr))\), leading exponent about 1.87157 for comparable p and r. There is no point-pair traversal of the literal square or the full residue square in the production of these sums. This growth rate is far above the earlier sub-square-root goal.

One matrix alone takes 18723843094191376657849253888 bytes at 8 bytes per element. The large schedule is formal. The ledger also gives a memory-reduced model at width 5632, with an arithmetic cost of about \(1.71\cdot10^{41}\) gates. That model batches four tiles at a time. A conservative field-word allocation is \(12n^2+(2592+144)nb+405b+405h^2+65536\), including two correction orientations, matrix buffers, depth-first recursive workspace, edge rows, accumulators and fixed scratch. Table-free streaming of the segment pairs needs only the 647 interval descriptors, current tag lists and a batch of indices. The field model counts 3 address operands per binary gate separately in plan.json. No conversion of integer planning, memory traffic or CPU time into field gates is assumed. The test C++ uses small compile-time matrices, test-size counters and an explicit segment list. A blocked host implementation would need heap-managed buffers, streaming indices and wider counters.

## Literal leading-digit version

If the desired bins are directly those of the original \(2^{69}\)-long axis, take \(L=2^{66}=8r-\delta\) with \(\delta=50656442824\). The d-th raw digit interval is \([dL,(d+1)L)\), \(0\le d<8\). Its residue multiplicity is \(8-[x\in D_d]\), where
\[
 D_d=[r-(d+1)\delta,r-d\delta),\qquad D_8=[0,r-8\delta).
\]
The nine intervals partition one period. Apply the same matrix algorithm to their 81 ordered rectangles to obtain \(Y_{ij}\). Set \(Y=\sum_{i,j}Y_{ij}, R_i=\sum_jY_{ij}, C_j=\sum_iY_{ij}\). The active raw bins are
\[
 H^{\rm raw}_{de}=8(8Y-R_d)-8C_e+Y_{de}.
\]
Summing these 64 bins gives the full requested period-weighted result. The extra charge from Y is \(17\cdot405\) multiplications and \(280\cdot405+2\) additions to get all raw bins, followed by \(63\cdot405\) additions for the total. This version does not emit the 169-root canonical arrays. The two conventions are distinct. Both are counted in plan.json.

## Reproduction

Extract this directory and run each check separately with Python 3 and g++ supporting C++17.

    python3 -IBS verify.py /home/prop_/projects/omarchy-inbox plan
    python3 -IBS verify.py /home/prop_/projects/omarchy-inbox p67
    python3 -IBS verify.py /home/prop_/projects/omarchy-inbox p64-cut

The test compiler writes only to a temporary directory. The four original input files are K-LAW-ORDERED-DEPTH-CONTEXT.md, K-LAW-FOURFOLD-FRAME-CONTEXT.md, K-LAW-SELECTOR-CONTEXT.md and s15-p64-K-seed.json. The earlier reconstructed P67 control seed is explicitly specified in verify.py. No reference CSV is loaded. All C++ scalar arithmetic is metered and checked against the formula. Each numerical comparison uses a separate Python direct-product oracle. Only the oracle visits every pair in the small testing domain.

* P67 with N=558 and N=2^69 each passed all 5625 occupied bins, 2278125 scalar coordinates per case. Both weighted 405-vectors matched. A separate nine-interval identity test used 4632 literal entries per axis and verified all 64 raw bins.
* The P64 test uses four windows with 67 positions in total, including both sides of the cutoff. The 289 occupied bin intersections, 117045 scalar coordinates, matched. One of these is the **entire** ordered bin (824,824), since root 12, digit 56 covers precisely \([r-\Delta,r-\Delta+64)\). Its vector is recorded under complete_bin_824_824 in p64-cut.json. The other entries in the window check generally represent restricted sums. The full P64 matrix calculation was not run.
