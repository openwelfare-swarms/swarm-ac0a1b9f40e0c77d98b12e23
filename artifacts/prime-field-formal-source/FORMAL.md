# Formal theta doubling over large prime fields

Research draft, 16 December 2026. This PDF includes the geometry of the companion sequential method and a different, exact algorithm for the long sums. All long sums use a fixed finite ring in characteristic p. The formal method proves a proposed asymptotic bound with unspecified constant. The coefficient 2 belongs to the separate sequential draft.

## Build and check

Use TeX Live with newtx and Source Sans, Python 3.10 or later, and NumPy. Run from this extracted directory.

```
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error formal.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error formal.tex
python check_formal.py
```

The output from the checked run is in `formal-results.txt`. Leave Python assertions enabled.

The tests use three fixed, small elliptic curves. They compare the formal series and first derivatives with direct enumeration at every nonconstant level and check support equality. The last curve has a cancellation at an unmarked minimum. They separately verify the shared residue weights and one reduction of signed inputs in dimension two. The tests do not construct a full 81-coordinate formal sum, benchmark the asymptotic algorithm or verify a priority claim.

## Reading route

Sections 1 through 4 prove the summation theorem. Section 5 gives the algorithm outline, the frame identities and the odd period on infinitesimal points. Sections 6 through 10 give the geometric application. The corresponding parts of the companion sequential draft include more background and different options for reconstructing a model of the intermediate variety. The formal method only needs the addition tensor.

