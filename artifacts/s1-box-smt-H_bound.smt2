(set-logic QF_NIA)
(declare-const d Int)
(declare-const b Int)
(declare-const H Int)
(assert (>= d 2))
(assert (>= b 2))
; H = floor(d (4b^2)^2 / 24).
(assert (and (<= (* 24 H) (* d (* 4 b b) (* 4 b b)))
             (< (* d (* 4 b b) (* 4 b b)) (* 24 (+ H 1)))))
; counterexample to H <= d b^4.
(assert (> H (* d (* b b) (* b b))))
(check-sat)
