(set-logic QF_NIA)
(declare-const W Int)
(declare-const b Int)
(assert (>= W 2))
(assert (>= b 2))
; b = ceil(W^(1/3)) encoded by (b-1)^3 < W <= b^3.
(assert (and (< (* (- b 1) (- b 1) (- b 1)) W) (<= W (* b b b))))
; counterexample to ||w|| <= 3 sqrt(d) W^(2/3), equivalently
; (W+b^2)^3 > 27 b^3 W^2.
(assert (> (* (+ W (* b b)) (+ W (* b b)) (+ W (* b b)))
           (* 27 b b b W W)))
(check-sat)
