(set-logic QF_NIRA)
(declare-const W Int)
(declare-const q Int)
(declare-const t Real)
(assert (>= W 2))
(assert (>= t 0.0))
(assert (= (* t t t) (to_real W)))
; q = ceil(5 W^(2/3)).
(assert (and (< (to_real (- q 1)) (* 5.0 t t))
             (<= (* 5.0 t t) (to_real q))))
; counterexample to ceil(5 W^(2/3)) <= 6 W^(2/3).
(assert (> (to_real q) (* 6.0 t t)))
(check-sat)
