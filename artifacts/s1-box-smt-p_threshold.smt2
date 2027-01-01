(set-logic QF_NIA)
(declare-const B Int)
(declare-const m Int)
(declare-const c Int)
(declare-const p Int)
; Section 4 box B=2: the valid domain requires p > 2 + ceil(max(4,216)^(1/3)).
(assert (= B 2))
(assert (= m (ite (>= (* 2 B) 216) (* 2 B) 216)))
; c = ceil(m^(1/3)): m <= c^3 AND m > (c-1)^3.
(assert (and (<= m (* c c c)) (> m (* (- c 1) (- c 1) (- c 1)))))
; Counterexample search inside the valid domain p>=11 (first prime > 8).
(assert (>= p 11))
(assert (<= p (+ 2 c)))
(check-sat)
