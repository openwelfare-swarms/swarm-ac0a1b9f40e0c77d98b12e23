(set-logic QF_NIA)
(declare-const B Int)
(declare-const m Int)
(declare-const c Int)
(declare-const p Int)
(assert (= B 2))
; m = max(2B, 216), c = ceil(m^(1/3)).
(assert (= m (ite (>= (* 2 B) 216) (* 2 B) 216)))
(assert (and (< (* (- c 1) (- c 1) (- c 1)) m) (<= m (* c c c))))
; Weakened control: allow the out-of-domain value p=7 (valid domain is p>8).
(assert (>= p 7))
(assert (<= p (+ 2 c)))
(check-sat)
