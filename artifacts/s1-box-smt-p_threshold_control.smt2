(set-logic QF_NIA)
(declare-const B Int)
(declare-const m Int)
(declare-const c Int)
(declare-const p Int)
(assert (= B 2))
; m = max(2B, 216), and c = ceil(m^(1/3)) via m <= c^3 < (c+1)^3.
; The equivalent pair m <= c^3 AND m > (c-1)^3 is used here.
(assert (= m (ite (>= (* 2 B) 216) (* 2 B) 216)))
(assert (and (<= m (* c c c)) (> m (* (- c 1) (- c 1) (- c 1)))))
; Non-vacuous weakened control: allow p=7 (out-of-domain, since valid p>8)
; and p <= 2+c. This is satisfiable with c=6, p=7 or 8.
(assert (>= p 7))
(assert (<= p (+ 2 c)))
(check-sat)
