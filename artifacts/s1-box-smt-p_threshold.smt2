(set-logic QF_NIA)
(declare-const p Int)
(declare-const B Int)
(declare-const c Int)
(assert (>= p 7))
(assert (>= B 1))
; Counterexample search: p <= 2 + ceil(max(2B,216)^(1/3)).
; Encode c=ceil(m^(1/3)) by (c-1)^3 < m <= c^3, m>=216 and m>=2B.
(assert (or (and (>= (* 2 B) 216) (>= (* 2 B) (* c c c)) (< (* 2 B) (* c c c)))
            (and (< (* 2 B) 216) (>= 216 (* c c c)) (< 216 (* (+ c 1) (+ c 1) (+ c 1)))
                 (<= (* c c c) 216))))
; force the counterexample inequality p <= 2+c and p>=3+c is impossible
(assert (<= p (+ 2 c)))
(assert (>= p (+ 3 c)))
(check-sat)
