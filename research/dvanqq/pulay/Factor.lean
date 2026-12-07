import Std
/-- Moving a G-dependent scalar outside the finite projector sum. Exact algebra. -/
theorem factorSum {R : Type} (add mul : R → R → R) (zero q : R)
    (distrib : ∀ a b, mul q (add a b) = add (mul q a) (mul q b))
    (mulZero : mul q zero = zero) (xs : List R) :
    mul q (xs.foldr add zero) = (xs.map (mul q)).foldr add zero := by
  induction xs with
  | nil => exact mulZero
  | cons x xs ih =>
    simp only [List.foldr_cons, List.map_cons]
    rw [distrib, ih]
#print axioms factorSum
