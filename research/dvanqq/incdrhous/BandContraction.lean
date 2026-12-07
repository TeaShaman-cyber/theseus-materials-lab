import Std

/-- Exact algebra only: sequential AXPY updates equal the ordinary
    transpose matrix-product entry, for commuting scalar multiplication. -/
theorem bandContraction {R I : Type} (add mul : R → R → R) (zero : R)
    (assoc : ∀ a b c, add (add a b) c = add a (add b c))
    (leftZero : ∀ a, add zero a = a)
    (rightZero : ∀ a, add a zero = a)
    (mulComm : ∀ a b, mul a b = mul b a)
    (coeff wave : I → R) (indices : List I) :
    indices.foldl (fun acc j => add acc (mul (coeff j) (wave j))) zero =
      indices.foldr (fun j acc => add (mul (wave j) (coeff j)) acc) zero := by
  have invariant : ∀ (js : List I) (acc : R),
      js.foldl (fun a j => add a (mul (coeff j) (wave j))) acc =
        add acc (js.foldr (fun j a => add (mul (wave j) (coeff j)) a) zero) := by
    intro js
    induction js with
    | nil =>
      intro acc
      simp only [List.foldl_nil, List.foldr_nil, rightZero]
    | cons j js ih =>
      intro acc
      simp only [List.foldl_cons, List.foldr_cons]
      rw [ih, assoc, mulComm (coeff j) (wave j)]
  rw [invariant, leftZero]

#print axioms bandContraction
