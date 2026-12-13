prelude
import Init.Data.Int.Basic

/- Rational comparisons below have their positive denominators cleared.
   m,c have weight one and d (the added matter stiffness) has weight two.
   Int.subNatNat keeps negative differences, including the last Fock row. -/
namespace CavityQed

-- Small arithmetic lemmas keep the proof terms independent of propext.
private theorem addMul (a b c : Nat) : (a + b) * c = a * c + b * c := by
  rw [Nat.mul_comm, Nat.mul_add, Nat.mul_comm c a, Nat.mul_comm c b]

private theorem mulAssoc (a b c : Nat) : a * b * c = a * (b * c) := by
  induction c with
  | zero => rfl
  | succ c ih => rw [Nat.mul_succ, ih, Nat.mul_succ, Nat.mul_add]

private theorem cancel (a b : Nat) : a + b - b = a := by
  induction b with
  | zero => rfl
  | succ b ih => rw [Nat.add_succ, Nat.succ_sub_succ, ih]

private theorem truncated (a b : Nat) : b - (a + b) = 0 :=
  Nat.le_antisymm
    (Nat.le_trans (Nat.sub_le_sub_right (Nat.le_add_left b a) _) (Nat.le_of_eq (Nat.sub_self _)))
    (Nat.zero_le _)

private theorem surplus (a b : Nat) : Int.subNatNat (a + b) b = ↑a := by
  unfold Int.subNatNat
  rw [truncated, cancel]
  rfl

private theorem deficit (a b : Nat) : Int.subNatNat a (a + b) = -(↑b : Int) := by
  rw [Nat.add_comm]
  unfold Int.subNatNat
  rw [truncated, cancel]
  cases b <;> rfl

private theorem negative {a b : Nat} (h : a < b) : Int.subNatNat a b < 0 := by
  let ⟨k, he⟩ := Nat.le.dest h
  rw [← he, Nat.succ_add, ← Nat.add_succ, deficit]
  cases k <;> exact Int.NonNeg.mk _

private theorem positive {a : Nat} (h : 0 < a) : 0 < (a : Int) := by
  let ⟨k, he⟩ := Nat.le.dest h
  rw [← he, Nat.succ_add, Nat.zero_add]
  change Int.NonNeg (Int.subNatNat (k + 1) 1)
  rw [surplus]
  exact Int.NonNeg.mk _

private theorem expandGap (y t : Nat) :
    (y+t)*(y+t) + y*y = t*t + ((y+t)*y + y*(y+t)) := by
  rw [Nat.mul_add, addMul y t t, Nat.mul_add y y t,
      Nat.add_comm (y*t) (t*t), Nat.add_left_comm ((y+t)*y) (t*t),
      Nat.add_assoc (t*t), Nat.add_assoc, Nat.add_comm (y*t) (y*y)]

-- Opposite signs give the smaller of the two cross terms.
theorem squareIdentity (x y : Nat) :
    Int.subNatNat (x*x + y*y) (x*y + y*x) = Int.subNatNat x y * Int.subNatNat x y := by
  cases Nat.le_total x y with
  | inl h =>
    let ⟨t, ht⟩ := Nat.le.dest h
    rw [← ht, Nat.add_comm (x*x), Nat.add_comm (x*(x+t)), expandGap, surplus, deficit]
    cases t <;> rfl
  | inr h =>
    let ⟨t, ht⟩ := Nat.le.dest h
    rw [← ht, expandGap, surplus, Nat.add_comm y t, surplus]
    rfl

theorem completedSquare (p q u : Int) :
    0 ≤ p*p + (q + u)*(q + u) := by
  generalize q + u = z
  cases p <;> cases z <;> exact Int.NonNeg.mk _

-- At p = 0 and q = -u, removing u² leaves -u². Its magnitude
-- exceeds any prescribed bound when u is allowed to increase.
theorem omittedDrift (bound : Nat) :
    let u := bound + 1
    Int.subNatNat (u*u) (u*u + u*u) = -(↑(u*u) : Int) ∧ bound < u*u := by
  refine ⟨deficit _ _, ?_⟩
  exact Nat.lt_of_lt_of_le (Nat.lt_succ_self bound)
    (by rw [Nat.mul_succ, Nat.add_comm]; exact Nat.le_add_right _ _)

-- offSq is the square of the symmetric off-diagonal, so it can
-- be rational even when that entry is irrational.
def determinant (a c offSq : Nat) : Int := Int.subNatNat (a * (c*c)) offSq

theorem pfDeterminant {m c : Nat} (d : Nat) (hm : 0 < m) (hc : 0 < c) :
    determinant (m*m + d) c (d * (c*c)) = ↑(m*m * (c*c)) ∧
    0 < determinant (m*m + d) c (d * (c*c)) := by
  unfold determinant
  rw [addMul, surplus]
  exact ⟨rfl, positive (Nat.mul_pos (Nat.mul_pos hm hm) (Nat.mul_pos hc hc))⟩

theorem omittedStable {m c d : Nat} (hc : 0 < c) (h : d < m*m) :
    0 < determinant (m*m) c (d * (c*c)) := by
  let ⟨k, he⟩ := Nat.le.dest (Nat.mul_lt_mul_of_pos_right h (Nat.mul_pos hc hc))
  unfold determinant
  rw [← he, Nat.succ_add, ← Nat.add_succ, Nat.add_comm (d * (c*c)), surplus]
  exact positive (Nat.succ_pos _)

theorem omittedThreshold (m c : Nat) : determinant (m*m) c (m*m * (c*c)) = 0 := by
  have e := surplus 0 (m*m * (c*c))
  rw [Nat.zero_add] at e
  exact e

theorem omittedInstability {m c d : Nat} (hc : 0 < c) (h : m*m < d) :
    determinant (m*m) c (d * (c*c)) < 0 :=
  negative (Nat.mul_lt_mul_of_pos_right h (Nat.mul_pos hc hc))

-- In the alternative parametrisation d*c = l²*m², the omitted
-- determinant equals m²*c² - m²*c*l² and its threshold is l² = c.
theorem rescaledInstability {m c l : Nat} (hm : 0 < m) (hc : 0 < c) (h : c < l*l) :
    determinant (m*m) c (m*m * (c * (l*l))) < 0 :=
  negative (Nat.mul_lt_mul_of_pos_left (Nat.mul_lt_mul_of_pos_left h hc) (Nat.mul_pos hm hm))

-- The diagonal TRK sum loses its upward transition at the cutoff.
-- Set r = 0 for the sum, r = w for its defect. The row index starts at zero.
def trkRowMinus (n j w r : Nat) : Int :=
  Int.subNatNat (if j + 1 < n then (j + 1)*w else 0) (j*w + r)

theorem fockInterior {n j : Nat} (w : Nat) (h : j + 1 < n) :
    trkRowMinus n j w 0 = ↑w ∧ trkRowMinus n j w w = 0 := by
  unfold trkRowMinus
  rw [ite_eq_left h, Nat.succ_mul, Nat.add_zero, Nat.add_comm (j*w) w, surplus]
  have e := surplus 0 (w+j*w)
  rw [Nat.zero_add] at e
  exact ⟨rfl, e⟩

theorem fockBoundary (k w : Nat) :
    trkRowMinus (k + 1) k w 0 = -(↑(k*w) : Int) ∧
    trkRowMinus (k + 1) k w w = -(↑((k+1)*w) : Int) := by
  unfold trkRowMinus
  rw [ite_eq_right (Nat.lt_irrefl _), Nat.succ_mul, Nat.add_zero]
  have e (a : Nat) : Int.subNatNat 0 a = -(↑a : Int) := by
    have h := deficit 0 a
    rw [Nat.zero_add] at h
    exact h
  exact ⟨e _, e _⟩

theorem fockNegative {k w : Nat} (hk : 0 < k) (hw : 0 < w) :
    trkRowMinus (k + 1) k w 0 < 0 := by
  unfold trkRowMinus
  rw [ite_eq_right (Nat.lt_irrefl _), Nat.add_zero]
  exact negative (Nat.mul_pos hk hw)

def modeSumSq (m c d : Nat) : Nat := (m+c)*(m+c) + d

-- 4 Var(p)² has denominator S² = (m+c)² + d.
theorem squeezing (m c d : Nat) : (m+c)*(m+c) ≤ modeSumSq m c d :=
  Nat.le_add_right _ _

-- 4 Var(q) Var(p) - 1 has numerator c*d over m*S².
theorem uncertainty (m c d : Nat) :
    (m+c) * (m*(m+c) + d) = m * modeSumSq m c d + c*d ∧
    m * modeSumSq m c d ≤ (m+c) * (m*(m+c) + d) := by
  have e : (m+c) * (m*(m+c) + d) = m * modeSumSq m c d + c*d := by
    unfold modeSumSq
    rw [Nat.mul_add, ← mulAssoc, Nat.mul_comm (m+c) m, mulAssoc,
        addMul m c d, Nat.mul_add m ((m+c)*(m+c)) d, Nat.add_assoc]
  rw [e]
  exact ⟨rfl, Nat.le_add_right _ _⟩

theorem displacement (m c d : Nat) :
    m * (m * modeSumSq m c d) ≤ (m*(m+c) + d) * (m*(m+c) + d) := by
  have h := Nat.mul_le_mul_left m (uncertainty m c d).2
  rw [← mulAssoc m (m+c)] at h
  exact Nat.le_trans h (Nat.mul_le_mul_right _ (Nat.le_add_right _ _))

-- At fixed d, multiplying the derivative by 2*S*(S+m+c) gives
-- (m+c)² - S². The multiplier is positive for m,c > 0.
theorem frequencySign (m c d : Nat) :
    Int.subNatNat ((m+c)*(m+c)) (modeSumSq m c d) = -(↑d : Int) ∧
    Int.subNatNat ((m+c)*(m+c)) (modeSumSq m c d) ≤ 0 := by
  unfold modeSumSq
  rw [deficit]
  exact ⟨rfl, by cases d <;> exact Int.NonNeg.mk _⟩

-- Binary64 spacing on [2^54, 2^55) is four. Round integer inputs
-- in this binade to the closest grid point, breaking ties to even.
def nearest54 (n : Nat) : Nat :=
  let k := n / 4
  if n % 4 < 2 ∨ (n % 4 = 2 ∧ k % 2 = 0) then k * 4 else (k + 1) * 4

theorem cancellation :
    let t := (134217728 : Nat) * 134217728
    t = 4 * 4503599627370496 ∧
    nearest54 (t + 1) = t ∧
    Int.subNatNat (t + 1) t = 1 ∧ Int.subNatNat (nearest54 (t + 1)) t = 0 := by
  decide

#print axioms addMul
#print axioms mulAssoc
#print axioms cancel
#print axioms truncated
#print axioms surplus
#print axioms deficit
#print axioms negative
#print axioms positive
#print axioms expandGap
#print axioms squareIdentity
#print axioms completedSquare
#print axioms omittedDrift
#print axioms pfDeterminant
#print axioms omittedStable
#print axioms omittedThreshold
#print axioms omittedInstability
#print axioms rescaledInstability
#print axioms fockInterior
#print axioms fockBoundary
#print axioms fockNegative
#print axioms squeezing
#print axioms uncertainty
#print axioms displacement
#print axioms frequencySign
#print axioms cancellation

end CavityQed
