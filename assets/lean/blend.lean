import Mathlib

/-!
# BLEND: the formulas, checked with Lean 4

Voyant, Banes, Garcia-Gutierrez, Notton, Despotovic, Yaseen, "Symmetry-constrained forecasting of
periodically correlated energy processes", Applied Mathematical Modelling 157 (2026) 116988,
https://doi.org/10.1016/j.apm.2026.116988

`I t` is the series at time `t` (a random variable), `T` the period, `h = nΔt` the horizon.
Forecast (Definitions 6 and 7):  Î(t+h) = (1 − λ) I(t − T + h) + λ I(t).

1. General case: no assumption on the series, except finite variances.
2. Cyclostationary case (Theorem 1, Definition 7).
3. Stationary case (Definition 6, Eq. C.7).
4. Simplified case (Definition 8, Remarks 17 and 18).
5. CLIPER (Definitions 4 and 5, Eq. B.3).
6. Properties (Appendix D), and what the forecast keeps of the cycle.
7. The least-squares weight computed on past data, as in the open code (`predict_P_BLEND_LS`).
Guide: https://cyrilvoyant.github.io/methods/persistence-blend.html

How to check it: open this file in https://live.lean-lang.org, or build it with Mathlib. The lines at the
end list the axioms used by each statement: only the three standard ones of Lean, `propext`,
`Classical.choice` and `Quot.sound`. A missing step would show as `sorryAx`.
Lean checks the mathematics, not the errors measured on data.
-/

open MeasureTheory ProbabilityTheory

namespace Blend

variable {Ω 𝕋 : Type*} [MeasurableSpace Ω] [AddCommGroup 𝕋]

section Definitions
variable (P : Measure Ω) (I : 𝕋 → Ω → ℝ)

/-- μ(t) = E[I(t)] -/
noncomputable def m (t : 𝕋) : ℝ := ∫ ω, I t ω ∂P
/-- σ(t), the standard deviation -/
noncomputable def sd (t : 𝕋) : ℝ := √(Var[I t; P])
/-- C(t, k) = Cov(I(t), I(t + k)) -/
noncomputable def C (t k : 𝕋) : ℝ := cov[I t, I (t + k); P]
/-- ρ(t, k) = C(t, k) / (σ(t) σ(t + k)) -/
noncomputable def rho (t k : 𝕋) : ℝ := C P I t k / (sd P I t * sd P I (t + k))

/-- Theorem 1: the mean and the covariance repeat at every cycle. -/
structure Cyclostationary (T : 𝕋) : Prop where
  finite : ∀ t, MemLp (I t) 2 P
  mean : ∀ t, m P I t = m P I (t + T)
  cov : ∀ t k, C P I t k = C P I (t + T) k

/-- Table 3: constant mean, covariance depending on the lag only. -/
structure Stationary : Prop where
  finite : ∀ t, MemLp (I t) 2 P
  mean : ∀ s t, m P I s = m P I t
  cov : ∀ s t k, C P I s k = C P I t k

/-- Mean squared error of BLEND for the weight `l` (Eq. C.2). -/
noncomputable def mse (T h t : 𝕋) (l : ℝ) : ℝ :=
  ∫ ω, (I (t + h) ω - ((1 - l) * I (t - T + h) ω + l * I t ω)) ^ 2 ∂P

/-- E[(I(t) − I(t−T+h))²] -/
noncomputable def A (T h t : 𝕋) : ℝ := ∫ ω, (I t ω - I (t - T + h) ω) ^ 2 ∂P
/-- E[(I(t+h) − I(t−T+h)) (I(t) − I(t−T+h))] -/
noncomputable def B (T h t : 𝕋) : ℝ :=
  ∫ ω, (I (t + h) ω - I (t - T + h) ω) * (I t ω - I (t - T + h) ω) ∂P
/-- Least-squares weight, the one of the public code (v1.1.1): B / A. -/
noncomputable def best (T h t : 𝕋) : ℝ := B P I T h t / A P I T h t

/-- The weight of the cyclostationary case, proved below (`cyclo_weight`). -/
noncomputable def lamCyclo (T h t : 𝕋) : ℝ :=
  (sd P I (t + h) ^ 2 * (1 - rho P I (t + h) T)
      + sd P I t * sd P I (t + h) * (rho P I t h - rho P I t (h - T)))
    / ((m P I t - m P I (t + h)) ^ 2 + sd P I t ^ 2 + sd P I (t + h) ^ 2
      - 2 * rho P I t (h - T) * sd P I t * sd P I (t + h))

/-- Definition 6, Eq. (C.7); in the stationary case ρ(k) does not depend on `t`. -/
noncomputable def lamStat (T h t : 𝕋) : ℝ :=
  (rho P I t T - rho P I t h + rho P I t (h - T) - 1) / (2 * (rho P I t (h - T) - 1))

/-- Definition 8: ½ (1 + ρ(t, h)). -/
noncomputable def lamSimple (h t : 𝕋) : ℝ := (1 + rho P I t h) / 2

end Definitions

variable {P : Measure Ω} {I : 𝕋 → Ω → ℝ} {T h t : 𝕋}

/-! ## 1. General case: a parabola in λ -/

theorem mse_quadratic (hI : ∀ s, MemLp (I s) 2 P) (l : ℝ) :
    mse P I T h t l = mse P I T h t 0 - 2 * l * B P I T h t + l ^ 2 * A P I T h t := by
  have d1 : MemLp (fun ω => I (t + h) ω - I (t - T + h) ω) 2 P := (hI _).sub (hI _)
  have d2 : MemLp (fun ω => I t ω - I (t - T + h) ω) 2 P := (hI _).sub (hI _)
  have i1 := d1.integrable_sq
  have i2 := d2.integrable_sq
  have i3 : Integrable (fun ω => (I (t + h) ω - I (t - T + h) ω) * (I t ω - I (t - T + h) ω)) P :=
    d1.integrable_mul d2
  have e0 : mse P I T h t 0 = ∫ ω, (I (t + h) ω - I (t - T + h) ω) ^ 2 ∂P := by
    unfold mse; congr 1; ext ω; ring
  have e : mse P I T h t l = ∫ ω, ((I (t + h) ω - I (t - T + h) ω) ^ 2
      - 2 * l * ((I (t + h) ω - I (t - T + h) ω) * (I t ω - I (t - T + h) ω))
      + l ^ 2 * (I t ω - I (t - T + h) ω) ^ 2) ∂P := by
    unfold mse; congr 1; ext ω; ring
  have i4 : Integrable (fun ω => (I (t + h) ω - I (t - T + h) ω) ^ 2
      - 2 * l * ((I (t + h) ω - I (t - T + h) ω) * (I t ω - I (t - T + h) ω))) P :=
    i1.sub (i3.const_mul (2 * l))
  rw [e, e0, integral_add i4 (i2.const_mul (l ^ 2)), integral_sub i1 (i3.const_mul (2 * l)),
    integral_const_mul, integral_const_mul]
  rfl

/-- The error is smallest at λ* = B / A, and grows like A (λ − λ*)² around it. -/
theorem mse_vertex (hI : ∀ s, MemLp (I s) 2 P) (hA : A P I T h t ≠ 0) (l : ℝ) :
    mse P I T h t l = mse P I T h t (best P I T h t)
      + A P I T h t * (l - best P I T h t) ^ 2 := by
  rw [mse_quadratic hI l, mse_quadratic hI (best P I T h t)]
  have hb : B P I T h t = best P I T h t * A P I T h t := (div_mul_cancel₀ _ hA).symm
  rw [hb]; ring

theorem A_nonneg : 0 ≤ A P I T h t := integral_nonneg fun _ => sq_nonneg _

/-- A = 0 only when the two persistences are equal almost surely: the best weight is unique as soon as
they differ with a positive probability… -/
theorem A_zero_iff (hI : ∀ s, MemLp (I s) 2 P) : A P I T h t = 0 ↔ I t =ᵐ[P] I (t - T + h) := by
  have d : Integrable (fun ω => (I t ω - I (t - T + h) ω) ^ 2) P := ((hI t).sub (hI (t - T + h))).integrable_sq
  unfold A
  rw [integral_eq_zero_iff_of_nonneg (fun _ => sq_nonneg _) d]
  constructor
  · intro e; filter_upwards [e] with ω w
    exact sub_eq_zero.mp (pow_eq_zero_iff (two_ne_zero) |>.mp w)
  · intro e; filter_upwards [e] with ω w
    simp [w]

/-- …and when they are equal, every weight gives the same error: there is nothing to choose. -/
theorem no_matter (e : I t =ᵐ[P] I (t - T + h)) (k l : ℝ) : mse P I T h t k = mse P I T h t l := by
  unfold mse
  refine integral_congr_ae ?_
  filter_upwards [e] with ω w
  rw [w]; ring

theorem best_optimal (hI : ∀ s, MemLp (I s) 2 P) (hA : A P I T h t ≠ 0) (l : ℝ) :
    mse P I T h t (best P I T h t) ≤ mse P I T h t l := by
  rw [mse_vertex hI hA l]
  exact le_add_of_nonneg_right (mul_nonneg A_nonneg (sq_nonneg _))

theorem best_unique (hI : ∀ s, MemLp (I s) 2 P) (hA : A P I T h t ≠ 0) (l : ℝ)
    (hl : ∀ k, mse P I T h t l ≤ mse P I T h t k) : l = best P I T h t := by
  have h1 := hl (best P I T h t)
  rw [mse_vertex hI hA l] at h1
  have h2 : 0 < A P I T h t := lt_of_le_of_ne A_nonneg hA.symm
  have h3 : (l - best P I T h t) ^ 2 = 0 := by nlinarith [sq_nonneg (l - best P I T h t)]
  nlinarith [pow_eq_zero_iff (two_ne_zero) |>.mp h3]

/-- Among the weights of [0, 1], the closest to the vertex of the parabola is the vertex brought back to [0, 1]. -/
lemma clip_sq (b l : ℝ) (h0 : 0 ≤ l) (h1 : l ≤ 1) : (min 1 (max 0 b) - b) ^ 2 ≤ (l - b) ^ 2 := by
  rcases le_total b 0 with hb | hb
  · rw [max_eq_left hb, min_eq_right zero_le_one]; nlinarith
  · rcases le_total b 1 with hb1 | hb1
    · rw [max_eq_right hb, min_eq_right hb1]; nlinarith [sq_nonneg (l - b)]
    · rw [max_eq_right hb, min_eq_left hb1]; nlinarith

/-- Keeping the weight in [0, 1] (Remarks 13 and 16) gives the best possible weighted average. -/
theorem clip_optimal (hI : ∀ s, MemLp (I s) 2 P) (hA : A P I T h t ≠ 0) (l : ℝ)
    (h0 : 0 ≤ l) (h1 : l ≤ 1) :
    mse P I T h t (min 1 (max 0 (best P I T h t))) ≤ mse P I T h t l := by
  rw [mse_vertex hI hA l, mse_vertex hI hA (min 1 (max 0 (best P I T h t)))]
  have key := clip_sq (best P I T h t) l h0 h1
  nlinarith [mul_le_mul_of_nonneg_left key (A_nonneg (P := P) (I := I) (T := T) (h := h) (t := t))]

/-- With this bounded weight, BLEND never does worse than the two persistences:
λ = 1 is simple persistence, λ = 0 is cyclic persistence. -/
theorem never_worse (hI : ∀ s, MemLp (I s) 2 P) :
    mse P I T h t (min 1 (max 0 (best P I T h t))) ≤ ∫ ω, (I (t + h) ω - I t ω) ^ 2 ∂P ∧
    mse P I T h t (min 1 (max 0 (best P I T h t))) ≤ ∫ ω, (I (t + h) ω - I (t - T + h) ω) ^ 2 ∂P := by
  have e1 : ∫ ω, (I (t + h) ω - I t ω) ^ 2 ∂P = mse P I T h t 1 := by
    unfold mse; congr 1; ext ω; ring
  have e0 : ∫ ω, (I (t + h) ω - I (t - T + h) ω) ^ 2 ∂P = mse P I T h t 0 := by
    unfold mse; congr 1; ext ω; ring
  rw [e1, e0]
  by_cases hA : A P I T h t = 0
  · have e := (A_zero_iff hI).mp hA
    exact ⟨(no_matter e _ _).le, (no_matter e _ _).le⟩
  · exact ⟨clip_optimal hI hA 1 zero_le_one le_rfl, clip_optimal hI hA 0 le_rfl zero_le_one⟩

/-- With a weight between 0 and 1, the error stays below the straight line that joins the two persistences… -/
theorem mse_convex (hI : ∀ s, MemLp (I s) 2 P) (l : ℝ) :
    mse P I T h t l = (1 - l) * mse P I T h t 0 + l * mse P I T h t 1 - l * (1 - l) * A P I T h t := by
  rw [mse_quadratic hI l, mse_quadratic hI 1]; ring

/-- … so it never exceeds the worse of the two. -/
theorem never_above_worst (hI : ∀ s, MemLp (I s) 2 P) (l : ℝ) (h0 : 0 ≤ l) (h1 : l ≤ 1) :
    mse P I T h t l ≤ max (mse P I T h t 0) (mse P I T h t 1) := by
  rw [mse_convex hI l]
  have a := mul_nonneg (mul_nonneg h0 (sub_nonneg.mpr h1)) (A_nonneg (P := P) (I := I) (T := T) (h := h) (t := t))
  nlinarith [mul_nonneg (sub_nonneg.mpr h1) (sub_nonneg.mpr (le_max_left (mse P I T h t 0) (mse P I T h t 1))),
    mul_nonneg h0 (sub_nonneg.mpr (le_max_right (mse P I T h t 0) (mse P I T h t 1)))]

/-! ## 2. Cyclostationary case -/

omit [AddCommGroup 𝕋] in
lemma sd_sq (s : 𝕋) : sd P I s ^ 2 = Var[I s; P] := Real.sq_sqrt (variance_nonneg _ _)

/-- C(t,k) = ρ(t,k) σ(t) σ(t+k), even when a standard deviation is zero (at night for instance). -/
lemma cov_eq [IsProbabilityMeasure P] (hI : ∀ s, MemLp (I s) 2 P) (s k : 𝕋) :
    C P I s k = rho P I s k * sd P I s * sd P I (s + k) := by
  by_cases h1 : sd P I s = 0
  · have v : Var[I s; P] = 0 := by rw [← sd_sq, h1]; ring
    have a := ae_eq_integral_of_variance_eq_zero (hI s) v
    have : C P I s k = 0 := by
      unfold C covariance
      rw [integral_eq_zero_of_ae]
      filter_upwards [a] with ω hω
      simp [hω]
    rw [this, h1]; ring
  by_cases h2 : sd P I (s + k) = 0
  · have v : Var[I (s + k); P] = 0 := by rw [← sd_sq, h2]; ring
    have a := ae_eq_integral_of_variance_eq_zero (hI (s + k)) v
    have : C P I s k = 0 := by
      unfold C covariance
      rw [integral_eq_zero_of_ae]
      filter_upwards [a] with ω hω
      simp [hω]
    rw [this, h2]; ring
  · unfold rho; field_simp

lemma var_eq_C (hI : ∀ s, MemLp (I s) 2 P) (s : 𝕋) : sd P I s ^ 2 = C P I s 0 := by
  rw [sd_sq]; unfold C; rw [add_zero, covariance_self (hI s).aemeasurable]

/-- E[XY] from the covariance (Eq. C.5). -/
lemma E_mul [IsProbabilityMeasure P] {X Y : Ω → ℝ} (hX : MemLp X 2 P) (hY : MemLp Y 2 P) :
    ∫ ω, X ω * Y ω ∂P = cov[X, Y; P] + (∫ ω, X ω ∂P) * ∫ ω, Y ω ∂P := by
  have := covariance_eq_sub hX hY
  simp only [Pi.mul_apply] at this
  linarith

section Cyclo
variable [IsProbabilityMeasure P] (H : Cyclostationary P I T)
include H

omit [IsProbabilityMeasure P] in
lemma mean_prev : m P I (t - T + h) = m P I (t + h) := by
  have := H.mean (t - T + h); rwa [show t - T + h + T = t + h by abel] at this

omit [IsProbabilityMeasure P] in
lemma sd_prev : sd P I (t - T + h) = sd P I (t + h) := by
  have e : sd P I (t - T + h) ^ 2 = sd P I (t + h) ^ 2 := by
    rw [var_eq_C H.finite, var_eq_C H.finite, H.cov (t - T + h) 0,
      show t - T + h + T = t + h by abel]
  exact (sq_eq_sq₀ (Real.sqrt_nonneg _) (Real.sqrt_nonneg _)).mp e

/-- Cov(target, value one cycle earlier) = ρ(t+h, T) σ²(t+h) -/
lemma cov_target_prev : cov[I (t + h), I (t - T + h); P] = rho P I (t + h) T * sd P I (t + h) ^ 2 := by
  have e1 : cov[I (t + h), I (t - T + h); P] = C P I (t - T + h) T := by
    unfold C; rw [covariance_comm, show t - T + h + T = t + h by abel]
  have e2 : C P I (t - T + h) T = C P I (t + h) T := by
    rw [H.cov (t - T + h) T, show t - T + h + T = t + h by abel]
  have e3 : sd P I (t + h + T) = sd P I (t + h) := by
    have := sd_prev (t := t + T) (h := h) H
    rw [show t + T - T + h = t + h by abel, show t + T + h = t + h + T by abel] at this
    exact this.symm
  rw [e1, e2, cov_eq H.finite, e3]; ring

/-- Cov(latest value, value one cycle earlier) = ρ(t, h−T) σ(t) σ(t+h) -/
lemma cov_last_prev :
    cov[I t, I (t - T + h); P] = rho P I t (h - T) * sd P I t * sd P I (t + h) := by
  have e1 : cov[I t, I (t - T + h); P] = C P I t (h - T) := by
    unfold C; rw [show t + (h - T) = t - T + h by abel]
  rw [e1, cov_eq H.finite, show t + (h - T) = t - T + h by abel, sd_prev H]

lemma cov_last_target : cov[I t, I (t + h); P] = rho P I t h * sd P I t * sd P I (t + h) :=
  cov_eq H.finite t h

/-- The coefficient A of Lemma 5. -/
theorem A_cyclo : A P I T h t = (m P I t - m P I (t + h)) ^ 2 + sd P I t ^ 2 + sd P I (t + h) ^ 2
    - 2 * rho P I t (h - T) * sd P I t * sd P I (t + h) := by
  have d : MemLp (I t - I (t - T + h)) 2 P := (H.finite _).sub (H.finite _)
  have e : A P I T h t = ∫ ω, (I t - I (t - T + h)) ω * (I t - I (t - T + h)) ω ∂P := by
    unfold A; congr 1; ext ω; simp only [Pi.sub_apply]; ring
  have mu : ∫ ω, (I t - I (t - T + h)) ω ∂P = m P I t - m P I (t + h) := by
    simp only [Pi.sub_apply]
    rw [integral_sub ((H.finite _).integrable one_le_two) ((H.finite _).integrable one_le_two),
      ← mean_prev (t := t) (h := h) H]; rfl
  rw [e, E_mul d d, mu, covariance_sub_sub (H.finite _) (H.finite _) (H.finite _) (H.finite _),
    covariance_comm (I (t - T + h)) (I t), cov_last_prev H,
    covariance_self (H.finite _).aemeasurable, covariance_self (H.finite _).aemeasurable,
    ← sd_sq, ← sd_sq, sd_prev H]
  ring

/-- The term B: the means do not enter, because the target and the value one cycle earlier have the same mean. -/
theorem B_cyclo : B P I T h t = sd P I (t + h) ^ 2 * (1 - rho P I (t + h) T)
    + sd P I t * sd P I (t + h) * (rho P I t h - rho P I t (h - T)) := by
  have d1 : MemLp (I (t + h) - I (t - T + h)) 2 P := (H.finite _).sub (H.finite _)
  have d2 : MemLp (I t - I (t - T + h)) 2 P := (H.finite _).sub (H.finite _)
  have e : B P I T h t = ∫ ω, (I (t + h) - I (t - T + h)) ω * (I t - I (t - T + h)) ω ∂P := rfl
  have mu : ∫ ω, (I (t + h) - I (t - T + h)) ω ∂P = 0 := by
    simp only [Pi.sub_apply]
    rw [integral_sub ((H.finite _).integrable one_le_two) ((H.finite _).integrable one_le_two)]
    exact sub_eq_zero.mpr (mean_prev (t := t) (h := h) H).symm
  rw [e, E_mul d1 d2, mu, covariance_sub_sub (H.finite _) (H.finite _) (H.finite _) (H.finite _),
    covariance_comm (I (t + h)) (I t), covariance_comm (I (t - T + h)) (I t),
    cov_last_target H, cov_target_prev H, cov_last_prev H,
    covariance_self (H.finite _).aemeasurable, ← sd_sq, sd_prev H]
  ring

/-- **Cyclostationary case**: the best weight is `lamCyclo`. -/
theorem cyclo_weight : best P I T h t = lamCyclo P I T h t := by
  unfold best lamCyclo; rw [A_cyclo H, B_cyclo H]

theorem cyclo_optimal (hA : A P I T h t ≠ 0) (l : ℝ) :
    mse P I T h t (lamCyclo P I T h t) ≤ mse P I T h t l := by
  rw [← cyclo_weight H]; exact best_optimal H.finite hA l

/-- The denominator as a sum of three terms: it is zero only if the means and the standard deviations are equal
AND the latest value and the value one cycle earlier are perfectly correlated (or if the variance is zero). -/
theorem A_split : A P I T h t = (m P I t - m P I (t + h)) ^ 2 + (sd P I t - sd P I (t + h)) ^ 2
    + 2 * (1 - rho P I t (h - T)) * (sd P I t * sd P I (t + h)) := by
  rw [A_cyclo H]; ring

end Cyclo

/-! ## 3. Stationary case -/

theorem Stationary.cyclo (S : Stationary P I) (T : 𝕋) : Cyclostationary P I T :=
  ⟨S.finite, fun t => S.mean t (t + T), fun t k => S.cov t (t + T) k⟩

lemma Stationary.sd_const (S : Stationary P I) (s t : 𝕋) : sd P I s = sd P I t := by
  have e : sd P I s ^ 2 = sd P I t ^ 2 := by rw [var_eq_C S.finite, var_eq_C S.finite, S.cov s t 0]
  exact (sq_eq_sq₀ (Real.sqrt_nonneg _) (Real.sqrt_nonneg _)).mp e

lemma Stationary.rho_const (S : Stationary P I) (s t k : 𝕋) : rho P I s k = rho P I t k := by
  unfold rho; rw [S.cov s t k, S.sd_const s t, S.sd_const (s + k) (t + k)]

/-- **Stationary case**: the best weight is the one of Definition 6 (Eq. C.7). -/
theorem stat_weight [IsProbabilityMeasure P] (S : Stationary P I) (hs : sd P I t ≠ 0) :
    best P I T h t = lamStat P I T h t := by
  rw [cyclo_weight (S.cyclo T)]
  unfold lamCyclo lamStat
  rw [S.mean (t + h) t, S.sd_const (t + h) t, S.rho_const (t + h) t T]
  generalize rho P I t (h - T) = r
  generalize rho P I t T = rT
  generalize rho P I t h = rh
  generalize sd P I t = s at hs ⊢
  by_cases hr : r = 1
  · subst hr
    have z : (m P I t - m P I t) ^ 2 + s ^ 2 + s ^ 2 - 2 * 1 * s * s = 0 := by ring
    rw [z]; norm_num
  have h1 : r - 1 ≠ 0 := sub_ne_zero.mpr hr
  have h2 : (m P I t - m P I t) ^ 2 + s ^ 2 + s ^ 2 - 2 * r * s * s = -(2 * (r - 1)) * s ^ 2 := by ring
  have h3 : s ^ 2 * (1 - rT) + s * s * (rh - r) = -(rT - rh + r - 1) * s ^ 2 := by ring
  rw [h2, h3, mul_div_mul_right _ _ (pow_ne_zero 2 hs), neg_div_neg_eq]

theorem stat_optimal [IsProbabilityMeasure P] (S : Stationary P I) (hs : sd P I t ≠ 0)
    (hr : rho P I t (h - T) ≠ 1) (l : ℝ) :
    mse P I T h t (lamStat P I T h t) ≤ mse P I T h t l := by
  rw [← stat_weight S hs]
  refine best_optimal S.finite ?_ l
  rw [A_split (S.cyclo T), S.mean (t + h) t, S.sd_const (t + h) t]
  have : (1 - rho P I t (h - T)) ≠ 0 := sub_ne_zero.mpr hr.symm
  have h2 : 2 * (1 - rho P I t (h - T)) * (sd P I t * sd P I t) ≠ 0 :=
    mul_ne_zero (mul_ne_zero two_ne_zero this) (mul_ne_zero hs hs)
  simpa using h2

/-! ## 4. Simplified case (Definition 8) -/

/-- A correlation stays between −1 and 1 (Cauchy-Schwarz). -/
theorem rho_bounds [IsProbabilityMeasure P] (hI : ∀ s, MemLp (I s) 2 P) (s k : 𝕋) :
    -1 ≤ rho P I s k ∧ rho P I s k ≤ 1 := by
  by_cases h0 : sd P I s * sd P I (s + k) = 0
  · have : rho P I s k = 0 := by unfold rho; rw [h0, div_zero]
    rw [this]; constructor <;> norm_num
  have p1 : 0 < sd P I s := lt_of_le_of_ne (Real.sqrt_nonneg _) (Ne.symm (left_ne_zero_of_mul h0))
  have p2 : 0 < sd P I (s + k) :=
    lt_of_le_of_ne (Real.sqrt_nonneg _) (Ne.symm (right_ne_zero_of_mul h0))
  have key : ∀ e : ℝ, 0 ≤ sd P I (s + k) ^ 2 * sd P I s ^ 2 - 2 * e * sd P I (s + k) * sd P I s * C P I s k
      + e ^ 2 * sd P I s ^ 2 * sd P I (s + k) ^ 2 := by
    intro e
    have v := variance_nonneg (fun ω => sd P I (s + k) * I s ω - e * sd P I s * I (s + k) ω) P
    rw [variance_fun_sub ((hI _).const_mul _) ((hI _).const_mul _), variance_const_mul,
      variance_const_mul, covariance_const_mul_left, covariance_const_mul_right, ← sd_sq, ← sd_sq] at v
    unfold C; nlinarith [v]
  have k1 := key 1
  have k2 := key (-1)
  have p : 0 < sd P I s * sd P I (s + k) := mul_pos p1 p2
  unfold rho
  constructor
  · rw [le_div_iff₀ p]; nlinarith
  · rw [div_le_iff₀ p]; nlinarith

/-- The simplified weight is always between 0 and 1: no bound to add. -/
theorem simple_mem [IsProbabilityMeasure P] (hI : ∀ s, MemLp (I s) 2 P) :
    0 ≤ lamSimple P I h t ∧ lamSimple P I h t ≤ 1 := by
  obtain ⟨a, b⟩ := rho_bounds hI t h
  unfold lamSimple; constructor <;> linarith

/-- Conditions 1 and 2 of Remark 17 (and a variance that is not zero). -/
structure Remark17 (P : Measure Ω) (I : 𝕋 → Ω → ℝ) (T h t : 𝕋) : Prop where
  mean_eq : m P I t = m P I (t + h)
  sd_eq : sd P I t = sd P I (t + h)
  sym : rho P I (t + h) T = rho P I t (h - T)
  nonconst : sd P I t ≠ 0

section Simple
variable [IsProbabilityMeasure P] (H : Cyclostationary P I T) (R : Remark17 P I T h t)
include H R

lemma A_R17 : A P I T h t = 2 * (1 - rho P I t (h - T)) * sd P I t ^ 2 := by
  rw [A_split H, ← R.mean_eq, ← R.sd_eq]; ring

lemma B_R17 : B P I T h t = (1 + rho P I t h - 2 * rho P I t (h - T)) * sd P I t ^ 2 := by
  rw [B_cyclo H, R.sym, ← R.sd_eq]; ring

/-- **Simplified case**: with condition 3 (no long-lag correlation), ½ (1 + ρ) is exactly the best weight. -/
theorem simple_exact (h3 : rho P I t (h - T) = 0) : best P I T h t = lamSimple P I h t := by
  unfold best lamSimple
  rw [A_R17 H R, B_R17 H R, h3]
  have h1 : 2 * (1 - 0) * sd P I t ^ 2 ≠ 0 :=
    mul_ne_zero (by norm_num) (pow_ne_zero 2 R.nonconst)
  rw [div_eq_div_iff h1 two_ne_zero]; ring

/-- Without condition 3, the gap between the exact weight and the simplified one is −r (1 − ρ) / (2 (1 − r)),
with r = ρ(t, h − T). -/
theorem simple_gap (hr : rho P I t (h - T) ≠ 1) :
    best P I T h t - lamSimple P I h t
      = -(rho P I t (h - T) * (1 - rho P I t h)) / (2 * (1 - rho P I t (h - T))) := by
  unfold best lamSimple
  rw [A_R17 H R, B_R17 H R]
  have h2 : 1 - rho P I t (h - T) ≠ 0 := sub_ne_zero.mpr hr.symm
  have h3 : 2 * (1 - rho P I t (h - T)) ≠ 0 := mul_ne_zero two_ne_zero h2
  have h1 : 2 * (1 - rho P I t (h - T)) * sd P I t ^ 2 ≠ 0 := mul_ne_zero h3 (pow_ne_zero 2 R.nonconst)
  rw [div_sub_div _ _ h1 two_ne_zero, div_eq_div_iff (mul_ne_zero h1 two_ne_zero) h3]; ring

/-- So this gap is at most |r| / (1 − r): it goes to 0 with r (the "analytical limit"). -/
theorem simple_gap_le (hr : rho P I t (h - T) < 1) :
    |best P I T h t - lamSimple P I h t| ≤ |rho P I t (h - T)| / (1 - rho P I t (h - T)) := by
  rw [simple_gap H R hr.ne]
  obtain ⟨a, b⟩ := rho_bounds H.finite t h
  have p : 0 < 1 - rho P I t (h - T) := by linarith
  rw [abs_div, abs_neg, abs_mul, abs_of_pos (by linarith : 0 < 2 * (1 - rho P I t (h - T))),
    abs_of_nonneg (by linarith : 0 ≤ 1 - rho P I t h), div_le_div_iff₀ (by linarith) p]
  nlinarith [mul_nonneg (mul_nonneg (abs_nonneg (rho P I t (h - T))) p.le) (by linarith : 0 ≤ 1 + rho P I t h)]

/-- Gain over the two persistences when the three conditions hold:
σ² (1 − ρ)² / 2 over simple persistence, σ² (1 + ρ)² / 2 over cyclic persistence. -/
theorem simple_gain (h3 : rho P I t (h - T) = 0) :
    ∫ ω, (I (t + h) ω - I t ω) ^ 2 ∂P - mse P I T h t (lamSimple P I h t)
        = sd P I t ^ 2 * (1 - rho P I t h) ^ 2 / 2 ∧
    ∫ ω, (I (t + h) ω - I (t - T + h) ω) ^ 2 ∂P - mse P I T h t (lamSimple P I h t)
        = sd P I t ^ 2 * (1 + rho P I t h) ^ 2 / 2 := by
  have hA : A P I T h t ≠ 0 := by
    rw [A_R17 H R, h3]; have := pow_ne_zero 2 R.nonconst; simpa using this
  have e1 : ∫ ω, (I (t + h) ω - I t ω) ^ 2 ∂P = mse P I T h t 1 := by
    unfold mse; congr 1; ext ω; ring
  have e0 : ∫ ω, (I (t + h) ω - I (t - T + h) ω) ^ 2 ∂P = mse P I T h t 0 := by
    unfold mse; congr 1; ext ω; ring
  rw [e1, e0, mse_vertex H.finite hA 1, mse_vertex H.finite hA 0, simple_exact H R h3, A_R17 H R, h3]
  unfold lamSimple
  constructor <;> ring

end Simple

/-! ## 5. CLIPER -/

/-- Error of CLIPER: `l` weights the mean used as anchor, `a`; (1 − l) weights the latest value. -/
noncomputable def mseC (P : Measure Ω) (I : 𝕋 → Ω → ℝ) (a : ℝ) (h t : 𝕋) (l : ℝ) : ℝ :=
  ∫ ω, (I (t + h) ω - (l * a + (1 - l) * I t ω)) ^ 2 ∂P

/-- Eq. (B.3): the weight of Definition 5. -/
noncomputable def lamCliper (P : Measure Ω) (I : 𝕋 → Ω → ℝ) (h t : 𝕋) : ℝ :=
  ((m P I (t + h) - m P I t) ^ 2 + sd P I t ^ 2 - rho P I t h * sd P I t * sd P I (t + h))
    / ((m P I (t + h) - m P I t) ^ 2 + sd P I t ^ 2)

/-- For any anchor `a`, the error is a parabola whose minimum is at N / D. -/
theorem cliper_vertex [IsProbabilityMeasure P] (hI : ∀ s, MemLp (I s) 2 P) (a : ℝ)
    (hD : (a - m P I t) ^ 2 + sd P I t ^ 2 ≠ 0) (l : ℝ) :
    let D := (a - m P I t) ^ 2 + sd P I t ^ 2
    let N := (a - m P I t) * (m P I (t + h) - m P I t) + sd P I t ^ 2 - rho P I t h * sd P I t * sd P I (t + h)
    mseC P I a h t l = mseC P I a h t (N / D) + D * (l - N / D) ^ 2 := by
  intro D N
  have d1 : MemLp (I (t + h) - I t) 2 P := (hI _).sub (hI _)
  have d2 : MemLp ((fun _ : Ω => a) - I t) 2 P := (memLp_const a).sub (hI _)
  have i1 : Integrable (fun ω => (I (t + h) ω - I t ω) ^ 2) P := d1.integrable_sq
  have i2 : Integrable (fun ω => (a - I t ω) ^ 2) P := d2.integrable_sq
  have i3 : Integrable (fun ω => (I (t + h) ω - I t ω) * (a - I t ω)) P := d1.integrable_mul d2
  have j1 : Integrable (I t) P := (hI t).integrable one_le_two
  have j2 : Integrable (I (t + h)) P := (hI _).integrable one_le_two
  have q : ∀ k : ℝ, mseC P I a h t k = ∫ ω, (I (t + h) ω - I t ω) ^ 2 ∂P
      - 2 * k * ∫ ω, (I (t + h) ω - I t ω) * (a - I t ω) ∂P + k ^ 2 * ∫ ω, (a - I t ω) ^ 2 ∂P := by
    intro k
    have i4 : Integrable (fun ω => (I (t + h) ω - I t ω) ^ 2
        - 2 * k * ((I (t + h) ω - I t ω) * (a - I t ω))) P := i1.sub (i3.const_mul (2 * k))
    rw [← integral_const_mul, ← integral_const_mul, ← integral_sub i1 (i3.const_mul (2 * k)),
      ← integral_add i4 (i2.const_mul (k ^ 2))]
    unfold mseC; congr 1; ext ω; ring
  have eD : ∫ ω, (a - I t ω) ^ 2 ∂P = D := by
    have e : ∫ ω, (a - I t ω) ^ 2 ∂P = ∫ ω, ((fun _ : Ω => a) - I t) ω * ((fun _ : Ω => a) - I t) ω ∂P := by
      congr 1; ext ω; simp only [Pi.sub_apply]; ring
    have mu : ∫ ω, ((fun _ : Ω => a) - I t) ω ∂P = a - m P I t := by
      simp only [Pi.sub_apply]; rw [integral_sub (integrable_const a) j1]; simp [m]
    rw [e, E_mul d2 d2, mu, covariance_sub_sub (memLp_const a) (hI _) (memLp_const a) (hI _),
      covariance_const_left, covariance_const_left, covariance_const_right,
      covariance_self (hI _).aemeasurable, ← sd_sq]
    ring
  have eN : ∫ ω, (I (t + h) ω - I t ω) * (a - I t ω) ∂P = N := by
    have e : ∫ ω, (I (t + h) ω - I t ω) * (a - I t ω) ∂P
        = ∫ ω, (I (t + h) - I t) ω * ((fun _ : Ω => a) - I t) ω ∂P := rfl
    have mu : ∫ ω, ((fun _ : Ω => a) - I t) ω ∂P = a - m P I t := by
      simp only [Pi.sub_apply]; rw [integral_sub (integrable_const a) j1]; simp [m]
    have mu1 : ∫ ω, (I (t + h) - I t) ω ∂P = m P I (t + h) - m P I t := by
      simp only [Pi.sub_apply]; rw [integral_sub j2 j1]; rfl
    have c : cov[I (t + h), I t; P] = rho P I t h * sd P I t * sd P I (t + h) := by
      rw [covariance_comm]; exact cov_eq hI t h
    rw [e, E_mul d1 d2, mu, mu1, covariance_sub_sub (hI _) (hI _) (memLp_const a) (hI _),
      covariance_const_right, covariance_const_right, c, covariance_self (hI _).aemeasurable, ← sd_sq]
    ring
  rw [q l, q (N / D), eD, eN]
  have k1 : N / D * D = N := div_mul_cancel₀ N hD
  clear_value D N
  linear_combination (2 * l - 2 * (N / D)) * k1

/-- Definition 5: its weight is the best one for the anchor μ(t+h), the mean at the target time,
as in the proof of Appendix B. -/
theorem cliper_cyclo [IsProbabilityMeasure P] (hI : ∀ s, MemLp (I s) 2 P)
    (hD : (m P I (t + h) - m P I t) ^ 2 + sd P I t ^ 2 ≠ 0) (l : ℝ) :
    mseC P I (m P I (t + h)) h t (lamCliper P I h t) ≤ mseC P I (m P I (t + h)) h t l := by
  have v := cliper_vertex (h := h) hI (m P I (t + h)) hD l
  have e : lamCliper P I h t = ((m P I (t + h) - m P I t) * (m P I (t + h) - m P I t) + sd P I t ^ 2
      - rho P I t h * sd P I t * sd P I (t + h)) / ((m P I (t + h) - m P I t) ^ 2 + sd P I t ^ 2) := by
    unfold lamCliper; congr 1; ring
  rw [e]; simp only at v; rw [v]
  exact le_add_of_nonneg_right (mul_nonneg (by positivity) (sq_nonneg _))

/-- Brought back to [0, 1], this weight is the best one of that interval: CLIPER is then a weighted average. -/
theorem cliper_clip [IsProbabilityMeasure P] (hI : ∀ s, MemLp (I s) 2 P)
    (hD : (m P I (t + h) - m P I t) ^ 2 + sd P I t ^ 2 ≠ 0) (l : ℝ) (h0 : 0 ≤ l) (h1 : l ≤ 1) :
    mseC P I (m P I (t + h)) h t (min 1 (max 0 (lamCliper P I h t))) ≤ mseC P I (m P I (t + h)) h t l := by
  have e : lamCliper P I h t = ((m P I (t + h) - m P I t) * (m P I (t + h) - m P I t) + sd P I t ^ 2
      - rho P I t h * sd P I t * sd P I (t + h)) / ((m P I (t + h) - m P I t) ^ 2 + sd P I t ^ 2) := by
    unfold lamCliper; congr 1; ring
  have v := fun k => cliper_vertex (h := h) hI (m P I (t + h)) hD k
  simp only [← e] at v
  rw [v l, v (min 1 (max 0 (lamCliper P I h t)))]
  have key := clip_sq (lamCliper P I h t) l h0 h1
  have p : 0 ≤ (m P I (t + h) - m P I t) ^ 2 + sd P I t ^ 2 := by positivity
  nlinarith [mul_le_mul_of_nonneg_left key p]

/-- With the anchor μ(t), the best weight is 1 − ρ σ(t+h) / σ(t). -/
theorem cliper_anchor_t [IsProbabilityMeasure P] (hI : ∀ s, MemLp (I s) 2 P) (hs : sd P I t ≠ 0) (l : ℝ) :
    mseC P I (m P I t) h t (1 - rho P I t h * sd P I (t + h) / sd P I t) ≤ mseC P I (m P I t) h t l := by
  have hD : (m P I t - m P I t) ^ 2 + sd P I t ^ 2 ≠ 0 := by simpa using hs
  have v := cliper_vertex (h := h) hI (m P I t) hD l
  have e : 1 - rho P I t h * sd P I (t + h) / sd P I t = ((m P I t - m P I t) * (m P I (t + h) - m P I t)
      + sd P I t ^ 2 - rho P I t h * sd P I t * sd P I (t + h)) / ((m P I t - m P I t) ^ 2 + sd P I t ^ 2) := by
    rw [sub_self]; field_simp; ring
  rw [e]; simp only at v; rw [v]
  exact le_add_of_nonneg_right (mul_nonneg (by positivity) (sq_nonneg _))

/-- Definition 4, Corollary 4: in the stationary case, the weight is 1 − ρ(h). -/
theorem cliper_stat [IsProbabilityMeasure P] (S : Stationary P I) (hs : sd P I t ≠ 0) :
    lamCliper P I h t = 1 - rho P I t h := by
  unfold lamCliper; rw [S.mean (t + h) t, S.sd_const (t + h) t, sub_self]; field_simp; ring

/-! ## 6. Properties (Appendix D) and periodicity -/

/-- The operator, applied to a series `f`. -/
def op (T h : 𝕋) (l : ℝ) (f : 𝕋 → ℝ) (t : 𝕋) : ℝ := (1 - l) * f (t - T + h) + l * f t

/-- Theorem 8 -/
theorem op_linear (l a b : ℝ) (f g : 𝕋 → ℝ) :
    op T h l (fun s => a * f s + b * g s) t = a * op T h l f t + b * op T h l g t := by unfold op; ring
/-- Theorem 9 -/
theorem op_const (l c : ℝ) : op T h l (fun _ => c) t = c := by unfold op; ring
/-- Corollary 10, with the weight λ on the latest value (Definition 6): shift −(1 − λ) a (T − h). -/
theorem op_affine (T h t l a b : ℝ) : op T h l (fun s => a * s + b) t = a * t + b - (1 - l) * a * (T - h) := by
  unfold op; ring
/-- Theorem 11: the forecast stays between the two values it combines. -/
theorem op_between (l : ℝ) (h0 : 0 ≤ l) (h1 : l ≤ 1) (f : 𝕋 → ℝ) :
    min (f t) (f (t - T + h)) ≤ op T h l f t ∧ op T h l f t ≤ max (f t) (f (t - T + h)) := by
  unfold op
  generalize f t = x; generalize f (t - T + h) = y
  constructor
  · nlinarith [min_le_left x y, min_le_right x y, mul_nonneg h0 (sub_nonneg.mpr (min_le_left x y)),
      mul_nonneg (sub_nonneg.mpr h1) (sub_nonneg.mpr (min_le_right x y))]
  · nlinarith [mul_nonneg h0 (sub_nonneg.mpr (le_max_left x y)),
      mul_nonneg (sub_nonneg.mpr h1) (sub_nonneg.mpr (le_max_right x y))]

/-- The forecast as a random series, with one weight per phase. -/
def fc (I : 𝕋 → Ω → ℝ) (lam : 𝕋 → ℝ) (T h t : 𝕋) (ω : Ω) : ℝ := (1 - lam t) * I (t - T + h) ω + lam t * I t ω

lemma cov_shift (H : Cyclostationary P I T) (a b : 𝕋) :
    cov[I (a + T), I (b + T); P] = cov[I a, I b; P] := by
  have := H.cov a (b - a); unfold C at this
  rw [show a + (b - a) = b by abel, show a + T + (b - a) = b + T by abel] at this
  exact this.symm

lemma cov_fc [IsProbabilityMeasure P] (hI : ∀ s, MemLp (I s) 2 P) (lam : 𝕋 → ℝ) (s t : 𝕋) :
    cov[fc I lam T h s, fc I lam T h t; P]
      = (1 - lam s) * (1 - lam t) * cov[I (s - T + h), I (t - T + h); P]
        + (1 - lam s) * lam t * cov[I (s - T + h), I t; P]
        + lam s * (1 - lam t) * cov[I s, I (t - T + h); P] + lam s * lam t * cov[I s, I t; P] := by
  have e : ∀ u, fc I lam T h u = (fun ω => (1 - lam u) * I (u - T + h) ω) + fun ω => lam u * I u ω := fun u => rfl
  rw [e s, e t, covariance_add_left ((hI _).const_mul _) ((hI _).const_mul _)
      (((hI _).const_mul _).add ((hI _).const_mul _)),
    covariance_add_right ((hI _).const_mul _) ((hI _).const_mul _) ((hI _).const_mul _),
    covariance_add_right ((hI _).const_mul _) ((hI _).const_mul _) ((hI _).const_mul _)]
  simp only [covariance_const_mul_left, covariance_const_mul_right]
  ring

/-- A weighted average never varies more than the more variable of the two values it combines. -/
theorem variance_le [IsProbabilityMeasure P] (hI : ∀ s, MemLp (I s) 2 P) (lam : 𝕋 → ℝ)
    (h0 : 0 ≤ lam t) (h1 : lam t ≤ 1) :
    Var[fc I lam T h t; P] ≤ max (Var[I t; P]) (Var[I (t - T + h); P]) := by
  have mem : MemLp (fc I lam T h t) 2 P := ((hI _).const_mul _).add ((hI _).const_mul _)
  have d : 0 ≤ cov[I t - I (t - T + h), I t - I (t - T + h); P] := by
    rw [covariance_self ((hI _).sub (hI _)).aemeasurable]; exact variance_nonneg _ _
  rw [covariance_sub_sub (hI _) (hI _) (hI _) (hI _), covariance_comm (I (t - T + h)) (I t),
    covariance_self (hI _).aemeasurable, covariance_self (hI _).aemeasurable] at d
  rw [← covariance_self mem.aemeasurable, cov_fc hI, covariance_comm (I (t - T + h)) (I t),
    covariance_self (hI _).aemeasurable, covariance_self (hI _).aemeasurable]
  have a := le_max_left (Var[I t; P]) (Var[I (t - T + h); P])
  have b := le_max_right (Var[I t; P]) (Var[I (t - T + h); P])
  have p := mul_nonneg h0 (sub_nonneg.mpr h1)
  nlinarith [mul_nonneg p d, mul_nonneg h0 (sub_nonneg.mpr a), mul_nonneg (sub_nonneg.mpr h1) (sub_nonneg.mpr b)]

/-- **What BLEND keeps**: if the weight repeats at every cycle, the forecast is cyclostationary too, with the
same period (mean and covariance). -/
theorem period_kept [IsProbabilityMeasure P] (H : Cyclostationary P I T) (lam : 𝕋 → ℝ)
    (hl : ∀ t, lam (t + T) = lam t) : Cyclostationary P (fc I lam T h) T := by
  refine ⟨fun t => ((H.finite _).const_mul _).add ((H.finite _).const_mul _), fun t => ?_, fun t k => ?_⟩
  · have e : ∀ s, m P (fc I lam T h) s = (1 - lam s) * m P I (s - T + h) + lam s * m P I s := by
      intro s
      unfold m fc
      rw [integral_add (((H.finite _).integrable one_le_two).const_mul _)
        (((H.finite _).integrable one_le_two).const_mul _), integral_const_mul, integral_const_mul]
    rw [e, e, hl, ← H.mean t, H.mean (t - T + h), show t - T + h + T = t + T - T + h by abel]
  · unfold C
    rw [cov_fc H.finite, cov_fc H.finite, hl, show t + T + k = t + k + T by abel, hl,
      ← cov_shift H (t - T + h) (t + k - T + h), ← cov_shift H (t - T + h) (t + k),
      ← cov_shift H t (t + k - T + h), ← cov_shift H t (t + k),
      show t - T + h + T = t + T - T + h by abel, show t + k - T + h + T = t + k + T - T + h by abel]

/-- The simplified weight does repeat at every cycle. -/
theorem simple_periodic (H : Cyclostationary P I T) (t : 𝕋) : lamSimple P I h (t + T) = lamSimple P I h t := by
  have s : ∀ u, sd P I (u + T) = sd P I u := fun u => by
    have := sd_prev (t := u + T) (h := 0) H
    rw [show u + T - T + 0 = u by abel, add_zero] at this; exact this.symm
  unfold lamSimple rho; rw [← H.cov t h, s, show t + T + h = t + h + T by abel, s]

/-- **What BLEND does not keep**: the variance. Under the conditions of Remark 17, the variance of the simplified
forecast is σ² (1 + ρ²) / 2: smaller than the variance of the series, unless |ρ| = 1. -/
theorem forecast_variance [IsProbabilityMeasure P] (H : Cyclostationary P I T) (R : Remark17 P I T h t)
    (h3 : rho P I t (h - T) = 0) :
    Var[fc I (fun s => lamSimple P I h s) T h t; P] = sd P I t ^ 2 * (1 + rho P I t h ^ 2) / 2 := by
  have mem : MemLp (fc I (fun s => lamSimple P I h s) T h t) 2 P :=
    ((H.finite _).const_mul _).add ((H.finite _).const_mul _)
  rw [← covariance_self mem.aemeasurable, cov_fc H.finite, covariance_comm (I (t - T + h)) (I t),
    cov_last_prev H, h3, covariance_self (H.finite _).aemeasurable, covariance_self (H.finite _).aemeasurable,
    ← sd_sq, ← sd_sq, sd_prev H, ← R.sd_eq]
  unfold lamSimple; ring

/-- Exact gain over the two persistences, without any assumption: A (1 − λ*)² over simple persistence,
A λ*² over cyclic persistence. -/
theorem gain_general (hI : ∀ s, MemLp (I s) 2 P) (hA : A P I T h t ≠ 0) :
    ∫ ω, (I (t + h) ω - I t ω) ^ 2 ∂P - mse P I T h t (best P I T h t)
        = A P I T h t * (1 - best P I T h t) ^ 2 ∧
    ∫ ω, (I (t + h) ω - I (t - T + h) ω) ^ 2 ∂P - mse P I T h t (best P I T h t)
        = A P I T h t * best P I T h t ^ 2 := by
  have e1 : ∫ ω, (I (t + h) ω - I t ω) ^ 2 ∂P = mse P I T h t 1 := by
    unfold mse; congr 1; ext ω; ring
  have e0 : ∫ ω, (I (t + h) ω - I (t - T + h) ω) ^ 2 ∂P = mse P I T h t 0 := by
    unfold mse; congr 1; ext ω; ring
  rw [e1, e0, mse_vertex hI hA 1, mse_vertex hI hA 0]
  constructor <;> ring

/-! ## 7. The least-squares weight computed on past data (open code: `predict_P_BLEND_LS`) -/

section Data
variable {ι : Type*} (s : Finset ι) (y r c : ι → ℝ)

/-- Sum of squared errors over the past days `s`, all at the same phase: `y` is the value to forecast,
`r` the latest value, `c` the value one cycle before the target, `l` the weight of the latest value. -/
def sse (l : ℝ) : ℝ := ∑ i ∈ s, (y i - ((1 - l) * c i + l * r i)) ^ 2
/-- Σ (y − c)(r − c) -/
def num : ℝ := ∑ i ∈ s, (y i - c i) * (r i - c i)
/-- Σ (r − c)² -/
def den : ℝ := ∑ i ∈ s, (r i - c i) ^ 2

lemma sse_quadratic (l : ℝ) :
    sse s y r c l = ∑ i ∈ s, (y i - c i) ^ 2 - 2 * l * num s y r c + l ^ 2 * den s r c := by
  unfold sse num den
  rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]
  exact Finset.sum_congr rfl fun i _ => by ring

/-- The sum is smallest at num / den, and grows like den (λ − num / den)² around it. -/
theorem ls_vertex (h : den s r c ≠ 0) (l : ℝ) :
    sse s y r c l = sse s y r c (num s y r c / den s r c)
      + den s r c * (l - num s y r c / den s r c) ^ 2 := by
  rw [sse_quadratic, sse_quadratic]
  have hb : num s y r c = num s y r c / den s r c * den s r c := (div_mul_cancel₀ _ h).symm
  generalize num s y r c / den s r c = b at hb ⊢
  rw [hb]; ring

/-- When the two persistences are equal on all these days (at night for instance), the weight does not matter. -/
theorem ls_no_matter (h : den s r c = 0) (k l : ℝ) : sse s y r c k = sse s y r c l := by
  have z : ∀ i ∈ s, r i - c i = 0 := fun i hi =>
    pow_eq_zero_iff (two_ne_zero) |>.mp ((Finset.sum_eq_zero_iff_of_nonneg fun _ _ => sq_nonneg _).mp h i hi)
  unfold sse
  refine Finset.sum_congr rfl fun i hi => ?_
  have e : r i = c i := sub_eq_zero.mp (z i hi)
  rw [e]; ring

/-- The weight cut to [0, 1] is the best weight between 0 and 1 for these data. No condition on the data:
if den = 0, the weight is 0 (cyclic persistence), as in the code. -/
theorem ls_clip (l : ℝ) (h0 : 0 ≤ l) (h1 : l ≤ 1) :
    sse s y r c (min 1 (max 0 (num s y r c / den s r c))) ≤ sse s y r c l := by
  by_cases h : den s r c = 0
  · exact (ls_no_matter s y r c h _ _).le
  have hd : 0 ≤ den s r c := Finset.sum_nonneg fun _ _ => sq_nonneg _
  rw [ls_vertex s y r c h l, ls_vertex s y r c h (min 1 (max 0 (num s y r c / den s r c)))]
  have key : (min 1 (max 0 (num s y r c / den s r c)) - num s y r c / den s r c) ^ 2
      ≤ (l - num s y r c / den s r c) ^ 2 := by
    generalize num s y r c / den s r c = b
    rcases le_total b 0 with hb | hb
    · rw [max_eq_left hb, min_eq_right zero_le_one]; nlinarith
    · rcases le_total b 1 with hb1 | hb1
      · rw [max_eq_right hb, min_eq_right hb1]; nlinarith [sq_nonneg (l - b)]
      · rw [max_eq_right hb, min_eq_left hb1]; nlinarith
  nlinarith [mul_le_mul_of_nonneg_left key hd]

/-- On the past days used for the fit, the forecast is never worse than simple persistence
nor than cyclic persistence. -/
theorem ls_never_worse :
    sse s y r c (min 1 (max 0 (num s y r c / den s r c))) ≤ ∑ i ∈ s, (y i - r i) ^ 2 ∧
    sse s y r c (min 1 (max 0 (num s y r c / den s r c))) ≤ ∑ i ∈ s, (y i - c i) ^ 2 := by
  constructor
  · refine (ls_clip s y r c 1 zero_le_one le_rfl).trans (le_of_eq ?_)
    unfold sse; exact Finset.sum_congr rfl fun i _ => by ring
  · refine (ls_clip s y r c 0 le_rfl zero_le_one).trans (le_of_eq ?_)
    unfold sse; exact Finset.sum_congr rfl fun i _ => by ring

end Data

end Blend

#print axioms Blend.mse_vertex
#print axioms Blend.best_optimal
#print axioms Blend.best_unique
#print axioms Blend.A_zero_iff
#print axioms Blend.no_matter
#print axioms Blend.clip_optimal
#print axioms Blend.never_worse
#print axioms Blend.mse_convex
#print axioms Blend.never_above_worst
#print axioms Blend.gain_general
#print axioms Blend.cyclo_weight
#print axioms Blend.cyclo_optimal
#print axioms Blend.stat_weight
#print axioms Blend.stat_optimal
#print axioms Blend.rho_bounds
#print axioms Blend.simple_mem
#print axioms Blend.simple_exact
#print axioms Blend.simple_gap
#print axioms Blend.simple_gap_le
#print axioms Blend.simple_gain
#print axioms Blend.cliper_cyclo
#print axioms Blend.cliper_clip
#print axioms Blend.cliper_anchor_t
#print axioms Blend.cliper_stat
#print axioms Blend.op_linear
#print axioms Blend.op_const
#print axioms Blend.op_affine
#print axioms Blend.op_between
#print axioms Blend.variance_le
#print axioms Blend.period_kept
#print axioms Blend.simple_periodic
#print axioms Blend.forecast_variance
#print axioms Blend.ls_vertex
#print axioms Blend.ls_no_matter
#print axioms Blend.ls_clip
#print axioms Blend.ls_never_worse
