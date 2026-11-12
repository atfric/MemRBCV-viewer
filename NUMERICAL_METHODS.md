# MemRBCV viewer – numerical methods of the minimisation

This document describes the four minimisation steps of the viewer: **s** (PRSD), **S** (PRSD with Barzilai–Borwein steps), **n** (Newton with finite-difference Hessian products) and **N** (Newton with exact Hessian products). They are ports of the chain minimisers of MemRBC.CUDA (`.ch_consiter`, `.ch_projsteps`, `.ch_projsteps_bb` in `PRSD_Chain.R`, `Newton_Chain` in `Newton.R`), run on the CPU in double precision. The code is in `source/core/src/minimize.rs` and `hvp.rs`. [IMPLEMENTATION.md](IMPLEMENTATION.md) covers the surrounding software.

## 1. The problem

A shape is the coefficient vector **a** ∈ ℝⁿ: n = 3K values, K spherical-harmonic rows for each of x, y, z. For given C0 the problem is

$$\min_{\mathbf a} E(\mathbf a) \quad\text{subject to}\quad c_k(\mathbf a) = Q_k(\mathbf a) - T_k = 0,$$

| Symbol | Meaning |
|---|---|
| E | total energy: bending (Helfrich) + area difference (ADE) + shear-elastic network (SEN) |
| Q₁ = Area, Q₂ = Volume | always constrained, with targets T from the file (`$target`, `$bas$Target`) or the start values |
| Q₃ = C = ∫2H dA | also constrained for the inner members of a chain with equal C0, at its start value |
| m | number of constraints (2 or 3) |
| ∇E, ∇Q_k | analytic gradients on the integration grid; J is the m × n matrix with rows ∇Q_k |

E and the Q_k are quadrature sums over the grid points. The gradients are the exact derivatives of these sums.

The energy does not change when the shape is rotated rigidly. Translations are excluded because the l = 0 rows are not part of **a**. The three rotation directions are therefore flat directions of E, and the Hessian is singular along them. Newton removes them explicitly (section 5).

## 2. Common building blocks

### 2.1 Sobolev metric

All steps measure lengths in a weighted metric with the diagonal matrix S = diag(wf), the same weight for x, y and z of one row:

| Object | Weights wf |
|---|---|
| MemChain | the stored `$basis$wf`, usually power 1: wf = 4 / (l²(l+1)²) |
| MemRBC 0.7.0 read as a chain | wf = 1 (power 0), as `Chain_from_MemRBC` builds it |
| no stored weights | power 1 |

- **Gradient:** the gradient in this metric is S∇E. With power-1 weights the high-l components are damped about like l⁻⁴. This is a smoothing (Sobolev) gradient, and it lets explicit steps take much longer steps than plain coefficient-space gradients.
- **Norms of steps:** steps are measured in the dual norm ‖x‖_W = √(xᵀS⁻¹x), and inner products are ⟨x, y⟩_W = xᵀS⁻¹y.

### 2.2 Projected gradient and |Gp|

The constrained descent direction is the S-gradient projected onto the tangent space of the constraints:

$$\boldsymbol\lambda = (J S J^\top)^{+}\, J S\,\nabla E,\qquad \mathbf d = S\,(\nabla E - J^\top\boldsymbol\lambda).$$

- **Tangent:** Jd = 0, so to first order d does not change the constraints.
- **Multipliers:** λ are the least-squares Lagrange multipliers in this metric.
- **Pseudo-inverse:** (·)⁺ is a symmetric pseudo-inverse (eigendecomposition, `pinv_sym`), so constraint gradients that are almost dependent are handled safely.
- **|Gp|:** the reported |Gp| is the Euclidean length ‖d‖₂ of this vector, as R reports it. It is zero at a constrained stationary point. It is the quantity shown in the |Gp| plot and used by the stopping criterion `--gp-tol`, default 5e-10.

### 2.3 Constraint iteration (`consiter`)

This brings a shape back onto the constraints. Each pass computes the residuals r_k = Q_k(**a**) − T_k and takes the shortest correction in the W-norm that removes them to first order (a Gauss–Newton step):

$$\boldsymbol\mu = (J S J^\top)^{+}\,\mathbf r,\qquad \mathbf a \leftarrow \mathbf a - S J^\top \boldsymbol\mu .$$

It stops after a given number of passes or when max|r_k| is below a tolerance. Convergence is quadratic; for Area and Volume two or three passes are enough. "max|c|" in the trace is the remaining max|r_k|.

| Used by | Passes | Tolerance |
|---|---|---|
| s, S (before and after the step) | 2 | 1e-7 |
| Newton, first call on a member | 5 | 1e-11 |
| Newton, every trial point | 3 | 1e-11 |

## 3. s – projected Sobolev steepest descent (PRSD)

One press runs one step:

1. Constraint iteration (2 passes).
2. Evaluate E, ∇E and J; compute the projected S-gradient **d** (2.2).
3. Trial point **a**′ = **a** − δ **d** with the fixed step δ = `del` = 1e-3.
4. Accept **a**′ if E(**a**′) ≤ E(**a**). Otherwise keep **a**; the trace says "energy rose: step rejected".
5. Constraint iteration (2 passes).

Properties:

| Aspect | Behaviour |
|---|---|
| Cost | about 6 evaluations per step: 2 + 2 for the constraints, 1 gradient, 1 energy |
| Convergence | linear, with a rate set by the ratio of the stiffest to the softest constrained mode in the S-metric; usually slow |
| Robustness | very high; every accepted step lowers E, and the fixed small step follows the gradient flow |
| Purpose | first steps from rough or freshly inserted shapes, where Newton's quadratic model is still poor |

## 4. S – PRSD with Barzilai–Borwein steps

One press runs up to 10 (`ngrad_bb`) gradient steps with adaptive step length, between two constraint iterations. The step length and the history are kept in the session, so a further S continues where the last one stopped. Undo resets them.

### 4.1 One inner step

1. Evaluate E₀ and the projected S-gradient **d** at the current **a** (2.2).
2. **Step length α (Barzilai–Borwein)** from the last move and the last gradient. With **s** = **a** − **a**_prev and **y** = **d** − **d**_prev:

   $$\alpha_{BB1} = \frac{\langle\mathbf s,\mathbf s\rangle_W}{\langle\mathbf s,\mathbf y\rangle_W},\qquad \alpha_{BB2} = \frac{\langle\mathbf s,\mathbf y\rangle_W}{\langle\mathbf y,\mathbf y\rangle_W}.$$

   - **Which value:** α_BB2 (the shorter one) if α_BB2 / α_BB1 < τ = `bb_tau` = 0.1, otherwise α_BB1. Switching between the two this way is the "adaptive BB" rule.
   - **Negative curvature:** if ⟨s, y⟩_W ≤ 0, α is doubled instead.
   - **Limits:** α is kept within [1e-6, 1e4].
   - **First step:** without a previous step, α starts at `del` = 1e-3.

   The BB values are secant estimates of the inverse curvature along the last move. They give each step a quasi-Newton length at gradient-step cost.
3. **Non-monotone line search** (Grippo–Lampariello–Lucidi):
   - The reference energy is the largest of the last `nm` = 8 energies, E_ref = max(E_{k−7}, …, E_k).
   - The trial point **a** − α**d** is accepted if E(**a** − α**d**) ≤ E_ref − 10⁻⁴ α ⟨**d**, **d**⟩_W.
   - If not, α is halved, up to 12 times.

   Comparing with E_ref instead of E₀ lets single steps raise E a little. This is what allows the long BB steps, which usually reduce E strongly within a few steps.
4. If no α passes, the inner loop ends early. The trace then shows fewer than 10 "BB steps".

### 4.2 Constraints during the 10 steps

The inner steps run along **d**, which is tangent to the constraints. The constraints therefore drift only to second order in α. They are corrected once before and once after the 10 steps (2 passes each). The trace reports the remaining max|c|.

### 4.3 Properties

| Aspect | Behaviour |
|---|---|
| Cost | about 10 × (1 gradient + 1–2 energies) + 4 constraint evaluations per press |
| Convergence | typically much faster than s and r-linear; E is not monotone between single steps, but decreases over the window of 8 |
| \|Gp\| | can rise temporarily (non-monotone); points in the \|Gp\| plot may jump |
| Purpose | the main tool far from and moderately near the minimum, e.g. `9000S` in `--overall-process` |

## 5. n and N – trust-region Newton (SQP)

One press runs one iteration of a sequential quadratic programming method with a trust region. The tangential step is computed by a projected, preconditioned conjugate gradient method (Steihaug). n and N differ only in how Hessian-vector products H·v are computed (5.4).

### 5.1 Set-up

- **First call on a member:** a constraint iteration with 5 passes to 1e-11 puts the shape onto the constraints.
- **Trust region:** the radius Δ starts at 0.01 ‖**a**‖_W. It may grow up to Δ_max = 0.5 ‖**a**‖_W. It is kept in the session between presses; undo resets it.
- **Quantities at the current point:** E, ∇E, J, the residuals **c**, the multipliers λ (2.2) and the gradient of the Lagrangian

  $$\mathbf g_L = \nabla E - \sum_k \lambda_k \nabla Q_k,\qquad L(\mathbf a) = E(\mathbf a) - \sum_k \lambda_k Q_k(\mathbf a).$$

  H denotes the Hessian of L with λ held fixed at these values.
- **Rotations:** the three rotation generators of the current shape (the derivatives of A·R(t)ᵀ at t = 0, as `.ch_rotgen`) are added to the constraint gradients for the tangential step. The step is then kept free of rigid rotations, which removes the flat directions of H.

### 5.2 Normal step

The shortest step in the W-norm onto the linearised constraints:

$$\mathbf p_n = -S J^\top (J S J^\top)^{+}\,\mathbf c,$$

shortened if necessary to ‖**p**_n‖_W ≤ 0.8 Δ. On the constraint manifold, **c** ≈ 0 and **p**_n is negligible.

### 5.3 Tangential step: projected preconditioned CG (Steihaug)

The tangential step **z** approximately minimises the quadratic model

$$q(\mathbf z) = (\mathbf g_L + H\mathbf p_n)^\top \mathbf z + \tfrac12\,\mathbf z^\top H \mathbf z$$

over the directions tangent to the constraints and free of rotations. It must stay within the remaining radius ‖**z**‖_W ≤ R = √(Δ² − ‖**p**_n‖²_W).

- **Algorithm:** conjugate gradients with the projection P_T (projection with constraints plus rotations, in the S-metric) as preconditioner. The preconditioned residual is **y** = P_T(S **r**), with **r** = **g**_L + H**p**_n + H**z**. One H·v product is needed per CG iteration.
- **Stopping rules** (shown in the trace as "CG k (…)"):

  | Rule | Trace | Meaning |
  |---|---|---|
  | converged | `converged` | √⟨r, y⟩ ≤ η·√⟨r₀, y₀⟩ with η = min(`cg_tol` = 0.1, ⟨r₀, y₀⟩^{1/4}); η shrinks as the gradient becomes small, which gives fast local convergence |
  | trust region | `trust region` | the next CG iterate would leave the radius: the step goes to the boundary along the current direction |
  | negative curvature | `negative curvature` | dᵀHd ≤ 0: H is not positive along d (saddle region); the step goes to the boundary along d |
  | limit | `max CG` | 60 iterations (`cg_max`) |

- **Full step and prediction:** **p** = **p**_n + **z**. The predicted reduction is pred = −(**g**_Lᵀ**p** + ½ **p**ᵀH**p**).

### 5.4 Hessian-vector products H·v

| Key | Method | Cost per product | Accuracy |
|---|---|---|---|
| n | central differences of the analytic gradient of L: H·v ≈ [g_L(a + h v) − g_L(a − h v)] / 2h, with h = 10⁻⁵ ‖a‖_W / ‖v‖_W | 2 gradient evaluations | about 1e-8 relative (rounding against approximation error) |
| N | forward-mode automatic differentiation: the analytic gradient of L is evaluated once with dual numbers a + εv; the ε parts are H·v | about 2–3 gradient evaluations | exact to rounding |

- **Count per iteration:** the trace shows "HVP k". k is the number of products: one for **p**_n, one per CG iteration, and one for H**z** in the prediction.
- **Speed in practice:** N was about four times faster than n at L = 22 in the build environment (8–13 s against 36–53 s per iteration on D2E22f C0 = 12.5).
- **Quality:** N gives the same trust-region decisions as R's double autograd.
- **Near convergence:** with very small gradients the finite-difference noise of n could limit the attainable |Gp|. In the tests here both n and N reached |Gp| ≈ 2e-14 on converged shapes, so at L ≤ 22 this is rarely the bottleneck.

### 5.5 Trial point, acceptance and trust-region update

1. **Trial point:** **a**_t = consiter(**a** + **p**), 3 passes to 1e-11. Bringing the trial point back onto the constraints is the restoration step of the SQP method.
2. **Ratio:** actual reduction ared = E(**a**) − E(**a**_t), and ρ = ared / pred.
3. **Acceptance** ("accepted" / "rejected" in the trace): the step is accepted if any of these holds:
   - ρ > 10⁻⁴;
   - ared ≥ 0 while pred ≤ 0, i.e. the energy fell although the model predicted no decrease;
   - the predicted change is below 10⁻¹² |E| (round-off level) and |Gp| has decreased. Then ρ is reported as 1.
4. **Radius update:**

   | Condition | New Δ |
   |---|---|
   | ρ < 0.25 (poor model) | 0.25 ‖**p**‖_W |
   | ρ > 0.75 and ‖**p**‖_W > 0.8 Δ (good model, step at the boundary) | min(2Δ, Δ_max) |
   | otherwise | unchanged |

   A rejected step leaves **a** unchanged; the next press tries again with the smaller Δ.

### 5.6 Properties

| Aspect | Behaviour |
|---|---|
| Convergence | near a minimum with ρ ≈ 1, superlinear to quadratic. Example: an inserted member went from \|Gp\| 1.4e-4 to 5.6e-6, 9.1e-8 and 5.8e-10 in three steps. On converged shapes \|Gp\| reaches about 1e-14 |
| Far from the minimum | short steps limited by Δ, possibly with negative curvature; \|Gp\| can rise while E falls, because the trust region guarantees energy decrease, not gradient decrease |
| Cost | dominated by the CG iterations (1 H·v each), plus one energy and gradient at the trial point |
| Purpose | the final convergence, after S has brought the shape near the minimum, e.g. `9000S,20N` |

## 6. Choosing the steps

| Situation | Recommended |
|---|---|
| a new or rough member (inserted with Shift+I, added with A or Ctrl+A) | a few s, then S |
| far from the minimum | S, repeated (`100S`, `9000S` in batch) |
| \|Gp\| about 1e-3 … 1e-5 and falling slowly | N; check ρ in the trace: ρ near 1 means the quadratic model is good |
| converging to round-off | N until \|Gp\| < `--gp-tol` |
| comparing with R's finite-difference results, or a check of N | n |

The trace line of each step shows method, E/Es, |Gp|, max|c|, the time and the method's details:
- **s:** the step size `del`, or "energy rose: step rejected";
- **S:** the number of BB steps and the last α;
- **n / N:** accepted or rejected, ρ, CG iterations with the stopping rule, the number of H·v products and the new Δ.

The |Gp| plot shows the same per step, coloured by method: s blue, S green, n red, N violet.
