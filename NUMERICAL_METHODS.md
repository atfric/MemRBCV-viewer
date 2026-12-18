# MemRBCV viewer – numerical methods of the minimisation

This document describes the four minimisation steps of the viewer: **s** (PRSD), **S** (PRSD with Barzilai–Borwein steps), **n** (Newton with finite-difference Hessian products) and **N** (Newton with exact Hessian products). They are ports of the chain minimisers of MemRBC.CUDA (`.ch_consiter`, `.ch_projsteps`, `.ch_projsteps_bb` in `PRSD_Chain.R`, `Newton_Chain` in `Newton.R`), run on the CPU in double precision (optionally mixed precision, section 8). The code is in `source/core/src/minimize.rs` and `hvp.rs`. [IMPLEMENTATION.md](IMPLEMENTATION.md) covers the surrounding software. Literature references are given in brackets, e.g. [7]; the list is in [section 10](#10-ai-suggested-references). General textbooks for the optimisation part are [32] (line search, SQP, CG) and [19] (trust regions).

## 1. The problem

A shape is the coefficient vector **a** ∈ ℝⁿ: n = 3K values, K spherical-harmonic rows for each of x, y, z (parametric spherical-harmonic surface description [4]). For given C0 the problem is

$$\min_{\mathbf a} E(\mathbf a) \quad\text{subject to}\quad c_k(\mathbf a) = Q_k(\mathbf a) - T_k = 0,$$

| Symbol | Meaning |
|---|---|
| E | total energy: bending (Helfrich [1]) + area difference elasticity (ADE [2]) + shear-elastic network (SEN [3]) |
| Q₁ = Area, Q₂ = Volume | always constrained, with targets T from the file (`$target`, `$bas$Target`) or the start values |
| Q₃ = C = ∫2H dA | also constrained for the inner members of a chain with equal C0, at its start value (Alt+C / `--fix-c auto\|on\|off`: automatic, for every member, or never; switching it on fixes C at the value at that moment) |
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

- **Gradient:** the gradient in this metric is S∇E. With power-1 weights the high-l components are damped about like l⁻⁴. This is a smoothing (Sobolev) gradient [5], and it lets explicit steps take much longer steps than plain coefficient-space gradients.
- **Recomputing the weights** (Ctrl+0 … Ctrl+4, `--weights`; as `Chain_weights()` of MemRBC.CUDA). With l the degree of a row:

  | Kind | Key | wf |
  |---|---|---|
  | power p | Ctrl+0 / Ctrl+1 / Ctrl+4 (p = 0, 1, 2) | (4 / (l²(l+1)²))^p |
  | physical | Ctrl+3 | min(w)/w with w = K_b (l−1)l(l+1)(l+2)/R⁴ + μ l(l+1)/R² + 1, R² = A/4π: the stiffness of a sphere of the same area against bending (∼l⁴) and shear (∼l²), an H² + H¹ metric |
  | Hessian | Ctrl+2 (Shift: per degree l) | min(d)/d with d the diagonal of the Hessian of the Lagrangian E − λ_A A − λ_V V (λ by least squares) at the current members and C0. It is estimated with 32 Hutchinson probes per member [39], d ≈ mean(v ⊙ H v) over random ±1 vectors v, exact H·v as in N. It is averaged over the members and over x, y, z per row (or per degree l), and raised to at least 10⁻³ × the median |

  The Hessian weights are a Jacobi preconditioner of the actual problem, including C0, ADE, the shear network and the non-spherical shape. On the L12 sample (one member, 168 rows), 32 probes match the exact diagonal to a median of 5 % per row. S reached E/Es = 5.3335227 for an inserted member in 3 presses with physical or Hessian weights, 10 with power 1, while power 2 was still at 5.69 after 30.
- **Norms of steps:** steps are measured in the dual norm ‖x‖_W = √(xᵀS⁻¹x), and inner products are ⟨x, y⟩_W = xᵀS⁻¹y.

### 2.2 Projected gradient and |Gp|

The constrained descent direction is the S-gradient projected onto the tangent space of the constraints (gradient projection for nonlinear equality constraints [6]):

$$\boldsymbol\lambda = (J S J^\top)^{+}\, J S\,\nabla E,\qquad \mathbf d = S\,(\nabla E - J^\top\boldsymbol\lambda).$$

- **Tangent:** Jd = 0, so to first order d does not change the constraints.
- **Multipliers:** λ are the least-squares Lagrange multipliers in this metric.
- **Pseudo-inverse:** (·)⁺ is a symmetric (Moore–Penrose [8]) pseudo-inverse (eigendecomposition, `pinv_sym`), so constraint gradients that are almost dependent are handled safely.
- **|Gp|:** the reported |Gp| is the Euclidean length ‖d‖₂ of this vector, as R reports it. It is zero at a constrained stationary point. It is the quantity shown in the |Gp| plot and used by the stopping criterion `--gp-tol`, default 5e-10.

**Gradient spectrum (Ctrl+D).** The projected gradient is split by spherical-harmonic degree l: G_l = (Σ_{m, xyz} d²)^½ over the rows of degree l.

- **Sobolev part:** with d = S(∇E − Jᵀλ), Σ_l G_l² = |Gp|².
- **Unweighted part:** the same with ∇E − Jᵀλ, without the l⁻⁴ damping of S.

Example (L12 stomatocyte, member 1, converged on its stored Fibonacci grid to |Gp| = 3.7·10⁻¹⁴): on the Gauss–Legendre grid of the same size (Ctrl+G) the same shape has |Gp| = 2.1·10⁻³. Its unweighted gradient grows with l, up to 0.44 at l = 11, mostly in the odd degrees. The quadrature error of the Fibonacci grid moves the minimum mainly in high, odd modes.

**Re-parametrisation by a rotation of the parameter sphere (Ctrl+U mode).** X′(p) = X(Rp) is again of degree L. Its coefficients come from projection onto the orthonormal real harmonics, ∫ X(Rp) Y_lm(p) dΩ. The quadrature is Gauss–Legendre in cos u (L + 4 points) and uniform in v (2L + 4 points), exact for the degree-2L integrand. This is the same result as rotating each degree-l block by its rotation matrix (Pinchon & Hoggan [67], as in MemRBC4 `RotateX.R`; `rotUV` fits it by least squares on the grid). The arrow keys apply R in 5° steps about the parameter axes.

- **Invariants:** the surface is unchanged, so A, V, C and Wb are invariant. On the Gauss–Legendre grid they agree to 1e-9 … 1e-14, on a Fibonacci grid [68] only to its quadrature error (~1e-5).
- **Shear energy:** Ws changes, because the reference metric sits at fixed parameter points. Example (L12 stomatocyte): 8 × 5° about y raise Ws from 1.4997 to 30.25 aJ, and 8 × −5° restore the coefficients to 3e-13.

### 2.3 Constraint iteration (`consiter`)

This brings a shape back onto the constraints. Each pass computes the residuals r_k = Q_k(**a**) − T_k and takes the shortest correction in the W-norm that removes them to first order (a minimum-norm Gauss–Newton step for an underdetermined system [7]; in manifold terms a retraction onto the constraint set [31]):

$$\boldsymbol\mu = (J S J^\top)^{+}\,\mathbf r,\qquad \mathbf a \leftarrow \mathbf a - S J^\top \boldsymbol\mu .$$

It stops after a given number of passes or when max|r_k| is below a tolerance. Convergence is quadratic; for Area and Volume two or three passes are enough. "max|c|" in the trace is the remaining max|r_k|.

| Used by | Passes | Tolerance |
|---|---|---|
| s, S (before and after the step) | 2 | 1e-7 |
| Newton, first call on a member | 5 | 1e-11 |
| Newton, every trial point | 3 | 1e-11 |

**References for section 2:** Sobolev gradient [5]; gradient projection [6]; pseudo-inverse [8]; minimum-norm Gauss–Newton / retraction [7, 31]; Hutchinson estimator [39]; rotation of real spherical harmonics [67]; Fibonacci grid [68].

## 3. s – projected Sobolev steepest descent (PRSD)

One press runs one step of steepest descent [9] on the constraint manifold: Sobolev gradient (2.1) [5], gradient projection (2.2) [6] and restoration (2.3) [7]:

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

**References for section 3:** steepest descent [9]; Sobolev gradient [5]; gradient projection [6]; restoration [7].

## 4. S – PRSD with Barzilai–Borwein steps

One press runs up to 10 (`ngrad_bb`) gradient steps with adaptive step length, between two constraint iterations. The step length and the history are kept in the session, so a further S continues where the last one stopped. Undo resets them.

### 4.1 One inner step

1. Evaluate E₀ and the projected S-gradient **d** at the current **a** (2.2).
2. **Step length α (Barzilai–Borwein [10])** from the last move and the last gradient. With **s** = **a** − **a**_prev and **y** = **d** − **d**_prev:

   $$\alpha_{BB1} = \frac{\langle\mathbf s,\mathbf s\rangle_W}{\langle\mathbf s,\mathbf y\rangle_W},\qquad \alpha_{BB2} = \frac{\langle\mathbf s,\mathbf y\rangle_W}{\langle\mathbf y,\mathbf y\rangle_W}.$$

   - **Which value:** α_BB2 (the shorter one) if α_BB2 / α_BB1 < τ = `bb_tau` = 0.1, otherwise α_BB1. Switching between the two this way is the "adaptive BB" (ABB) rule [11].
   - **Negative curvature:** if ⟨s, y⟩_W ≤ 0, α is doubled instead.
   - **Limits:** α is kept within [1e-6, 1e4].
   - **First step:** without a previous step, α starts at `del` = 1e-3.

   The BB values are secant estimates of the inverse curvature along the last move. They give each step a quasi-Newton length at gradient-step cost.
3. **Non-monotone line search** (Grippo–Lampariello–Lucidi [12]; BB steps globalised this way [13], in the projected form [14]):
   - The reference energy is the largest of the last `nm` = 8 energies, E_ref = max(E_{k−7}, …, E_k).
   - The trial point **a** − α**d** is accepted if E(**a** − α**d**) ≤ E_ref − 10⁻⁴ α ⟨**d**, **d**⟩_W (Armijo sufficient decrease [15] relative to E_ref).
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

**References for section 4:** Barzilai–Borwein step [10]; adaptive BB1/BB2 switch [11]; non-monotone line search [12]; globalised and projected BB [13, 14]; Armijo condition [15]; textbook treatment [32].

## 5. n and N – trust-region Newton (SQP)

One press runs one iteration of a sequential quadratic programming method [16] with a trust region [19]. The step is split into a normal and a tangential component (Byrd–Omojokun composite step, as implemented in [17]). The tangential step is computed by a projected, preconditioned conjugate gradient method [18, 21] with Steihaug's trust-region stopping rules [20]. n and N differ only in how Hessian-vector products H·v are computed (5.4).

### 5.1 Set-up

- **First call on a member:** a constraint iteration with 5 passes to 1e-11 puts the shape onto the constraints.
- **Trust region:** the radius Δ starts at 0.01 ‖**a**‖_W. It may grow up to Δ_max = 0.5 ‖**a**‖_W. It is kept in the session between presses; undo resets it.
- **Quantities at the current point:** E, ∇E, J, the residuals **c**, the least-squares multipliers λ (2.2) [32] and the gradient of the Lagrangian

  $$\mathbf g_L = \nabla E - \sum_k \lambda_k \nabla Q_k,\qquad L(\mathbf a) = E(\mathbf a) - \sum_k \lambda_k Q_k(\mathbf a).$$

  H denotes the Hessian of L with λ held fixed at these values.
- **Rotations:** the three rotation generators of the current shape (the derivatives of A·R(t)ᵀ at t = 0, as `.ch_rotgen`) are added to the constraint gradients for the tangential step. The step is then kept free of rigid rotations, which removes the flat directions of H.

### 5.2 Normal step

The shortest step in the W-norm onto the linearised constraints (the normal step of the composite-step method [17]):

$$\mathbf p_n = -S J^\top (J S J^\top)^{+}\,\mathbf c,$$

shortened if necessary to ‖**p**_n‖_W ≤ 0.8 Δ. On the constraint manifold, **c** ≈ 0 and **p**_n is negligible.

### 5.3 Tangential step: projected preconditioned CG (Steihaug)

The tangential step **z** approximately minimises the quadratic model

$$q(\mathbf z) = (\mathbf g_L + H\mathbf p_n)^\top \mathbf z + \tfrac12\,\mathbf z^\top H \mathbf z$$

over the directions tangent to the constraints and free of rotations. It must stay within the remaining radius ‖**z**‖_W ≤ R = √(Δ² − ‖**p**_n‖²_W).

- **Algorithm:** conjugate gradients [21] with the projection P_T (projection with constraints plus rotations, in the S-metric) as preconditioner. The preconditioned residual is **y** = P_T(S **r**), with **r** = **g**_L + H**p**_n + H**z**. One H·v product is needed per CG iteration.
- **Stopping rules** (shown in the trace as "CG k (…)"):

  | Rule | Trace | Meaning |
  |---|---|---|
  | converged | `converged` | √⟨r, y⟩ ≤ η·√⟨r₀, y₀⟩ with η = min(`cg_tol` = 0.1, ⟨r₀, y₀⟩^{1/4}); η shrinks as the gradient becomes small, which gives fast local convergence (forcing term of inexact Newton methods [22]) |
  | trust region | `trust region` | the next CG iterate would leave the radius: the step goes to the boundary along the current direction [20] |
  | negative curvature | `negative curvature` | dᵀHd ≤ 0: H is not positive along d (saddle region); the step goes to the boundary along d [20] |
  | limit | `max CG` | 60 iterations (`cg_max`) |

- **Full step and prediction:** **p** = **p**_n + **z**. The predicted reduction is pred = −(**g**_Lᵀ**p** + ½ **p**ᵀH**p**).

### 5.4 Hessian-vector products H·v

| Key | Method | Cost per product | Accuracy |
|---|---|---|---|
| n | central differences of the analytic gradient of L (as in truncated-Newton methods [23]): H·v ≈ [g_L(a + h v) − g_L(a − h v)] / 2h, with h = 10⁻⁵ ‖a‖_W / ‖v‖_W | 2 gradient evaluations | about 1e-8 relative (rounding against approximation error) |
| N | forward-mode automatic differentiation [24, 25]: the analytic gradient of L is evaluated once with dual numbers a + εv; the ε parts are H·v (directional derivative of the gradient, the "R-operator" [26]) | about 2–3 gradient evaluations | exact to rounding |

- **Count per iteration:** the trace shows "HVP k". k is the number of products: one for **p**_n, one per CG iteration, and one for H**z** in the prediction.
- **Speed in practice:** N was about four times faster than n at L = 22 in the build environment (8–13 s against 36–53 s per iteration on D2E22f C0 = 12.5).
- **Quality:** N gives the same trust-region decisions as R's double autograd.
- **Near convergence:** with very small gradients the finite-difference noise of n could limit the attainable |Gp|. In the tests here both n and N reached |Gp| ≈ 2e-14 on converged shapes, so at L ≤ 22 this is rarely the bottleneck.

### 5.5 Trial point, acceptance and trust-region update

1. **Trial point:** **a**_t = consiter(**a** + **p**), 3 passes to 1e-11. Bringing the trial point back onto the constraints is the restoration step of the SQP method (a second-order correction against the Maratos effect, [32]).
2. **Ratio:** actual reduction ared = E(**a**) − E(**a**_t), and ρ = ared / pred.
3. **Acceptance** ("accepted" / "rejected" in the trace): the step is accepted if any of these holds:
   - ρ > 10⁻⁴;
   - ared ≥ 0 while pred ≤ 0, i.e. the energy fell although the model predicted no decrease;
   - the predicted change is below 10⁻¹² |E| (round-off level) and |Gp| has decreased. Then ρ is reported as 1.
4. **Radius update** (standard trust-region rules [19]):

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

**References for section 5:** SQP [16]; composite-step trust-region SQP [17]; projected CG [18]; CG [21]; Steihaug truncated CG [20]; trust-region update [19]; inexact-Newton forcing term [22]; truncated Newton with finite-difference H·v [23]; forward-mode AD and R-operator [24, 25, 26]; second-order correction [32].

## 6. String method for minimum energy paths (Ctrl+K, `--string`)

Implemented in `source/core/src/string.rs`. The path between two fixed end shapes is represented by N images (default 36: the ends and 34 inner images). Its parametrisation is the normalised arc length s in the W (Sobolev) metric, so no reaction coordinate such as C is needed. The method is the string method [27] in its simplified form [28] (relaxation, then reparametrisation), with tangents and climbing image from the nudged elastic band method [29, 30, 33]. BB / quasi-Newton optimisers for such path methods are compared in [34].

**Setup.** The second end is rotated onto the first by the optimal rigid rotation (Horn's quaternion method [35] with the row weights 1/wf). The inner images are placed on the straight line between the ends in coefficient space, with C0 and the Area / Volume targets interpolated, and are brought onto Area and Volume. There is no C constraint.

**One iteration:**
1. **Alignment.** Each image is rotated onto its predecessor, so that rigid rotations (exact symmetries of the energy) do not add path length.
2. **Tangents.** τ_j uses the upwind / energy-weighted rule of Henkelman and Jónsson [30], normalised in the W norm.
3. **Perpendicular relaxation.** Each inner image, in parallel with serial evaluations inside, runs one S block: 10 Barzilai–Borwein steps on the projected Sobolev gradient d with its component along the path removed, d⊥ = d − (⟨d, τ⟩_W / ⟨τ, τ⟩_W) τ. The non-monotone line search is the one of PRSD_BB (section 4). The image's total move per iteration is limited to half the mean image spacing, which keeps the path from zig-zagging.
   With `--string-perp off` (Alt+K) the images take the BB steps along the full projected gradient d instead of d⊥. This is the simplified string method [28]: the reparametrisation (step 6) alone removes the motion along the path. The line search then uses ⟨d, d⟩_W; the convergence measure stays |g⊥|.
4. **Climbing image** [33] (climbing string [36]; in auto mode once the path is stationary, or with `--string-climb on`):
   - The highest inner image relaxes perpendicular to the path like the others.
   - Along the path, it moves to the maximum of the parabola through its own energy and its two neighbours' energies (one step of successive parabolic interpolation [37]), over their W distances (at most half a spacing per iteration).
   - This converges to the saddle point within a few iterations. (An uphill gradient step with a capped BB length converged far too slowly: |Gp| fell only from 2.1·10⁻⁴ to 2.0·10⁻⁴ in 8 iterations.)
5. **Smoothing** (only in the first 20 iterations of a new string). Each image moves 10 % towards the mean of its neighbours (not the climbing image). Later smoothing would bias the converged path.
6. **Reparametrisation.** As in the simplified string method [28], the images are redistributed to equal arc length by piecewise linear interpolation of the coefficients along the polygon. With a climbing image, the images are equally spaced on either side of it.
7. **Restoration.** Area and Volume of the inner images are restored by constraint iteration (section 2.3).

**Hierarchical refinement** (Ctrl+H, `--string-hsteps n,k`). N members become 2N − 1 as follows:

- **Midpoints:** a new member is put between every two neighbours, at the midpoint (t_i + t_{i+1})/2 of the natural cubic spline through the members. The parameter t is the W arc length; each member is rotated onto its predecessor first. Coefficients and C0 are interpolated together, with S(mid) = (y_i + y_{i+1})/2 − (M_i + M_{i+1}) h_i²/16, where M are the spline's second derivatives from one tridiagonal solve for all components.
- **Constraints:** the new members get the mean Area / Volume targets of their neighbours and are restored onto them (5 constraint passes).
- **Step lengths:** each new image takes the geometric mean of its neighbours' BB step lengths.
- **Iterations:** k string iterations follow; the climbing image is chosen anew in each level.

Coarse strings converge in few, cheap iterations, and the refined members start almost on the path: the profile changed by less than 1 kT RMS right after an insertion in the example below.

**Convergence criterion** (`StringTol`; `--string-tol B,P,G,W`). The run stops when, for W = 5 iterations in a row:
1. the barrier (highest image above the higher end) changes by less than B = 10⁻³ kT;
2. the energy profile changes by less than P = 0.1 kT RMS over the non-climbing inner images. Each image's new energy is compared with the old profile E(s) interpolated at its new arc length, so sliding along the path (from the reparametrisation) does not count;
3. with a climbing image, its projected gradient |Gp|, perpendicular and tangential, is below G = 10⁻⁴ (saddle point).

In auto mode the climbing image starts once criteria 1 and 2 hold (or half the iteration budget is used), and the run ends when all three hold. Without a climbing image only 1 and 2 are required.

The maximum over the images of the profile change and of the displacement perpendicular to the path (relative to the spacing) are reported, but not required. A few images keep moving in flat directions: in the example, by about 10⁻² of the spacing and up to 0.27 kT per iteration, while the barrier changes by less than 10⁻⁴ kT.

**Reported per image:** s, E, E/Es, C, and |g⊥|, the Euclidean length of the perpendicular projected gradient at the start of the iteration. Per iteration the maximum |g⊥| and the maximum energy are reported. The energy profile and the path length converge first; |g⊥| of the climbing image measures the convergence of the saddle.

**Example** (`samples/L12-stomatoflip.qs2`, L = 12, 4692 grid points, about 17 s per iteration on 2 cores):

| Iterations | max E (aJ) | barrier (aJ) | path length (W) |
|---|---|---|---|
| 1 | 114.795 | 5.442 | 15.81 |
| 16 | 110.664 | 1.311 | 20.13 |
| 32 | 109.7958 | 0.4429 | 27.04 |
| 40 – 96 | 109.795625 ± 3·10⁻⁶ | 0.442755 | 27.01 |
| 112 (with 16 climbing, uphill gradient step) | 109.795684 | 0.442814 | 27.01 |
| + 25 (parabola climbing, converged) | 109.795924 | 0.443054 = 107.63 kT | 27.06 |

The saddle (climbing image 19, s = 0.513, |Gp| ≈ 5·10⁻⁷ … 2·10⁻⁶) is a biconcave discocyte between the two stomatocytes. In thermal units the barrier is 0.443 aJ / kT ≈ 108 at 298.15 K; the rate of thermally activated crossing scales like exp(−ΔE/kT) (Kramers [38]) (kT = 1.380649·10⁻⁵ T aJ). C is not monotonic along the path (80.88 → 81.78 → 80.88).

**Limits.**
- The perpendicular gradient of the non-climbing images stays at a noise level of about 10⁻³ … 10⁻¹. It is set by the step limit, the smoothing and the linear reparametrisation, and does not affect the profile.

**References for section 6:** string method [27, 28]; NEB, upwind tangent and climbing image [29, 30, 33]; climbing string [36]; optimisers for path methods [34]; optimal rotation [35]; parabolic interpolation [37]; barrier-crossing rates [38].

## 7. Choosing the steps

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

**References for section 7:** the step rules are those of sections 3–5 ([9, 10, 20, 32]).

## 8. Evaluation cost and mixed precision

One evaluation of E and its gradient has three parts per grid point: the shape and its derivatives X, X_u, …, X_vv as sums over the basis (6 × 3 dot products of length Ai), the local geometry (normals, H, SEN invariants), and the gradient as sums of basis functions times local coefficients (about 39 vector updates of length Ai). Since 2026-12-01:

- the basis values Y, Y_u, …, Y_vv at all grid points are kept in a table per model (built at the second evaluation; at most 1 GiB), instead of the Legendre recursion and sin/cos at every evaluation (that was about 45 % of the time);
- the dot products use 8 partial sums in a fixed order, so the compiler can vectorise them; results do not depend on the machine;
- on x86-64 CPUs with AVX2 the per-point pass runs in an AVX2 version (no FMA: bit-identical results);
- the Hessian-vector products (N) split the dual numbers into value and derivative parts, so the same vectorised sums apply.

Timings on one thread (L = 22, Ai = 528, 6963 grid points): E+grad 174 → 49 ms, H·v 242 → 85 ms.

**Mixed precision** (`--precision mixed[:G]`, Alt+P, default G = 1e-3, off by default):

- In the steps of s and S and in the BB steps of the string images, the basis table is float32. The products are formed in float64 (synthesis) or in float32 for blocks of 32 grid points (gradient), and all sums over the grid are float64 (mixed precision in the sense of [65, 66]: low precision only where its error is below the accuracy needed). A single evaluation is then accurate to about 1e-10 in E, A and V and 1e-7 in the gradient (relative).
- A state uses float32 only while its last |Gp| (string images: |g⊥| of the previous iteration) is above G. At a converged L = 12 shape the float32 table gives |Gp| ≈ 6e-8 where float64 gives 2e-11, so G = 1e-3 is far above the float32 noise; below G the Barzilai–Borwein line search needs energy differences that float32 tables could no longer resolve reliably.
- Always float64: the constraint iteration (A, V to 1e-7 … 1e-10), the state recorded after each step (E/Es, |Gp|, max|c| in the trace), Newton n (finite differences) and N, the Sobolev weights, the string profile, the climbing image and its parabola step, and all saved values.
- S minimisation of a perturbed L = 12 stomatocyte ends at the same energy (difference 3e-14 aJ) and |Gp| ≈ 1e-11 with or without mixed precision; the coefficients differ by 7e-6 (relative) along the rigid rotations, which leave E unchanged.

**References for section 8:** floating-point summation and error analysis [65]; mixed-precision methods [66]. The fixed-order 8-way partial sums and the |Gp| switching threshold are this implementation's own choices.

## 9. Langevin dynamics and MALA (Ctrl+J, `--langevin`)

**Target.** exp(−W/kT) with the penalty energy W = E + ρ((A − A_t)² + (V − V_t)²) of MemRBC.CUDA `MMC()`; every member is an independent chain.

**Step.** Euler–Maruyama [45] for the overdamped Langevin equation dx = −M∇W dt + √(2kT) M^½ dB:

  y = x − dt M∇W(x) + √(2 kT dt) M^½ ξ.

MALA [40] ("smart Monte Carlo" [42]) accepts y with min(1, exp(−(W(y) − W(x))/kT) q(x|y)/q(y|x)) (Metropolis–Hastings [43, 44]), q(y|x) ∝ exp(−|y − x + dt M∇W(x)|²_{M⁻¹}/(4 kT dt)); the chain then has exp(−W/kT) as its invariant distribution for any dt. Without the test (ULA) the stationary distribution is biased by O(dt) (for a Gaussian: variance / (1 − dt/2) with M = covariance; checked).

**Mobility M.** M = S^½ (I − Σ_k (1 − c_k) q_k q_kᵀ) S^½ with the Sobolev weights S. In the whitened coordinates z = S^(−½)x the penalty adds stiffness κ_k = 2ρ·(eigenvalues of [S^½∇A, S^½∇V] Gram matrix) along two directions q_k. These are typically 10³–10⁴ times stiffer than the shape modes; with M = S, the stable dt is set by them and the shape modes relax 10³ times slower. c_k = κ_ref/κ_k, κ_ref the largest eigenvalue of S^½ H_E S^½ orthogonal to the q_k (25 power iterations with the exact Hessian-vector products of N). M is computed once per run at the start point, so it is a constant preconditioner and MALA remains exact (preconditioned MALA; position-dependent metrics as in [46] are not used); noise M^½ξ, drift M∇W and the inverse M⁻¹ in q are applied in O(n).

**Step size.** Start at dt = sd²/(96 kT) with sd = 0.0065 (same variance per coefficient as the `MMC` proposal with power-1 weights). During the burn-in log dt += 0.05 (α − 0.574) per step (α the acceptance probability; 0.574 the asymptotically optimal MALA rate [41]; Robbins–Monro adaptation of the step as in adaptive MCMC [47, 48]); at its end dt is the geometric mean over the second half and stays fixed. When a run starts at a minimum, the shape modes are still cold during the burn-in and the adapted dt can be larger than ideal at equilibrium (lower acceptance afterwards, still exact); a second run in the same session starts from the adapted dt.

**Check (equipartition).** At a minimum each of the d = 3Ai − 3 quadratic degrees of freedom (the 3 rigid rotations leave W unchanged) holds kT/2: ⟨W⟩ − W_min = (d/2) kT, with W_min = E* − (λ_A² + λ_V²)/(4ρ) from the constrained minimum E* and its Lagrange multipliers. L12 stomatocyte (Ai = 168, d = 501), 8000 steps, burn-in 2000: MALA 255.6 / 252.2 kT (first / second half of the samples) for 250.5; ULA at dt = 0.01: 257.7 / 265.5 kT. With M = S: dt ≈ 1e-5 and only 10 kT after the same number of steps.

**Relation to MMC.** `MMC()` is random-walk Metropolis with uniform proposals of amplitude sd/(l(l+1)); uniform proposals are fine there but not for MALA (the reverse proposal density of a shifted box vanishes for most moves in high dimension). Random-walk Metropolis needs O(d) steps per independent sample, MALA O(d^⅓) [41].

**References for section 9:** MALA [40, 42]; Metropolis–Hastings [43, 44]; Euler–Maruyama [45]; optimal scaling 0.574 and O(d^⅓) [41]; preconditioned / Riemannian MALA [46]; step adaptation [47, 48]. The penalty-adapted mobility M (stiff A/V directions rescaled to κ_ref) is this implementation's own construction.

## 10. Inversion in a sphere (Alt+I, `--invert`)

The Möbius inversion x' = c + r²(x − c)/|x − c|² with c inside the cell maps the interior to the unbounded region and the exterior (including the lumen of inward fingers) to the new interior: the shape is turned inside out without self-intersection. It is conformal, so for ρ = x − c the principal curvatures become k'ᵢ = (|ρ|²/r²) kᵢ − 2 (ρ·n)/r² (common shift): k'₁ − k'₂ = (|ρ|²/r²)(k₁ − k₂), umbilic points stay umbilic, lines of curvature are preserved, and the Willmore energy ∫(H² − 4K) dA (H = k₁ + k₂) is invariant [50] (conformal invariance of the bending energy of vesicles [49]); with ∫K dA = 4π for a sphere, ∫H² dA is too. Not invariant: A, V, ΔA, the C0 term and the SEN energy (local area scaled by (r/|ρ|)⁴).

Implementation: the image is evaluated on a Gauss–Legendre × uniform grid (2L + 8) × (4L + 8) at the same parameter points and projected onto the real spherical harmonics (l ≥ 1; the l = 0 part, a translation, is dropped). The inversion reverses the orientation: if the volume comes out negative, x → −x (mirror). The parameter sphere is then re-centred by hyperbolic translations T_c(p) = ((1 − |c|²)p − 2(1 − c·p)c)/(1 − 2c·p + |c|²), c = 0.9 × the area-weighted centroid of the parameter points, until the centroid vanishes (Möbius balancing: a conformal parametrisation stays conformal; Möbius normalisation of conformal maps as in [51, 52]), X'(q) = X(T⁻¹(q)), projected again, and scaled to the original area. C0 → −C0 (orientation), Area and Volume targets = the values before. Centre: medial points from the shrinking-ball estimate [53] r_i = min_j |x_i − x_j|²/(2 n_i·(x_i − x_j)) (centre x_i − r_i n_i); default the one with r ≥ r_max/4 that minimises the area-weighted variance of log|x − c| (least distortion), or the largest ball.

St26 (L = 28, 8 inward fingers): ∫H² changes by +10 % (projection at L = 28), Ws rises from 30 aJ to 2·10⁵ aJ (3·10⁶ without the Möbius re-centring); the image is a starting shape for minimisation, not a minimum. Fingers far from c become small (scale r²/|ρ|²), and the basis truncation shows as ripples where the image is finely detailed.

**References for section 10:** conformal invariance of the Willmore / bending energy [49, 50]; Möbius normalisation [51, 52]; shrinking-ball medial axis [53]. The least-distortion choice of the centre and the stored-coefficient involution are this implementation's own.

## 11. Low-eigenvalue modes (Alt+N)

The modes solve H_L v = μ W v on the tangent space T = {v : J v = 0} of the constraints (Area, Volume, and C when it is held), with the three rigid rotations (generators of the l = 1 rotation) added to J; H_L is the Hessian of the Lagrangian E − λ·Q with the multipliers of the Sobolev projection, W = S⁻¹ the metric of the active Sobolev weights. The operator v ↦ P S H_L v (P: W-orthogonal projection onto T) is self-adjoint in the W inner product, so Lanczos [54] in that inner product (full re-orthogonalisation [55], up to 90 steps, one exact Hessian-vector product each, hvp.rs) gives the lowest Ritz pairs; eigenvalues of the tridiagonal matrix by cyclic Jacobi [56]. Residual: β_m |y_m| / (|μ| + ‖T‖). Checked on L12-stomatoflip (test modes.rs): Rayleigh quotients with fresh products equal μ to all printed digits, dA·v and dV·v vanish to 1e-16, μ > 0 at the minimum, the axisymmetric shape gives degenerate pairs.

μ depends on the metric (it is a stiffness per unit W-norm²), the order of the modes and their sign do not. The display evaluates the displacement X(v) on the display mesh (X is linear in the coefficients), normalised to a largest displacement of 1; the normal part Σ(δX·n)² / Σ|δX|² separates shape modes from tangential (material) ones, which cost only shear energy and are among the softest.

**References for section 11:** Lanczos [54]; re-orthogonalisation and Ritz residual bounds [55]; Jacobi eigenvalue method [56]; Hessian-vector products as in section 5.4 [24, 26].

## 12. Saddles and neighbouring minima along a mode (Alt+Shift+N, `--mode-string`) — EXPERIMENTAL

From a minimum x₀ and a chosen low mode v (section 11), in each direction ±v:

1. **Activation** (as the activation–relaxation technique, ART [57], and ART nouveau with Lanczos mode tracking [58]): x = x₀ ± 2h v, then per iteration the followed mode is re-identified at x (30 Lanczos steps started from the previous v; the Ritz vector of largest |⟨y, v⟩_W|, accepted above 0.7, else v is kept with its Rayleigh quotient), and while its eigenvalue μ > 0: a fixed step h along v and 5 Barzilai–Borwein steps on the gradient perpendicular to v with line search (h = 0.01 |x₀|_W).
2. **Convergence to the saddle** once μ < 0 (eigenvector following [60]): the Newton step −(g·v)/μ along v (capped at h), then the perpendicular descent; stop at |Gp| < 1e-5 with μ < 0.
3. **Descent** into the next minimum: x_s ± 3h v, PRSD_BB blocks until |Gp| < 1e-3, then exact Newton steps. A minimum within 2 % of |x₀|_W of x₀ (after the optimal rotation) counts as falling back.

The two directions run in parallel. Then a string through min₋ … saddle₋ … x₀ … saddle₊ … min₊: each part (climb, descent per side) resampled at equal W arc length with images in proportion to its length (at least 4), and relaxed by the string method (section 6) with **multi-climbing** (an extension of the climbing image [33] and climbing string [36] to several maxima, not taken from a published implementation): every interior energy maximum is a climbing image (parabola step along the path, perpendicular relaxation, fixed in the reparametrisation, which spaces the others equally between the fixed images), converged when the largest |Gp| of the climbing images is below G. Also `--string-climb multi` for ordinary strings.

Dimer steps [59] (the gradient component along the mode reversed) were tried for the activation and dropped: the followed mode drifted continuously into soft tangential (material) modes without a barrier. Test (mode_search.rs): from the image next to the barrier of a short L12 string the search reaches the saddle (μ = −0.0915, |Gp| 1e-5, 61 iterations) and the descent one of the two end minima.

**References for section 12:** ART / ART nouveau [57, 58]; dimer method [59]; eigenvector following [60]; climbing image / climbing string [33, 36]; string method [27, 28]; energy landscapes, networks of minima and saddles (for `--explore`) [61, 62, 63].

## 13. Parameters for a given shape (Alt+F, `--fit-params`) — EXPERIMENTAL

At a fixed shape X the energy is linear in the moduli: E = K_b W₁ − K_b C0 C + ½ K_b C0² A + K_ADE C²/A + Ka S_a + μ S_μ (W₁ the bending integral without C0; S_a, S_μ the area-stretch and shear integrals with the fixed coefficients a2…a4, b0…b2). Its gradient is g = K_b g_b + x₀ g_C0 + x₁ g_ADE + x₂ g_Ka + x₃ g_μ with x = (K_b C0, K_ADE, Ka, μ); each g is an evaluation with only that modulus set (the C0² A term is a multiple of ∇A and falls into the area multiplier). X is an equilibrium when the projection P g = S (g − Jᵀλ) onto the tangent space of the Area / Volume constraints vanishes. With K_b fixed (it sets the energy scale) the free subset of x minimising ‖P g‖_W² solves a small normal system (linear least squares [64]) (Gram matrix of the projected gradients in the W inner product); every subset is computed, the others at their present values; rows with a negative modulus are infeasible.

**Identifiability.** ∇(C²/A) = (2C/A) ∇C − (C²/A²) ∇A, so after the projection g_ADE and g_C0 are both multiples of P∇C: correlation −1. A single shape determines only the combination K_b C0 − 2 K_ADE C/A, i.e. C0_eff = C0 − 2 (K_ADE/K_b) C/A; C0 is fitted at the given K_ADE. Ka and μ are separable (correlation −0.74 on the L12 minimum). Test (fit_params.rs): the L12 minimum (C0 = −2, Ka = 5, μ = 2.5) with C0 = 0, Ka = 3, μ = 4 set: the fit returns −2.00000, 5.00000, 2.50000 with |Gp| 0.5 → 1e-14; with K_ADE 0.5 instead of 0.2 the fitted C0 changes (−2 → −0.267), C0_eff (−3.15543) does not.

Caveats for measured shapes: the residual is judged against the noise of the shape at degree L; Ws depends on the (unknown) material parametrisation — a conformal one is an assumption; a stationary point is a minimum only if the constrained Hessian is positive (Alt+N after applying).

**References for section 13:** linear least squares [64]; the C0 / K_ADE degeneracy follows from the ADE form [2].

## 14. Relation to the ADE model (Miao et al. 1994; Lim, Wortis & Mukhopadhyay 2002)

The bending part of the model is the area-difference-elasticity (ADE) model with the preferred area difference set to zero and the spontaneous curvature C0 as the shape parameter:

E = K_b/2 ∫(k₁ + k₂ − C0)² dA + K_ADE C²/A + W_s,  C = ∫(k₁ + k₂) dA.

The ADE model as used by Lim et al. (with their skeleton energy W_s, which is identical to the one here, see the README) reads

E_ADE = κ_b/2 ∫(k₁ + k₂ − C0′)² dA + κ̄π/(2AD²) (ΔA − ΔA0)² + W_s,  ΔA = D·C,

with D the distance between the neutral surfaces of the two leaflets. Expanded, both are κ/2 ∫(k₁ + k₂)² dA + (quadratic in C) − (linear in C) + (terms in A only). At fixed area (a constraint here and there) they are the same functional up to a constant, i.e. with the same shapes, stabilities, modes and barriers, if and only if

- K_b = κ_b,
- K_ADE = κ̄π/2 (Lim et al.: κ̄/κ_b = 2/π, so K_ADE = κ_b = 0.2 aJ, the standard value),
- K_b·C0 = κ_b·C0′ + κ̄π·ΔA0/(A·D).

Only the combination in the last line is determined by the shapes (also seen in the parameter fit, section 13: C0 and K_ADE act along the same direction). Ways to express it:

1. **Lim et al.'s effective relaxed area difference** Δā0 = ΔA0/A + κ_b·D·C0′/(πκ̄) (their figures, in %). Inserting the conditions above:

   **C0 = (πκ̄ / (κ_b·D)) · Δā0 = (2 K_ADE / (K_b·D)) · Δā0**,  Δā0 = K_b·D·C0 / (2 K_ADE);

   with κ̄/κ_b = 2/π: Δā0 = D·C0/2. This conversion needs D, which the model does not contain and which is not fixed by the shapes; a value of D is an assumption made only for comparisons.

2. **D-free: the preferred integrated curvature.** Completing the square, K_ADE C²/A − K_b C0 C = (K_ADE/A)(C − C_pref)² + const with

   **C_pref = K_b·C0·A / (2 K_ADE)**  (= ΔA0,eff / D; µm).

   In the reduced variables of Miao et al. (sphere: 1), the shape's area difference and the preferred one are

   **Δa = C / (8π R_A),  Δa0 = C_pref / (8π R_A) = K_b·C0·A / (16π K_ADE R_A),**  R_A = (A/4π)^½,

   both without D. For A = 140 µm² (R_A = 3.3378 µm, 8πR_A = 83.888 µm) and K_ADE = K_b: Δa0 = 0.8344·C0 (C0 in µm⁻¹). Conversely C0 = 2 K_ADE · 8π R_A · Δa0 / (K_b A) = Δa0 / 0.8344.

A model C0 can therefore be placed on the Δa0 axis of Miao et al. without assumptions, and on Lim et al.'s Δā0 axis only with an assumed D (Δā0 = Δa0 · 8π D R_A / A = Δa0 · 2D/R_A). The constant energy offset between the two forms (terms in A, C0 and ΔA0 only) shifts reported energies and the area multiplier, not energy differences between shapes.

**References for section 14:** ADE model [2]; RBC shapes with ADE and shear network [3]; Helfrich energy [1].

## 15. AI Suggested References

One representative or original reference per topic, suggested by the AI assistant. Numbers are cited in brackets in the text and in the "References for section …" line at the end of each section. Refs. 1–39 and those marked ✓ were checked against Crossref (DOI, authors, title, volume, pages). Refs. marked **†** are from the assistant's training data and were **not** checked against Crossref: **check them manually** before citing. Refs. 9, 37, 50 and 56 have no DOI.

**Model and representation**

1. **Helfrich bending energy.** W. Helfrich: Elastic properties of lipid bilayers: theory and possible experiments. *Z. Naturforsch. C* 28, 693–703 (1973). doi:[10.1515/znc-1973-11-1209](https://doi.org/10.1515/znc-1973-11-1209)
2. **Area-difference elasticity (ADE).** L. Miao, U. Seifert, M. Wortis, H.-G. Döbereiner: Budding transitions of fluid-bilayer vesicles: the effect of area-difference elasticity. *Phys. Rev. E* 49, 5389–5407 (1994). doi:[10.1103/PhysRevE.49.5389](https://doi.org/10.1103/PhysRevE.49.5389)
3. **Shear-elastic network, RBC shape sequence.** G. H. W. Lim, M. Wortis, R. Mukhopadhyay: Stomatocyte–discocyte–echinocyte sequence of the human red blood cell: evidence for the bilayer-couple hypothesis from membrane mechanics. *PNAS* 99, 16766–16769 (2002). doi:[10.1073/pnas.202617299](https://doi.org/10.1073/pnas.202617299)
4. **Spherical-harmonic surface parametrisation.** Ch. Brechbühler, G. Gerig, O. Kübler: Parametrization of closed surfaces for 3-D shape description. *Comput. Vis. Image Underst.* 61, 154–170 (1995). doi:[10.1006/cviu.1995.1013](https://doi.org/10.1006/cviu.1995.1013)

**Gradient methods (s, S)**

5. **Sobolev gradients.** J. W. Neuberger: *Sobolev Gradients and Differential Equations*. Lecture Notes in Mathematics 1670, Springer (1997); 2nd ed. 2010 (DOI of the 2nd ed.). doi:[10.1007/978-3-642-04041-2](https://doi.org/10.1007/978-3-642-04041-2)
6. **Gradient projection, nonlinear constraints.** J. B. Rosen: The gradient projection method for nonlinear programming. Part II. Nonlinear constraints. *J. SIAM* 9, 514–532 (1961). doi:[10.1137/0109044](https://doi.org/10.1137/0109044)
7. **Minimum-norm Newton / Gauss–Newton for underdetermined systems (constraint iteration).** A. Ben-Israel: A Newton–Raphson method for the solution of systems of equations. *J. Math. Anal. Appl.* 15, 243–252 (1966). doi:[10.1016/0022-247X(66)90115-6](https://doi.org/10.1016/0022-247X(66)90115-6)
8. **Pseudo-inverse.** R. Penrose: A generalized inverse for matrices. *Proc. Cambridge Philos. Soc.* 51, 406–413 (1955). doi:[10.1017/S0305004100030401](https://doi.org/10.1017/S0305004100030401)
9. **Steepest descent.** A. Cauchy: Méthode générale pour la résolution des systèmes d'équations simultanées. *C. R. Acad. Sci. Paris* 25, 536–538 (1847).
10. **Barzilai–Borwein step.** J. Barzilai, J. M. Borwein: Two-point step size gradient methods. *IMA J. Numer. Anal.* 8, 141–148 (1988). doi:[10.1093/imanum/8.1.141](https://doi.org/10.1093/imanum/8.1.141)
11. **Adaptive BB (switching BB1/BB2).** B. Zhou, L. Gao, Y.-H. Dai: Gradient methods with adaptive step-sizes. *Comput. Optim. Appl.* 35, 69–86 (2006). doi:[10.1007/s10589-006-6446-0](https://doi.org/10.1007/s10589-006-6446-0)
12. **Non-monotone line search.** L. Grippo, F. Lampariello, S. Lucidi: A nonmonotone line search technique for Newton's method. *SIAM J. Numer. Anal.* 23, 707–716 (1986). doi:[10.1137/0723046](https://doi.org/10.1137/0723046)
13. **Globalised BB (BB + non-monotone search).** M. Raydan: The Barzilai and Borwein gradient method for the large scale unconstrained minimization problem. *SIAM J. Optim.* 7, 26–33 (1997). doi:[10.1137/S1052623494266365](https://doi.org/10.1137/S1052623494266365)
14. **Spectral projected gradient (projected BB).** E. G. Birgin, J. M. Martínez, M. Raydan: Nonmonotone spectral projected gradient methods on convex sets. *SIAM J. Optim.* 10, 1196–1211 (2000). doi:[10.1137/S1052623497330963](https://doi.org/10.1137/S1052623497330963)
15. **Armijo sufficient decrease.** L. Armijo: Minimization of functions having Lipschitz continuous first partial derivatives. *Pacific J. Math.* 16, 1–3 (1966). doi:[10.2140/pjm.1966.16.1](https://doi.org/10.2140/pjm.1966.16.1)

**Newton / SQP (n, N)**

16. **Sequential quadratic programming.** P. T. Boggs, J. W. Tolle: Sequential quadratic programming. *Acta Numerica* 4, 1–51 (1995). doi:[10.1017/S0962492900002518](https://doi.org/10.1017/S0962492900002518)
17. **Trust-region SQP with normal/tangential (Byrd–Omojokun) steps and projected CG.** M. Lalee, J. Nocedal, T. Plantenga: On the implementation of an algorithm for large-scale equality constrained optimization. *SIAM J. Optim.* 8, 682–706 (1998). doi:[10.1137/S1052623493262993](https://doi.org/10.1137/S1052623493262993)
18. **Projected (constraint-preconditioned) CG.** N. I. M. Gould, M. E. Hribar, J. Nocedal: On the solution of equality constrained quadratic programming problems arising in optimization. *SIAM J. Sci. Comput.* 23, 1376–1395 (2001). doi:[10.1137/S1064827598345667](https://doi.org/10.1137/S1064827598345667)
19. **Trust-region methods (acceptance ratio ρ, radius update).** A. R. Conn, N. I. M. Gould, Ph. L. Toint: *Trust-Region Methods*. MPS-SIAM Series on Optimization, SIAM (2000). doi:[10.1137/1.9780898719857](https://doi.org/10.1137/1.9780898719857)
20. **Truncated CG in a trust region (Steihaug).** T. Steihaug: The conjugate gradient method and trust regions in large scale optimization. *SIAM J. Numer. Anal.* 20, 626–637 (1983). doi:[10.1137/0720042](https://doi.org/10.1137/0720042)
21. **Conjugate gradients.** M. R. Hestenes, E. Stiefel: Methods of conjugate gradients for solving linear systems. *J. Res. Natl. Bur. Stand.* 49, 409–436 (1952). doi:[10.6028/jres.049.044](https://doi.org/10.6028/jres.049.044)
22. **Inexact Newton, forcing terms.** R. S. Dembo, S. C. Eisenstat, T. Steihaug: Inexact Newton methods. *SIAM J. Numer. Anal.* 19, 400–408 (1982). doi:[10.1137/0719025](https://doi.org/10.1137/0719025)
23. **Truncated Newton with finite-difference H·v (n).** S. G. Nash: A survey of truncated-Newton methods. *J. Comput. Appl. Math.* 124, 45–59 (2000). doi:[10.1016/S0377-0427(00)00426-X](https://doi.org/10.1016/S0377-0427(00)00426-X)
24. **Forward-mode AD (dual numbers).** R. E. Wengert: A simple automatic derivative evaluation program. *Commun. ACM* 7, 463–464 (1964). doi:[10.1145/355586.364791](https://doi.org/10.1145/355586.364791)
25. **Automatic differentiation, second derivatives.** A. Griewank, A. Walther: *Evaluating Derivatives: Principles and Techniques of Algorithmic Differentiation*, 2nd ed., SIAM (2008). doi:[10.1137/1.9780898717761](https://doi.org/10.1137/1.9780898717761)
26. **Exact Hessian-vector products (N).** B. A. Pearlmutter: Fast exact multiplication by the Hessian. *Neural Comput.* 6, 147–160 (1994). doi:[10.1162/neco.1994.6.1.147](https://doi.org/10.1162/neco.1994.6.1.147)

**Minimum energy paths (string method)**

27. **String method.** W. E, W. Ren, E. Vanden-Eijnden: String method for the study of rare events. *Phys. Rev. B* 66, 052301 (2002). doi:[10.1103/PhysRevB.66.052301](https://doi.org/10.1103/PhysRevB.66.052301)
28. **Simplified string method (relax, then reparametrise by arc length).** W. E, W. Ren, E. Vanden-Eijnden: Simplified and improved string method for computing the minimum energy paths in barrier-crossing events. *J. Chem. Phys.* 126, 164103 (2007). doi:[10.1063/1.2720838](https://doi.org/10.1063/1.2720838)
29. **Nudged elastic band.** H. Jónsson, G. Mills, K. W. Jacobsen: Nudged elastic band method for finding minimum energy paths of transitions. In: B. J. Berne, G. Ciccotti, D. F. Coker (eds.), *Classical and Quantum Dynamics in Condensed Phase Simulations*, World Scientific, 385–404 (1998). doi:[10.1142/9789812839664_0016](https://doi.org/10.1142/9789812839664_0016)
30. **Upwind tangent.** G. Henkelman, H. Jónsson: Improved tangent estimate in the nudged elastic band method for finding minimum energy paths and saddle points. *J. Chem. Phys.* 113, 9978–9985 (2000). doi:[10.1063/1.1323224](https://doi.org/10.1063/1.1323224)

**General**

31. **Optimisation on manifolds, retractions.** P.-A. Absil, R. Mahony, R. Sepulchre: *Optimization Algorithms on Matrix Manifolds*. Princeton University Press (2008). doi:[10.1515/9781400830244](https://doi.org/10.1515/9781400830244)
32. **Textbook (line search, SQP, second-order correction, CG).** J. Nocedal, S. J. Wright: *Numerical Optimization*, 2nd ed., Springer (2006). doi:[10.1007/978-0-387-40065-5](https://doi.org/10.1007/978-0-387-40065-5)
**Minimum energy paths (continued)**

33. **Climbing image.** G. Henkelman, B. P. Uberuaga, H. Jónsson: A climbing image nudged elastic band method for finding saddle points and minimum energy paths. *J. Chem. Phys.* 113, 9901–9904 (2000). doi:[10.1063/1.1329672](https://doi.org/10.1063/1.1329672)
34. **Optimisers for path methods (BB, L-BFGS, FIRE, …).** D. Sheppard, R. Terrell, G. Henkelman: Optimization methods for finding minimum energy paths. *J. Chem. Phys.* 128, 134106 (2008). doi:[10.1063/1.2841941](https://doi.org/10.1063/1.2841941)
35. **Optimal rigid rotation (quaternions).** B. K. P. Horn: Closed-form solution of absolute orientation using unit quaternions. *J. Opt. Soc. Am. A* 4, 629–642 (1987). doi:[10.1364/JOSAA.4.000629](https://doi.org/10.1364/JOSAA.4.000629)
36. **Climbing string method.** W. Ren, E. Vanden-Eijnden: A climbing string method for saddle point search. *J. Chem. Phys.* 138, 134105 (2013). doi:[10.1063/1.4798344](https://doi.org/10.1063/1.4798344)
37. **Successive parabolic interpolation.** R. P. Brent: *Algorithms for Minimization without Derivatives*. Prentice-Hall (1973).
38. **Barrier crossing rates (kT scale).** H. A. Kramers: Brownian motion in a field of force and the diffusion model of chemical reactions. *Physica* 7, 284–304 (1940). doi:[10.1016/S0031-8914(40)90098-2](https://doi.org/10.1016/S0031-8914(40)90098-2)
39. **Hutchinson estimator (diagonal of the Hessian for the weights).** M. F. Hutchinson: A stochastic estimator of the trace of the influence matrix for Laplacian smoothing splines. *Commun. Stat. Simul. Comput.* 18, 1059–1076 (1989). doi:[10.1080/03610918908812806](https://doi.org/10.1080/03610918908812806)

**Langevin dynamics and MALA (section 9)**

40. ✓ **MALA, convergence of Langevin discretisations.** G. O. Roberts, R. L. Tweedie: Exponential convergence of Langevin distributions and their discrete approximations. *Bernoulli* 2, 341–363 (1996). doi:[10.2307/3318418](https://doi.org/10.2307/3318418)
41. ✓ **Optimal scaling of MALA (acceptance 0.574, O(d^⅓)).** G. O. Roberts, J. S. Rosenthal: Optimal scaling of discrete approximations to Langevin diffusions. *J. R. Stat. Soc. B* 60, 255–268 (1998). doi:[10.1111/1467-9868.00123](https://doi.org/10.1111/1467-9868.00123)
42. ✓ **Smart Monte Carlo (Langevin proposal with acceptance test).** P. J. Rossky, J. D. Doll, H. L. Friedman: Brownian dynamics as smart Monte Carlo simulation. *J. Chem. Phys.* 69, 4628–4633 (1978). doi:[10.1063/1.436415](https://doi.org/10.1063/1.436415)
43. ✓ **Metropolis algorithm.** N. Metropolis, A. W. Rosenbluth, M. N. Rosenbluth, A. H. Teller, E. Teller: Equation of state calculations by fast computing machines. *J. Chem. Phys.* 21, 1087–1092 (1953). doi:[10.1063/1.1699114](https://doi.org/10.1063/1.1699114)
44. † **Metropolis–Hastings (asymmetric proposals).** W. K. Hastings: Monte Carlo sampling methods using Markov chains and their applications. *Biometrika* 57, 97–109 (1970). doi:[10.1093/biomet/57.1.97](https://doi.org/10.1093/biomet/57.1.97)
45. † **Euler–Maruyama scheme.** P. E. Kloeden, E. Platen: *Numerical Solution of Stochastic Differential Equations*. Springer (1992). doi:[10.1007/978-3-662-12616-5](https://doi.org/10.1007/978-3-662-12616-5)
46. † **Preconditioned / Riemannian MALA.** M. Girolami, B. Calderhead: Riemann manifold Langevin and Hamiltonian Monte Carlo methods. *J. R. Stat. Soc. B* 73, 123–214 (2011). doi:[10.1111/j.1467-9868.2010.00765.x](https://doi.org/10.1111/j.1467-9868.2010.00765.x)
47. ✓ **Adaptive MCMC (stochastic-approximation step adaptation).** C. Andrieu, J. Thoms: A tutorial on adaptive MCMC. *Stat. Comput.* 18, 343–373 (2008). doi:[10.1007/s11222-008-9110-y](https://doi.org/10.1007/s11222-008-9110-y)
48. ✓ **Adaptive MALA.** Y. F. Atchadé: An adaptive version for the Metropolis adjusted Langevin algorithm with a truncated drift. *Methodol. Comput. Appl. Probab.* 8, 235–254 (2006). doi:[10.1007/s11009-006-8550-0](https://doi.org/10.1007/s11009-006-8550-0)

**Inversion (section 10)**

49. † **Conformal invariance of vesicle bending energy.** F. Jülicher, U. Seifert, R. Lipowsky: Conformal degeneracy and conformal diffusion of vesicles. *Phys. Rev. Lett.* 71, 452–455 (1993). doi:[10.1103/PhysRevLett.71.452](https://doi.org/10.1103/PhysRevLett.71.452)
50. † **Conformal invariance of the Willmore energy.** J. H. White: A global invariant of conformal mappings in space. *Proc. Amer. Math. Soc.* 38, 162–164 (1973).
51. † **Möbius normalisation of discrete conformal maps.** B. Springborn, P. Schröder, U. Pinkall: Conformal equivalence of triangle meshes. *ACM Trans. Graph.* 27(3), 77 (2008). doi:[10.1145/1360612.1360676](https://doi.org/10.1145/1360612.1360676)
52. † **Möbius centring of spherical parametrisations.** A. Baden, K. Crane, M. Kazhdan: Möbius registration. *Comput. Graph. Forum* 37(5), 211–220 (2018). doi:[10.1111/cgf.13503](https://doi.org/10.1111/cgf.13503)
53. † **Shrinking-ball medial axis.** J. Ma, S. W. Bae, S. Choi: 3D medial axis point approximation using nearest neighbors and the normal field. *Visual Comput.* 28, 7–19 (2012). doi:[10.1007/s00371-011-0594-7](https://doi.org/10.1007/s00371-011-0594-7)

**Eigenmodes (section 11)**

54. † **Lanczos method.** C. Lanczos: An iteration method for the solution of the eigenvalue problem of linear differential and integral operators. *J. Res. Natl. Bur. Stand.* 45, 255–282 (1950). doi:[10.6028/jres.045.026](https://doi.org/10.6028/jres.045.026)
55. † **Lanczos with re-orthogonalisation, Ritz residuals.** B. N. Parlett: *The Symmetric Eigenvalue Problem*. SIAM Classics (1998). doi:[10.1137/1.9781611971163](https://doi.org/10.1137/1.9781611971163)
56. † **Jacobi eigenvalue method (textbook).** G. H. Golub, C. F. Van Loan: *Matrix Computations*, 4th ed., Johns Hopkins University Press (2013), section 8.5.

**Saddles and landscapes (section 12)**

57. ✓ **Activation–relaxation technique (ART).** G. T. Barkema, N. Mousseau: Event-based relaxation of continuous disordered systems. *Phys. Rev. Lett.* 77, 4358–4361 (1996). doi:[10.1103/PhysRevLett.77.4358](https://doi.org/10.1103/PhysRevLett.77.4358)
58. † **ART nouveau (Lanczos for the lowest mode).** R. Malek, N. Mousseau: Dynamics of Lennard-Jones clusters: a characterization of the activation-relaxation technique. *Phys. Rev. E* 62, 7723–7728 (2000). doi:[10.1103/PhysRevE.62.7723](https://doi.org/10.1103/PhysRevE.62.7723)
59. † **Dimer method.** G. Henkelman, H. Jónsson: A dimer method for finding saddle points on high dimensional potential surfaces using only first derivatives. *J. Chem. Phys.* 111, 7010–7022 (1999). doi:[10.1063/1.480097](https://doi.org/10.1063/1.480097)
60. † **Eigenvector following.** C. J. Cerjan, W. H. Miller: On finding transition states. *J. Chem. Phys.* 75, 2800–2806 (1981). doi:[10.1063/1.442352](https://doi.org/10.1063/1.442352)
61. † **Energy landscapes (minima, saddles, connectivity).** D. J. Wales: *Energy Landscapes*. Cambridge University Press (2003). doi:[10.1017/CBO9780511721724](https://doi.org/10.1017/CBO9780511721724)
62. † **Discrete path sampling (database of minima and transition states).** D. J. Wales: Discrete path sampling. *Mol. Phys.* 100, 3285–3305 (2002). doi:[10.1080/00268970210162691](https://doi.org/10.1080/00268970210162691)
63. † **Disconnectivity graphs.** O. M. Becker, M. Karplus: The topology of multidimensional potential energy surfaces: theory and application to peptide structure and kinetics. *J. Chem. Phys.* 106, 1495–1517 (1997). doi:[10.1063/1.473299](https://doi.org/10.1063/1.473299)

**Least squares, precision, quadrature (sections 2, 8, 13)**

64. † **Linear least squares.** C. L. Lawson, R. J. Hanson: *Solving Least Squares Problems*. SIAM Classics (1995). doi:[10.1137/1.9781611971217](https://doi.org/10.1137/1.9781611971217)
65. † **Floating-point error analysis, summation.** N. J. Higham: *Accuracy and Stability of Numerical Algorithms*, 2nd ed., SIAM (2002). doi:[10.1137/1.9780898718027](https://doi.org/10.1137/1.9780898718027)
66. † **Mixed-precision methods.** A. Abdelfattah et al.: A survey of numerical linear algebra methods utilizing mixed-precision arithmetic. *Int. J. High Perform. Comput. Appl.* 35, 344–369 (2021). doi:[10.1177/10943420211003313](https://doi.org/10.1177/10943420211003313)
67. † **Rotation of real spherical harmonics.** D. Pinchon, P. E. Hoggan: Rotation matrices for real spherical harmonics: general rotations of atomic orbitals in space-fixed axes. *J. Phys. A* 40, 1597–1610 (2007). doi:[10.1088/1751-8113/40/7/011](https://doi.org/10.1088/1751-8113/40/7/011)
68. † **Fibonacci grid on the sphere.** Á. González: Measurement of areas on a sphere using Fibonacci and latitude–longitude lattices. *Math. Geosci.* 42, 49–64 (2010). doi:[10.1007/s11004-009-9257-x](https://doi.org/10.1007/s11004-009-9257-x)
