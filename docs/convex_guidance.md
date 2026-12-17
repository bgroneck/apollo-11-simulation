# Convex powered-descent guidance (Phase 2B)

Code: `descent/guidance/convex_problem.py` (one SOCP solve) and
`descent/guidance/convex.py` (closed-loop law). Tests: `tests/test_convex.py`.
Run: `python3 scripts/run_convex.py`.

Frame, units, and sign conventions are those of `docs/CONVENTIONS.md`
(frame L: origin at the landing site, x downrange, y crossrange, z up at the
site; SI units). Equation labels (C1), (C2), ... are referenced from the code.

## Sources

No primary source on convex powered-descent guidance is uploaded to the
project. The formulation follows the published lossless-convexification
approach as recalled from model knowledge; every citation below is
`[UNVERIFIED: from model knowledge]` and listed in `docs/SOURCES.md`:

- [AP07] B. Açıkmeşe, S. R. Ploen, "Convex programming approach to powered
  descent guidance for Mars landing", J. Guidance, Control, and Dynamics
  30(5), 2007. Change of variables, the log-mass variable, the Taylor
  approximations of the thrust bounds, and the exact-mass linearisation
  point `z0(t)`.
- [BAS10] L. Blackmore, B. Açıkmeşe, D. P. Scharf, "Minimum-landing-error
  powered-descent guidance for Mars landing using convex optimization",
  JGCD 33(4), 2010. Glide-slope cone, line search over the final time.
- [ACB13] B. Açıkmeşe, J. M. Carson III, L. Blackmore, "Lossless
  convexification of nonconvex control bound and pointing constraints of the
  soft landing optimal control problem", IEEE Trans. Control Systems
  Technology 21(6), 2013. Pointing constraint, conditions for losslessness.

The derivation below is written out independently; the equation forms are
standard but have not been checked against the papers' equation numbers.
Where this implementation departs from the papers (spherical rotating-Moon
gravity, hold-aware first interval, terminal mode) it is said so.

## 1. The original (non-convex) problem

Variables, all in frame L:

| Symbol | Meaning | Unit |
|---|---|---|
| `r(t)`, `v(t)` | position, velocity | m, m/s |
| `m(t)` | mass | kg |
| `T(t)` | thrust vector | N |
| `a_ext(r, v)` | non-thrust acceleration: gravity plus Coriolis and centrifugal terms of the rotating frame L (`descent/gravity.py`) | m/s^2 |
| `rho1`, `rho2` | minimum and maximum thrust magnitude (`min_throttle * max_thrust`, `max_thrust`) | N |
| `alpha = 1 / (Isp g0)` | mass-flow coefficient | s/m |
| `t_f` | final time (free) | s |

Dynamics (same as the simulator, `docs/CONVENTIONS.md`):

    dr/dt = v,   dv/dt = T/m + a_ext(r, v),   dm/dt = -alpha |T|              (C1)

Minimum-fuel problem: maximise `m(t_f)`, equivalently minimise
`∫ |T| dt`, subject to (C1), the thrust bounds

    rho1 <= |T(t)| <= rho2                                                     (C2)

the initial state, the terminal state `r(t_f) = r_target`,
`v(t_f) = v_target`, `m(t_f) >= m_dry`, the ground, and the glide-slope and
optional pointing constraints below.

The lower bound in (C2) makes the feasible set of `T` an annulus, which is
not convex; the division `T/m` makes the dynamics nonlinear. These are the
two obstacles the next section removes.

## 2. Change of variables and relaxation [AP07]

Define the thrust acceleration, a slack, and the log of the mass ratio:

    u = T / m,    sigma = Gamma / m,    z = ln(m / m0)                         (C3)

where `Gamma` is a slack bounding `|T|` and `m0` is the mass at the start of
the solve (so `z(0) = 0`). Then `dv/dt = u + a_ext` is linear in `u`, and

    dm/dt = -alpha Gamma   =>   dz/dt = (dm/dt) / m = -alpha sigma           (C3)

is linear in `sigma`. The non-convex bound (C2) is replaced by

    |u| <= sigma                                                              (C4)
    rho1 e^{-z} / m0 <= sigma <= rho2 e^{-z} / m0                             (C5)

(using `1/m = e^{-z} / m0`). Relaxing `|T| = Gamma` to `|T| <= Gamma` makes
(C4) a second-order cone. Lossless convexification is the result that, under
conditions stated in [ACB13] (controllability of the linear dynamics and the
constraint geometry), an optimal solution of the relaxed problem has
`|u| = sigma` almost everywhere, so it is also optimal for the original
problem. This implementation does not rely on the theorem: the tightness
`|u_k| = sigma_k` is checked on every test problem (section 7).

Mass is also bounded by what the engine can physically do from `m0`:

    ln(m0 - alpha rho2 t) <= z(t) + ln m0 <= ln(m0 - alpha rho1 t)            (C6)

(the left side is the mass if the engine ran at full thrust the whole time,
the right side at minimum thrust). In code both sides are floored at the dry
mass so the logarithms stay defined. Define `z0(t)` as the left side minus
`ln m0`, the log-mass ratio of the full-thrust profile.

## 3. Convex approximations of the thrust bounds [AP07]

(C5) is still not convex: `rho1 e^{-z}` is a convex function on the
lower-bound side (a convex function ≤ variable defines a convex set, which is
fine) but `sigma <= rho2 e^{-z}` bounds a variable by a convex function from
above, which is not a convex set. Both sides are approximated around `z0(t)`,
with `delta = z - z0 >= 0` by (C6) and `mu_i = rho_i e^{-z0} / m0`:

    sigma >= mu1 [1 - delta + delta^2 / 2]                                     (C8)
    sigma <= mu2 [1 - delta]                                                   (C9)

(C8) is a convex quadratic (a second-order cone after canonicalisation) and
(C9) is linear. Both are conservative:

- `e^{-delta} <= 1 - delta + delta^2/2` for `delta >= 0` (alternating Taylor
  series; the next term `-delta^3/6` is negative), so (C8) asks for at least
  the true minimum.
- `e^{-delta} >= 1 - delta` for all `delta` (tangent of a convex function),
  so (C9) allows at most the true maximum.

The conservatism of (C9) is about `delta^2 / 2` of max thrust; it shows as a
maximum throttle of about 0.999 instead of 1 late in long burns. In the
closed loop the command is formed at the start of each solve, where `z = 0 =
z0`, so the commanded thrust bounds are exact there.

In code (C8) is expanded as `qa z^2 - qb z + qc <= sigma` with
`qa = mu1/2`, `qb = mu1 (1 + z0)`, `qc = mu1 (1 + z0 + z0^2/2)` so that every
problem parameter enters in a DPP-compliant way (cvxpy can update the
parameters without recompiling).

## 4. Gravity on the sphere: successive approximation

The lossless-convexification papers use constant gravity. Here the plant
(`descent/gravity.py`) is a spherical, rotating Moon in frame L, so
`a_ext(r, v)` depends on the state. At PDI the vehicle is about 51 km below
the site's tangent plane, and the centrifugal relief at 1690 m/s is about
the size of lunar gravity itself, so a constant-`g` model would be badly
wrong early in the braking phase.

The SOCP keeps linear dynamics by treating `a_ext` as a **known** sequence:
on each interval `k` it is held at

    a_ext,k = a_ext( (r_ref,k + r_ref,k+1)/2, (v_ref,k + v_ref,k+1)/2 )

evaluated on a reference trajectory. This is a simplification of my own
choosing (a successive-approximation scheme), not the method of [AP07].

- First solve: the reference is the straight line from the current state to
  the target; the problem is solved, the result becomes the new reference,
  and this repeats until the trajectory moves less than `gravity_tol_m`
  (1 m) or `gravity_iterations` (4) solves are done. In an exploratory run
  on the PDI problem with four fixed iterations, the trajectory moved 0.03 to
  0.5 m between the third and fourth solve for `t_go` from 500 to 600 s, and
  up to 5 m at `t_go` = 800 s (far from the optimum).
- Later updates: the reference is the previous plan, stretched over the new
  time-to-go. One solve per candidate; the closed loop absorbs the lag.

The ground constraint is handled the same way. The true constraint,
altitude `>= 0`, is the outside of a ball (non-convex). At each node it is
replaced by the half-space above the plane tangent to the sphere directly
below the reference node:

    n_k . r_k >= n_k . p_k,   n_k = local_up(r_ref,k),
    p_k = r_ref,k - altitude(r_ref,k) n_k                                     (C11)

Any point in that half-space is outside the ball, so (C11) is conservative.

Effect, measured on the nominal PDI plan (`test_pdi_plan_satisfies_constraints_after_rk4`):
re-simulating the planned `u_k` open loop with RK4 and the full gravity model
ends 2.8 m and 0.013 m/s from the target after 498 s. The closed loop
removes this drift by re-planning.

## 5. Discretisation (C7) and the full SOCP (C10)

Nodes `t_0 = 0 < t_1 < ... < t_N = t_go` (relative to the solve), intervals
`dt_k = t_{k+1} - t_k`. Controls `u_k`, `sigma_k` are constant on each
interval (zero-order hold, ZOH), matching how the simulator holds a command.
With `u_k` and `a_ext,k` constant, the double integrator is integrated
exactly:

    r_{k+1} = r_k + dt_k v_k + dt_k^2/2 (u_k + a_ext,k)
    v_{k+1} = v_k + dt_k (u_k + a_ext,k)
    z_{k+1} = z_k - alpha dt_k sigma_k                                         (C7)

The only modelling error of (C7) in the plant is therefore the frozen
`a_ext` (section 4) and the fact that the simulator holds thrust `T` rather
than `u = T/m` over a 2 s guidance period (the mass changes by at most about 0.4 %
in 2 s at full thrust: 14.8 kg/s against at least 6900 kg).

Node spacing: the first interval equals the guidance hold `hold_s` (2 s,
the scenario's guidance period), because the first command of each plan is
held exactly that long; the remaining `t_go - hold_s` is split into
`N - 1` equal intervals. This hold-aware first interval is my own choice
(not from the papers). It makes the plan's first interval match what is
flown. It was not shown to change the outcome: an earlier development
version with uniform intervals (and no terminal mode) touched down at
0.08 m/s vertical and 1.32 m/s horizontal on the nominal run, against 0.32
and 1.23 m/s now; the vertical difference comes mainly from the terminal
mode of section 6.

Full SOCP solved at each update (all inputs SI in the interface, scaled
internally, see below):

    minimise    sum_k dt_k sigma_k                                             (C10)
    subject to  r_0 = r(now), v_0 = v(now), z_0 = 0
                (C7) for k = 0..N-1
                |u_k| <= sigma_k                                               (C4)
                (C8), (C9) at z_k, for k = 0..N-1
                z0(t_k) <= z_k <= ln((m0 - alpha rho1 t_k)/m0),  z_N >= ln(m_dry/m0)   (C6)
                (C11) at every node
                glide slope (C12) at masked nodes, pointing (C13) if enabled
                r_N = r_target, v_N = v_target                                 (C14)

Minimising `sum dt_k sigma_k` is the same as maximising `z_N` (by (C7)),
i.e. minimising propellant `m0 (1 - e^{z_N})`.

**Glide slope (C12).** A cone with its apex at the target, opening upward,
with minimum elevation angle `gamma` (5°):

    tan(gamma) |(r_k - r_target)_{xy}| <= (r_k - r_target)_z                  (C12)

It is imposed only at nodes whose reference horizontal distance to the target
is within `glide_slope_range_m` (10 km), the region the shared metric
checks (`docs/ASSUMPTIONS.md` item 9). Far from the site the cone cannot hold
in frame L because the surface curves away below the tangent plane. The mask
is fixed from the reference before each solve, so the constraint stays
convex; a node whose reference lies just outside 10 km but whose solution
lies just inside is not constrained (this did not occur on the nominal run:
minimum margin inside 10 km was -0.002 m, at the touchdown point itself,
which sits at the cone's apex).

**Pointing (C13), optional.** Thrust within `theta` of a fixed axis `n_hat`
(default the site's local up):

    n_hat . u_k >= cos(theta) sigma_k                                          (C13)

Off by default (the scenario has no pointing limit); tested with 25°.

**Scaling.** Lengths in km (`LS = 1000 m`), time in units of 10 s
(`TS`), so velocity unit 100 m/s and acceleration unit 10 m/s^2. Positions
are O(500), velocities O(17), accelerations O(0.3).

**Solver.** cvxpy with Clarabel (interior point), tolerances
`tol_gap_abs = tol_gap_rel = tol_feas = 1e-8`, `max_iter = 200`
(`convex_problem.SOLVER_OPTS`). Any status other than `optimal`
(including `optimal_inaccurate`) is a failed solve.

## 6. Closed-loop law and tuning

At every guidance update (every 2 s, the same rate as the Apollo law):

1. If the time-to-go of the current plan is below `terminal_tgo_s`, use the
   terminal mode (step 5).
2. First update: **full search** over `t_go`. Solve at 16 geometrically
   spaced values in `[20, 1500] s` (each with the gravity iteration of
   section 4), keep the best, and refine it with golden-section search
   between its neighbours to a 1 s bracket. Infeasible `t_go` values count as
   +infinity fuel.
3. Later updates: **track**. Solve at the previous plan's remaining time
   `t_go` and at `t_go ± delta`, `delta = max(0.5 s, 0.01 t_go)`; keep the
   feasible plan with least fuel. This is one pattern-search step per update,
   so `t_go` follows the optimum without a full search each cycle.
4. If every track candidate fails, run the full search ("research"); if that
   also fails, keep flying the last feasible plan ("fallback"). If no plan
   was ever found ("no_plan"), use the terminal-mode command.
5. **Terminal mode** (`t_go < 1.25 hold_s` = 2.5 s): no new plan (it would
   have less than 0.5 s after its first held interval). Command
   `a = -a_ext + (v_des - v)/hold_s` with `v_des = -1 m/s` along local up:
   a deadbeat velocity loop to a 1 m/s descent with zero horizontal
   velocity. Needed because the minimum-fuel plan meets the ground with zero
   velocity, i.e. tangentially: in an early version without this mode the
   vehicle stopped 0.1 m above the ground when the plan ended, then followed
   a stale command upward until the propellant ran out. The 1 m/s rate is
   the same as the Apollo law's terminal descent (`docs/ASSUMPTIONS.md` A4).

The command is `T = m(now) u_0` of the current plan. The simulator limits it
to `[rho1, rho2]` as for every law.

Tuning parameters (`ConvexTuning`) and how they were chosen. None was tuned
on closed-loop outcomes (fuel, touchdown speed) except where stated:

| Parameter | Value | How chosen |
|---|---|---|
| `n_intervals` N | 60 | Solve time vs. resolution. On the PDI problem at its optimal `t_go`, median Clarabel solve time over 5 solves was 8 ms (N = 40), 14 ms (N = 60), 21 ms (N = 100); the planned fuel was 6674.4, 6673.1, 6672.1 kg. N = 60 gives about 8 s intervals over a 500 s plan. Not tuned on closed-loop outcomes. |
| `tgo_scan_s` | 20 to 1500 s | Covers any plausible descent; upper end is the scenario's `t_max_s`. |
| `tgo_scan_points` | 16 | Coarse scan; golden refinement does the rest. |
| `tgo_golden_tol_s` | 1 s | Chosen a priori; the closed-loop track step refines `t_go` afterwards. |
| `gravity_iterations`, `gravity_tol_m` | 4, 1 m | Converged in 3 solves on the nominal case. |
| `tgo_step_rel`, `tgo_step_min_s` | 0.01, 0.5 s | Small enough to stay near the optimum, large enough to track it. |
| `hold_s` | 2 s | Equal to the scenario guidance period. |
| `terminal_tgo_s` | 2.5 s | `1.25 hold_s`; smallest value that leaves a non-degenerate plan tail. |
| `terminal_descent_mps` | 1 m/s | Same as the Apollo law's terminal rate. Changed from "no terminal mode" after the failure described in step 5. |

## 7. Verification (tests/test_convex.py)

- **Relaxation is tight**: `max_k | |u_k| - sigma_k | <= 1e-5 max sigma`
  on a short approach problem (with and without a 25° pointing constraint)
  and on the full PDI plan (measured gap 7e-8 m/s^2 on the PDI plan).
- **Analytic structure**: for a 1-D vertical landing with free final time,
  the thrust is minimum then maximum with one switch (Pontryagin: the
  Hamiltonian is linear in thrust magnitude). Checked against the SOCP's own
  bounds (C8), (C9) to 0.1 %, at most two intervals off a bound at the switch.
- **Constraints after RK4 re-simulation**: the planned `u_k` is flown open
  loop with the RK4 integrator (`thrust = m(t) u_k`, which is what (C7)
  assumes). Checked: thrust bounds at each interval start (and the lower
  bound at the interval end up to the interval's mass ratio), mass, terminal
  position and velocity, altitude, glide slope, pointing. Short problem with
  uniform gravity: the discretisation is exact, tolerance 1 mm and 0.1 mm/s.
  PDI plan with spherical gravity: tolerance 10 m and 0.05 m/s (measured 2.8 m
  and 0.013 m/s; section 4).
- **Fuel is monotone in constraint tightness** at fixed `t_go` and gravity
  data: glide slope 8, 6, 4, 2°, off; pointing 25, 30, 45°, off; minimum
  throttle 0.3, 0.2, 0.1. Each constraint is active at its tightest setting
  (fuel differs by more than 1 kg), so the test is not vacuous. The thrust
  upper bound is not varied, because it also moves `z0(t)` and the
  approximated feasible sets are then not nested.
- **Failure handling**: a stubbed solver that starts failing makes the law
  fly the last plan and count the failures; a problem with too little
  propellant gives `no_plan`, counted, with a finite command.
- **Closed loop, nominal scenario**: lands, no thrust-bound violations, no
  fallback updates.

## 8. Nominal closed-loop result (for reference, not the Phase 3 comparison)

`python3 scripts/run_convex.py` on `lm_pdi_nominal` (deterministic, no
dispersions), one run on this machine (4 cores, Python 3.13, cvxpy 1.9.4,
Clarabel 0.11.1):

| Metric | Value |
|---|---|
| Propellant used | 6668.6 kg (first plan predicted 6673.1 kg) |
| Time of flight | 498.5 s |
| Touchdown vertical / horizontal speed | 0.32 / 1.23 m/s |
| Terminal position error | 0.02 m |
| Minimum glide-slope margin (within 10 km) | -0.002 m (at touchdown, the cone apex) |
| Thrust-bound violations | 0 |
| Time in the avoided throttle band 65-92.5 % | 12 s (the band is not enforced on this law) |
| Guidance updates / SOCP solves | 250 / 821 |
| Non-optimal solves | 227 (226 `infeasible`, 1 `infeasible_inaccurate`), all `t_go - delta` probes in track mode; 0 fallback updates |
| Guidance compute time per update | mean 0.064 s, max 1.5 s (the first update's full search, 78 solves) |
| Wall time for the run | about 18 s |

Observations to carry into Phase 3:

- The plan is close to the minimum-time descent: the `t_go - delta` probe
  was infeasible at almost every update, and after t = 120 s the commanded
  throttle is above 0.98 for 93 % of the time. Crossing 100 m altitude the
  vehicle moves at 68 m/s horizontal and 13 m/s down; crossing 30 m, at
  37 m/s and 7.4 m/s, still braking at full thrust.
  That is the minimum-fuel answer for these constraints, but it leaves no
  thrust margin and no hover or visibility phase, unlike the Apollo
  approach phase. A fair comparison of "margin" has to account for this.
- The 1.2 m/s horizontal touchdown speed comes from the last 2 s, where the
  terminal mode cannot remove the remaining horizontal velocity at full
  thrust in one hold.

## 9. Limitations

- Successive approximation of gravity and of the ground is a heuristic: no
  convergence guarantee is claimed; convergence is observed on the nominal
  case only.
- Losslessness is checked numerically, not proven, for this problem (the
  theorem in [ACB13] is for constant gravity; here the exogenous
  acceleration is a known time-varying sequence, and the glide-slope cone is
  a state constraint).
- The glide-slope mask comes from the reference, not the solution.
- The final time is tracked with one pattern-search step per update, so the
  closed-loop `t_go` is near-optimal, not exactly optimal.
- The forbidden throttle band is not enforced (a band constraint is
  non-convex); time inside it is reported by the shared metric.
- Runtime: about 18 s per nominal run on this machine, dominated by cvxpy
  overhead around ~10 ms solver calls. A 100-trial Monte Carlo would take
  about 30 min on one core.
