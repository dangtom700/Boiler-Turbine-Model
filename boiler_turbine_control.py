"""
boiler_turbine_sim.py
=====================
Discrete-time simulation of the Bell-Astrom boiler-turbine unit.

Source model:
  Lawrynczuk, M. "Nonlinear predictive control of a boiler-turbine unit:
  A state-space approach with successive on-line model linearisation and
  quadratic optimisation." ISA Transactions 67 (2017) 476-495.

Purpose:
  Generate a rich CSV dataset covering multiple operating scenarios and
  signal types required to design and benchmark:
    - Fuzzy Logic Controllers  (FLC)
    - Multivariable PID
    - H-infinity (Hinf)
    - PI + LQR

Output:  boiler_turbine_dataset.csv

Dependencies:  numpy  (pip install numpy)
"""

import csv
import numpy as np

np.random.seed(42)   # reproducible noise realisations


# =============================================================================
# SECTION 1 — PHYSICAL CONSTANTS & OPERATING POINTS
# =============================================================================
# Sampling time from the paper's Euler discretisation (seconds)
Ts = 1.0

# Three validated equilibrium points from Table 1 of the paper.
# Each entry: {x1 [kg/cm2], x2 [MW], x3 [kg/cm3], u1, u2, u3 (all valves 0-1)}
OPERATING_POINTS = {
    "A": {"x1": 75.6,  "x2": 15.3,  "x3": 50.897,
          "u1": 0.11926, "u2": 0.38063, "u3": 0.12262, "y3": 0.098414},
    "B": {"x1": 97.2,  "x2": 50.5,  "x3": 46.951,
          "u1": 0.27049, "u2": 0.62082, "u3": 0.33979, "y3": 0.097038},
    "C": {"x1": 140.0, "x2": 128.0, "x3": 32.368,
          "u1": 0.59589, "u2": 0.89447, "u3": 0.78829, "y3": 0.097970},
}

# Input magnitude bounds (Eq. 5)
U_MIN = np.array([0.0, 0.0, 0.0])
U_MAX = np.array([1.0, 1.0, 1.0])

# Input rate bounds per sample at Ts=1 s (derived from Eq. 6).
# u2 rate is asymmetric: closing is much faster than opening.
DU_MIN = np.array([-0.007, -1.000, -0.050])
DU_MAX = np.array([ 0.007,  0.020,  0.050])

# Output (water level) hard bounds (Eq. 4)
Y3_MIN, Y3_MAX = -0.1, 0.1

# Measurement noise standard deviations (used for realism in noisy runs)
# Values from simulation section of the paper: sd(y1)=sd(y2)=0.01, sd(y3)=0.001
NOISE_STD = np.array([0.01, 0.01, 0.001])


# =============================================================================
# SECTION 2 — NONLINEAR MODEL EQUATIONS (Eqs. 7, 8, 9a, 9b)
# =============================================================================

def alpha_cs(x1: float, x3: float) -> float:
    """
    Steam quality (dimensionless) — Eq. 9a.
    Captures the nonlinear coupling between drum pressure x1 and fluid
    density x3 that drives the water-level output y3.
    """
    numerator   = (1.0 - 0.001538 * x3) * (0.8 * x1 - 25.6)
    denominator = x3 * (1.0394 - 0.0012304 * x1)
    # Guard against division by zero at extreme states
    if abs(denominator) < 1e-12:
        return 0.0
    return numerator / denominator


def q_evap(x1: float, u1: float, u2: float, u3: float) -> float:
    """Evaporation rate [kg/s] — Eq. 9b."""
    return (0.854 * u2 - 0.147) * x1 + 45.59 * u1 - 2.514 * u3 - 2.096


def compute_outputs(x1, x2, x3, u1, u2, u3):
    """
    Discrete-time output equations — Eq. 8.
    Returns (y1, y2, y3, alpha_cs_val, q_evap_val).
    y1 and y2 are direct state measurements; y3 is the nonlinear water level.
    """
    acs = alpha_cs(x1, x3)
    qe  = q_evap(x1, u1, u2, u3)
    y1  = x1
    y2  = x2
    y3  = 0.05 * (0.13073 * x3 + 100.0 * acs + qe / 9.0 - 67.975)
    return y1, y2, y3, acs, qe


def step_model(x1, x2, x3, u1, u2, u3):
    """
    Euler-discretised state equations — Eq. 7  (Ts = 1 s).

    The x1^(9/8) term introduces the main nonlinearity: responses to
    positive and negative input steps are asymmetric, motivating the use
    of nonlinear or gain-scheduled controllers.

    Returns the next state (x1_next, x2_next, x3_next).
    """
    x1_98 = x1 ** (9.0 / 8.0)   # fractional power — key nonlinearity

    dx1 = -0.0018 * u2 * x1_98 + 0.9 * u1 - 0.15 * u3
    dx2 = (0.073 * u2 - 0.016) * x1_98 - 0.1 * x2
    dx3 = (141.0 * u3 - (1.1 * u2 - 0.19) * x1) / 85.0

    return x1 + Ts * dx1, x2 + Ts * dx2, x3 + Ts * dx3


# =============================================================================
# SECTION 3 — CONSTRAINT ENFORCEMENT
# =============================================================================

def apply_constraints(u_desired: np.ndarray, u_prev: np.ndarray) -> np.ndarray:
    """
    Clip a desired input vector to satisfy both magnitude (Eq. 5) and rate
    (Eq. 6) constraints.  Rate limits are enforced first, then magnitude.
    """
    du      = np.clip(u_desired - u_prev, DU_MIN, DU_MAX)
    u_clamp = np.clip(u_prev + du, U_MIN, U_MAX)
    return u_clamp


# =============================================================================
# SECTION 4 — ANALYTICAL JACOBIAN LINEARISATION (Eqs. 25-31)
# =============================================================================

def linearise_at(op: dict):
    """
    Compute the discrete-time state-space matrices (A, B, C, D) by
    analytically differentiating the nonlinear model at a given operating
    point.  Used by LQR and serves as the plant model for H-infinity design.

    Returns: A (3x3), B (3x3), C (3x3), D (3x3)
    """
    x1, x2, x3 = op["x1"], op["x2"], op["x3"]
    u1, u2, u3 = op["u1"], op["u2"], op["u3"]

    x1_18 = x1 ** (1.0 / 8.0)   # x1^(1/8) — appears in Jacobian of x1^(9/8)
    x1_98 = x1 ** (9.0 / 8.0)

    # ── State matrix A = I + Ts * df/dx evaluated at OP ─────────────
    # Partial derivatives of each state equation w.r.t. x1, x2, x3
    a11 = 1.0 + Ts * (-0.0018 * u2 * (9.0 / 8.0) * x1_18)  # df1/dx1
    a21 = Ts  *  (0.073 * u2 - 0.016) * (9.0 / 8.0) * x1_18  # df2/dx1
    a22 = 1.0 - Ts * 0.1                                       # df2/dx2
    a31 = Ts  * (-(1.1 * u2 - 0.19)) / 85.0                   # df3/dx1
    a33 = 1.0                                                  # df3/dx3 (identity term)

    A = np.array([[a11,  0.0,  0.0],
                  [a21,  a22,  0.0],
                  [a31,  0.0,  a33]])

    # ── Input matrix B = Ts * df/du evaluated at OP ──────────────────
    B = np.array([
        [ Ts * 0.9,   Ts * (-0.0018 * x1_98),      Ts * (-0.15)     ],
        [ 0.0,        Ts *  0.073 * x1_98,          0.0              ],
        [ 0.0,        Ts * (-1.1 * x1) / 85.0,      Ts * 141.0/85.0 ],
    ])

    # ── Output matrix C = dg/dx at OP ────────────────────────────────
    # y1 = x1, y2 = x2 give trivial rows; y3 requires chain rule through
    # alpha_cs(x1, x3) and q_evap(x1, u).
    denom_acs = x3 * (1.0394 - 0.0012304 * x1)
    numer_acs = (1.0 - 0.001538 * x3) * (0.8 * x1 - 25.6)

    # d(alpha_cs)/d(x1)
    d_acs_dx1 = ((1.0 - 0.001538 * x3) * 0.8 * denom_acs
                 - numer_acs * x3 * (-0.0012304)) / (denom_acs ** 2 + 1e-30)

    # d(alpha_cs)/d(x3)
    d_acs_dx3 = ((-0.001538) * (0.8 * x1 - 25.6) * denom_acs
                 - numer_acs * (1.0394 - 0.0012304 * x1)) / (denom_acs ** 2 + 1e-30)

    # d(q_evap)/d(x1) = 0.854*u2 - 0.147
    d_qe_dx1 = 0.854 * u2 - 0.147

    c31 = 0.05 * (100.0 * d_acs_dx1 + d_qe_dx1 / 9.0)   # dy3/dx1
    c33 = 0.05 * (0.13073 + 100.0 * d_acs_dx3)            # dy3/dx3

    C = np.array([[1.0,  0.0,  0.0],
                  [0.0,  1.0,  0.0],
                  [c31,  0.0,  c33]])

    # ── Feedthrough matrix D = dg/du at OP ───────────────────────────
    # Only y3 has direct feedthrough via q_evap(u1, u2, u3)
    # d(q_evap)/d(u1)=45.59, d(q_evap)/d(u2)=0.854*x1, d(q_evap)/d(u3)=-2.514
    d31 = 0.05 * 45.59 / 9.0
    d32 = 0.05 * (0.854 * x1) / 9.0
    d33 = 0.05 * (-2.514) / 9.0

    D = np.array([[0.0,  0.0,  0.0],
                  [0.0,  0.0,  0.0],
                  [d31,  d32,  d33]])

    return A, B, C, D


# =============================================================================
# SECTION 5 — LQR GAIN COMPUTATION (discrete-time Riccati)
# =============================================================================

def solve_dare(A, B, Q, R, max_iter=2000, tol=1e-10):
    """
    Solve the Discrete-time Algebraic Riccati Equation (DARE) by value
    iteration.  Returns the optimal feedback gain K such that the LQR
    control law is u = -K @ (x - x_target).

    Q : state-penalty matrix  (heavier weight = faster state regulation)
    R : control-effort penalty (heavier weight = smoother inputs)
    """
    P = Q.copy().astype(float)
    for _ in range(max_iter):
        BtP   = B.T @ P
        K     = np.linalg.solve(R + BtP @ B, BtP @ A)
        P_new = Q + A.T @ P @ (A - B @ K)
        if np.max(np.abs(P_new - P)) < tol:
            break
        P = P_new
    K_final = np.linalg.solve(R + B.T @ P @ B, B.T @ P @ A)
    return K_final


def compute_all_lqr_gains():
    """
    Pre-compute LQR gains at each of the three operating points.
    The Q/R tuning reflects the paper's MPC cost function weights:
      mu1=30 (pressure heavily penalised), mu2=1 (power), mu3=0 (density).
    """
    # State penalty: mirrors paper's MPC weighting (mu1=30, mu2=1, mu3~0)
    Q = np.diag([30.0, 1.0, 0.01])
    # Equal control effort penalty on all three valves
    R = np.eye(3)

    gains = {}
    for name, op in OPERATING_POINTS.items():
        A, B, _, _ = linearise_at(op)
        try:
            gains[name] = solve_dare(A, B, Q, R)
        except np.linalg.LinAlgError:
            gains[name] = np.zeros((3, 3))
            print(f"  [WARNING] DARE failed at operating point {name}; gain set to zero.")
    return gains


# =============================================================================
# SECTION 6 — SCENARIO DEFINITIONS
# =============================================================================

def build_scenarios():
    """
    Return a list of scenario dicts.  Each scenario drives the simulated plant
    through a specific trajectory, producing signal types needed by each
    target controller family.

    dist : dict {k_start: [delta_u1, delta_u2, delta_u3]}
           Persistent step disturbances added to the input from k_start onward.
           Models unmeasured load changes or valve faults.

    noise : bool — whether to add measurement noise to outputs.
    """
    return [
        # ── Nominal set-point changes (used by all controller types) ──
        {"name": "B_to_C_nominal", "from": "B", "to": "C",
         "steps": 300, "dist": {}, "noise": False},

        {"name": "A_to_C_nominal", "from": "A", "to": "C",
         "steps": 300, "dist": {}, "noise": False},

        {"name": "A_to_B_nominal", "from": "A", "to": "B",
         "steps": 300, "dist": {}, "noise": False},

        {"name": "C_to_B_nominal", "from": "C", "to": "B",
         "steps": 300, "dist": {}, "noise": False},

        {"name": "C_to_A_nominal", "from": "C", "to": "A",
         "steps": 300, "dist": {}, "noise": False},

        # ── Disturbance rejection (tests integral action & robustness) ─
        {"name": "B_to_C_dist_fuel",  "from": "B", "to": "C",
         "steps": 400, "dist": {150: [0.05, 0.0, 0.0]}, "noise": False},

        {"name": "B_to_C_dist_steam", "from": "B", "to": "C",
         "steps": 400, "dist": {150: [0.0, 0.03, 0.0]}, "noise": False},

        {"name": "A_to_C_dual_dist",  "from": "A", "to": "C",
         "steps": 450, "dist": {200: [0.0, 0.0,  0.04],
                                 320: [-0.03, 0.0, 0.0]}, "noise": False},

        # ── Noisy measurements (tests H-infinity & EKF-based designs) ─
        {"name": "B_to_C_noisy", "from": "B", "to": "C",
         "steps": 300, "dist": {}, "noise": True},

        {"name": "A_to_C_noisy", "from": "A", "to": "C",
         "steps": 300, "dist": {}, "noise": True},

        {"name": "A_to_C_dist_noisy", "from": "A", "to": "C",
         "steps": 400, "dist": {200: [0.03, 0.0, 0.0]}, "noise": True},

        # ── Steady-state holds (fuzzy rule extraction / membership tuning) ─
        {"name": "hold_A", "from": "A", "to": "A",
         "steps": 120, "dist": {}, "noise": False},

        {"name": "hold_B", "from": "B", "to": "B",
         "steps": 120, "dist": {}, "noise": False},

        {"name": "hold_C", "from": "C", "to": "C",
         "steps": 120, "dist": {}, "noise": False},

        # ── Open-loop input perturbations at OP B (model validation) ──
        {"name": "perturb_B_u1_pos", "from": "B", "to": "B",
         "steps": 200, "dist": {10: [ 0.10, 0.0, 0.0]}, "noise": False},

        {"name": "perturb_B_u1_neg", "from": "B", "to": "B",
         "steps": 200, "dist": {10: [-0.10, 0.0, 0.0]}, "noise": False},

        {"name": "perturb_B_u2_pos", "from": "B", "to": "B",
         "steps": 200, "dist": {10: [0.0,  0.20, 0.0]}, "noise": False},

        {"name": "perturb_B_u2_neg", "from": "B", "to": "B",
         "steps": 200, "dist": {10: [0.0, -0.20, 0.0]}, "noise": False},

        {"name": "perturb_B_u3_pos", "from": "B", "to": "B",
         "steps": 200, "dist": {10: [0.0, 0.0,  0.30]}, "noise": False},

        {"name": "perturb_B_u3_neg", "from": "B", "to": "B",
         "steps": 200, "dist": {10: [0.0, 0.0, -0.30]}, "noise": False},
    ]


# =============================================================================
# SECTION 7 — OPEN-LOOP SIMULATION WITH RAMP-TO-SETPOINT INPUTS
# =============================================================================

def simulate(scenario: dict, lqr_gains: dict) -> list:
    """
    Simulate one scenario and return a list of row-dicts (one per time step).

    Input strategy: a simple exponential ramp toward the target operating
    point inputs (5 % of remaining gap per step), constrained by the rate
    and magnitude bounds.  This is intentionally NOT a closed-loop controller
    — it drives the plant across the operating range so that dataset rows
    capture the rich nonlinear transient dynamics that each controller must
    handle.  Disturbances are layered on top.

    Every row carries all signal groups needed for controller design:
      - States, inputs, outputs, auxiliary variables
      - Set-points and tracking errors         → PID / fuzzy inputs
      - Integral & derivative errors           → PID / PI+LQR
      - State deviations + LQR correction      → LQR / PI+LQR
      - Linearised output at OP                → H-infinity analysis
      - Noisy measurements                     → H-infinity / observer design
      - Constraint flags and performance norms → all strategies
    """
    op_from = OPERATING_POINTS[scenario["from"]]
    op_to   = OPERATING_POINTS[scenario["to"]]
    n_steps = scenario["steps"]
    dist_schedule = scenario["dist"]   # {k: [du1, du2, du3]}
    add_noise = scenario["noise"]

    K_lqr = lqr_gains.get(scenario["to"], np.zeros((3, 3)))
    A_lin, B_lin, C_lin, D_lin = linearise_at(op_to)

    # Initial state and inputs
    x1, x2, x3 = op_from["x1"], op_from["x2"], op_from["x3"]
    u1, u2, u3 = op_from["u1"], op_from["u2"], op_from["u3"]

    # Set-points are fixed for the duration of each scenario
    x1_sp, x2_sp = op_to["x1"], op_to["x2"]

    # Target OP state and input vectors (for LQR deviation signals)
    x_target = np.array([op_to["x1"], op_to["x2"], op_to["x3"]])
    u_target = np.array([op_to["u1"], op_to["u2"], op_to["u3"]])

    # Running accumulators for integral error and persistent disturbance
    ie1, ie2 = 0.0, 0.0
    e1_prev, e2_prev = x1_sp - x1, x2_sp - x2
    d_cumulative = np.zeros(3)   # accumulated input disturbance offset

    rows = []

    for k in range(n_steps):
        t = k * Ts

        # ── Accumulate disturbance from this step onward ───────────────
        if k in dist_schedule:
            d_cumulative += np.array(dist_schedule[k], dtype=float)

        # ── Current tracking errors ────────────────────────────────────
        e1 = x1_sp - x1
        e2 = x2_sp - x2

        # ── Error rates (backward difference, zero-initialised) ────────
        de1 = (e1 - e1_prev) / Ts
        de2 = (e2 - e2_prev) / Ts

        # ── Cumulative (integral) errors ───────────────────────────────
        ie1 += e1 * Ts
        ie2 += e2 * Ts

        # ── True (noise-free) outputs ──────────────────────────────────
        y1, y2, y3, acs, qe = compute_outputs(x1, x2, x3, u1, u2, u3)

        # ── Noisy output measurements (for H-inf / observer datasets) ──
        if add_noise:
            noise = np.random.randn(3) * NOISE_STD
        else:
            noise = np.zeros(3)
        y1_meas = y1 + noise[0]
        y2_meas = y2 + noise[1]
        y3_meas = y3 + noise[2]

        # ── LQR: state deviation from target OP & correction signal ───
        # The LQR correction tells a PI+LQR designer what feedforward
        # term the regulator would apply based on linearised dynamics.
        dx_from_target = np.array([x1, x2, x3]) - x_target
        lqr_correction = -K_lqr @ dx_from_target   # u_lqr = -K*(x - x*)

        # ── H-infinity: linearised output at target OP ─────────────────
        # y_lin = C*x + D*u evaluated around op_to (used to compute the
        # "model mismatch" = y_true - y_lin, a key signal for Hinf design)
        x_vec  = np.array([x1, x2, x3])
        u_vec  = np.array([u1, u2, u3])
        x_ref  = np.array([op_to["x1"], op_to["x2"], op_to["x3"]])
        u_ref  = np.array([op_to["u1"], op_to["u2"], op_to["u3"]])
        y_lin  = C_lin @ (x_vec - x_ref) + D_lin @ (u_vec - u_ref)
        # True outputs relative to target OP steady-state
        y_ref  = np.array([op_to["x1"], op_to["x2"],
                            compute_outputs(*x_ref, *u_ref)[2]])
        y_true_rel = np.array([y1, y2, y3]) - y_ref
        model_mismatch = y_true_rel - y_lin   # nonlinear residual (w-signal)

        # ── Open-loop input ramp toward target (5 % gap per step) ─────
        u_current = np.array([u1, u2, u3])
        u_desired = u_current + 0.05 * (u_target - u_current) + d_cumulative
        u_applied = apply_constraints(u_desired, u_current)
        du = u_applied - u_current

        # ── Constraint violation flags ─────────────────────────────────
        y3_violated = int(y3 < Y3_MIN or y3 > Y3_MAX)
        u_saturated = int(np.any(u_applied <= U_MIN + 1e-9) or
                          np.any(u_applied >= U_MAX - 1e-9))
        rate_saturated = int(np.any(du <= DU_MIN + 1e-9) or
                             np.any(du >= DU_MAX - 1e-9))

        # ── Assemble row ───────────────────────────────────────────────
        rows.append({
            # ── Identifiers ───────────────────────────────────────────
            "scenario":              scenario["name"],
            "from_op":               scenario["from"],
            "to_op":                 scenario["to"],
            "noisy":                 int(add_noise),
            "k":                     k,
            "time_s":                round(t, 1),

            # ── True states ───────────────────────────────────────────
            "x1_drum_pressure_kg_cm2":  round(x1, 6),
            "x2_power_output_MW":       round(x2, 6),
            "x3_fluid_density_kg_cm3":  round(x3, 8),

            # ── Applied inputs ────────────────────────────────────────
            "u1_fuel_valve":            round(u1, 6),
            "u2_steam_valve":           round(u2, 6),
            "u3_feedwater_valve":       round(u3, 6),

            # ── True outputs ──────────────────────────────────────────
            "y1_drum_pressure_kg_cm2":  round(y1, 6),
            "y2_power_output_MW":       round(y2, 6),
            "y3_water_level_m":         round(y3, 8),

            # ── Noisy measurements (H-inf / observer design) ──────────
            "y1_meas":                  round(y1_meas, 6),
            "y2_meas":                  round(y2_meas, 6),
            "y3_meas":                  round(y3_meas, 8),

            # ── Auxiliary algebraic variables ─────────────────────────
            "alpha_cs_steam_quality":   round(acs, 8),
            "q_evap_kg_s":              round(qe, 6),

            # ── Set-points ────────────────────────────────────────────
            "x1_sp":                    round(x1_sp, 6),
            "x2_sp":                    round(x2_sp, 6),

            # ── Tracking errors (PID / fuzzy inputs) ─────────────────
            "e1_pressure_error":        round(e1, 6),
            "e2_power_error":           round(e2, 6),

            # ── Error derivatives (D-term / fuzzy rate input) ─────────
            "de1_pressure_error_rate":  round(de1, 6),
            "de2_power_error_rate":     round(de2, 6),

            # ── Integral errors (I-term / PI+LQR integral channel) ────
            "ie1_pressure_integral":    round(ie1, 6),
            "ie2_power_integral":       round(ie2, 6),

            # ── Control increments (rate-based controller inputs) ──────
            "du1":                      round(float(du[0]), 6),
            "du2":                      round(float(du[1]), 6),
            "du3":                      round(float(du[2]), 6),

            # ── Injected input disturbances ───────────────────────────
            "d_u1_cumulative":          round(float(d_cumulative[0]), 6),
            "d_u2_cumulative":          round(float(d_cumulative[1]), 6),
            "d_u3_cumulative":          round(float(d_cumulative[2]), 6),

            # ── LQR features (PI+LQR / state-feedback design) ─────────
            "dx1_from_target":          round(float(dx_from_target[0]), 6),
            "dx2_from_target":          round(float(dx_from_target[1]), 6),
            "dx3_from_target":          round(float(dx_from_target[2]), 8),
            "lqr_u1_correction":        round(float(lqr_correction[0]), 6),
            "lqr_u2_correction":        round(float(lqr_correction[1]), 6),
            "lqr_u3_correction":        round(float(lqr_correction[2]), 6),

            # ── H-infinity features (uncertainty / mismatch signals) ───
            "y_lin_x1_delta":           round(float(y_lin[0]), 8),
            "y_lin_x2_delta":           round(float(y_lin[1]), 8),
            "y_lin_y3_delta":           round(float(y_lin[2]), 8),
            "mismatch_x1":              round(float(model_mismatch[0]), 8),
            "mismatch_x2":              round(float(model_mismatch[1]), 8),
            "mismatch_y3":              round(float(model_mismatch[2]), 8),
            # 2-norm of mismatch — proxy for plant uncertainty magnitude
            "mismatch_norm":            round(float(np.linalg.norm(model_mismatch)), 8),

            # ── Constraint flags ──────────────────────────────────────
            "y3_constraint_violated":   y3_violated,
            "input_saturated":          u_saturated,
            "rate_saturated":           rate_saturated,

            # ── Scalar performance indices (for dataset filtering) ─────
            "abs_e1":                   round(abs(e1), 6),
            "abs_e2":                   round(abs(e2), 6),
            "abs_y3":                   round(abs(y3), 8),
            # ISE contributions (Eq. 46 analogue, accumulated per row)
            "sse_x_contrib":            round(e1**2 + e2**2, 6),
        })

        # ── Advance plant state ────────────────────────────────────────
        x1, x2, x3 = step_model(x1, x2, x3, u1, u2, u3)
        u1, u2, u3 = float(u_applied[0]), float(u_applied[1]), float(u_applied[2])
        e1_prev, e2_prev = e1, e2

    return rows


# =============================================================================
# SECTION 8 — MAIN ENTRY POINT
# =============================================================================

def main():
    output_file = "boiler_turbine_dataset.csv"

    # ── Step 1: LQR gains ────────────────────────────────────────────────────
    print("Computing LQR gains at each operating point...")
    lqr_gains = compute_all_lqr_gains()
    for name, K in lqr_gains.items():
        print(f"  OP {name}:  K =\n{np.round(K, 5)}\n")

    # ── Step 2: Run all scenarios ─────────────────────────────────────────────
    scenarios = build_scenarios()
    all_rows  = []

    print(f"Running {len(scenarios)} scenarios...")
    print(f"{'Scenario':<30}  {'Rows':>5}  {'y3_violations':>13}")
    print("-" * 55)

    for sc in scenarios:
        rows = simulate(sc, lqr_gains)
        all_rows.extend(rows)
        n_viol = sum(r["y3_constraint_violated"] for r in rows)
        print(f"  {sc['name']:<30}  {len(rows):>5}  {n_viol:>13}")

    # ── Step 3: Write CSV ─────────────────────────────────────────────────────
    fieldnames = list(all_rows[0].keys())
    with open(output_file, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(all_rows)

    # ── Step 4: Summary ───────────────────────────────────────────────────────
    print(f"\n{'='*55}")
    print(f"Dataset written  :  {output_file}")
    print(f"Total rows       :  {len(all_rows)}")
    print(f"Columns          :  {len(fieldnames)}")
    print(f"Scenarios        :  {len(scenarios)}")
    print(f"\nColumn groups in CSV:")
    groups = {
        "Identifiers   ": ["scenario", "from_op", "to_op", "noisy", "k", "time_s"],
        "States        ": ["x1_*", "x2_*", "x3_*"],
        "Inputs        ": ["u1_*", "u2_*", "u3_*"],
        "True outputs  ": ["y1_*", "y2_*", "y3_water_level_m"],
        "Noisy meas.   ": ["y1_meas", "y2_meas", "y3_meas"],
        "Auxiliary     ": ["alpha_cs_*", "q_evap_*"],
        "Set-points    ": ["x1_sp", "x2_sp"],
        "PID/Fuzzy     ": ["e1_*", "e2_*", "de1_*", "de2_*", "ie1_*", "ie2_*"],
        "Rate signals  ": ["du1", "du2", "du3"],
        "Disturbances  ": ["d_u1_*", "d_u2_*", "d_u3_*"],
        "LQR signals   ": ["dx1..3_from_target", "lqr_u1..3_correction"],
        "H-inf signals ": ["y_lin_*", "mismatch_*"],
        "Flags         ": ["y3_constraint_violated", "input_saturated", "rate_saturated"],
        "Metrics       ": ["abs_e1", "abs_e2", "abs_y3", "sse_x_contrib"],
    }
    for label, cols in groups.items():
        print(f"  {label}:  {', '.join(cols)}")


if __name__ == "__main__":
    main()
