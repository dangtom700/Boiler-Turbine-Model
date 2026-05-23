# Continuous & Discrete Model Extraction

**Source:** Ławryńczuk, M. "Nonlinear predictive control of a boiler-turbine unit: A state-space approach
with successive on-line model linearisation and quadratic optimisation."
*ISA Transactions* 67 (2017) 476–495.

---

## Continuous Model

### State Variables, Inputs & Outputs

| Symbol   | Description                   | Units   |
|----------|-------------------------------|---------|
| x₁ = y₁ | Drum pressure                 | kg/cm²  |
| x₂ = y₂ | Electric power output         | MW      |
| x₃       | Fluid density                 | kg/cm³  |
| y₃       | Drum water level deviation    | m       |
| u₁       | Fuel flow valve position      | [0, 1]  |
| u₂       | Steam control valve position  | [0, 1]  |
| u₃       | Feedwater flow valve position | [0, 1]  |

### Continuous-Time State Equations (Eq. 1)

```
dx₁(t)/dt = −0.0018·u₂(t)·x₁⁹/⁸(t) + 0.9·u₁(t) − 0.15·u₃(t)

dx₂(t)/dt = (0.073·u₂(t) − 0.016)·x₁⁹/⁸(t) − 0.1·x₂(t)

dx₃(t)/dt = [141·u₃(t) − (1.1·u₂(t) − 0.19)·x₁(t)] / 85
```

### Continuous-Time Output Equations (Eq. 2)

```
y₁(t) = x₁(t)

y₂(t) = x₂(t)

y₃(t) = 0.05 · (0.13073·x₃(t) + 100·αcs(t) + qe(t)/9 − 67.975)
```

### Auxiliary Algebraic Equations (Eqs. 3a, 3b)

**Steam quality αcs:**
```
αcs(t) = [(1 − 0.001538·x₃(t))·(0.8·x₁(t) − 25.6)]
          ────────────────────────────────────────────
          [x₃(t)·(1.0394 − 0.0012304·x₁(t))]
```

**Evaporation rate qe (kg/s):**
```
qe(t) = (0.854·u₂(t) − 0.147)·x₁(t) + 45.59·u₁(t) − 2.514·u₃(t) − 2.096
```

**Note:** x₁ and x₂ are directly measured outputs; x₃ is unmeasured and must be
estimated via a state observer (Extended Kalman Filter used in the paper).

---

## Working Conditions / Constraints

### Output Constraint (Eq. 4)

```
−0.1 ≤ y₃(t) ≤ 0.1   [m]   (drum water level bounds)
```

### Input Magnitude Constraints (Eq. 5)

```
0 ≤ u₁(t) ≤ 1
0 ≤ u₂(t) ≤ 1
0 ≤ u₃(t) ≤ 1
```

### Input Rate Constraints (Eq. 6)

```
−0.007 ≤ u̇₁(t) ≤  0.007   [s⁻¹]
−2.000 ≤ u̇₂(t) ≤  0.020   [s⁻¹]
−0.050 ≤ u̇₃(t) ≤  0.050   [s⁻¹]
```

**Note:** Rate constraints are asymmetric for u₂ — the steam control valve has a much
faster closing rate (−2) than opening rate (0.02), reflecting actuator physical asymmetry.

### Operating Points (Table 1)

Three validated equilibrium points used for simulation:

| Variable      | Point A        | Point B        | Point C        |
|---------------|----------------|----------------|----------------|
| x₁ (kg/cm²)  | 75.6           | 97.2           | 140.0          |
| x₂ (MW)      | 15.3           | 50.5           | 128.0          |
| x₃ (kg/cm³)  | 5.0897×10⁻²   | 4.6951×10⁻²   | 3.2368×10⁻²   |
| u₁            | 0.11926        | 0.27049        | 0.59589        |
| u₂            | 0.38063        | 0.62082        | 0.89447        |
| u₃            | 0.12262        | 0.33979        | 0.78829        |
| y₃ (m)        | −0.098414      | −0.097038      | −0.097970      |

**Control objective:** Drive x₁ and x₂ to set-points x₁ˢᵖ, x₂ˢᵖ while keeping y₃
within ±0.1 m and respecting all input constraints simultaneously.

---

## Discrete Equivalent Model

Discretised via **Euler's forward method** with sampling time **Tₛ = 1 s**.

### Discrete-Time State Equations (Eq. 7)

```
x₁(k+1) = x₁(k) + Tₛ·[−0.0018·u₂(k)·x₁⁹/⁸(k) + 0.9·u₁(k) − 0.15·u₃(k)]

x₂(k+1) = x₂(k) + Tₛ·[(0.073·u₂(k) − 0.016)·x₁⁹/⁸(k) − 0.1·x₂(k)]

x₃(k+1) = x₃(k) + Tₛ·[141·u₃(k) − (1.1·u₂(k) − 0.19)·x₁(k)] / 85
```

### Discrete-Time Output Equations (Eq. 8)

```
y₁(k) = x₁(k)

y₂(k) = x₂(k)

y₃(k) = 0.05 · (0.13073·x₃(k) + 100·αcs(k) + qe(k)/9 − 67.975)
```

### Discrete Auxiliary Equations (Eqs. 9a, 9b)

**Steam quality:**
```
αcs(k) = [(1 − 0.001538·x₃(k))·(0.8·x₁(k) − 25.6)]
          ─────────────────────────────────────────────
          [x₃(k)·(1.0394 − 0.0012304·x₁(k))]
```

**Evaporation rate:**
```
qe(k) = (0.854·u₂(k) − 0.147)·x₁(k) + 45.59·u₁(k) − 2.514·u₃(k) − 2.096
```

### Compact Nonlinear State-Space Form (Eqs. 10a, 10b)

```
x(k+1) = f(x(k), u(k))     — state propagation

y(k)   = g(x(k), u(k))     — output mapping
```

where **f** : ℝ⁶ → ℝ³ and **g** : ℝ⁶ → ℝ³.

### Discrete-Time MPC Constraints

From the continuous constraints, with Tₛ = 1 s, the discrete MPC equivalents
over control horizon Nᵤ are:

**Output constraint (soft, over prediction horizon N):**
```
−0.1 ≤ ŷ₃(k+p|k) ≤ 0.1,    p = 1, …, N
```

**Input magnitude constraints:**
```
0 ≤ u₁(k+p|k) ≤ 1,    p = 0, …, Nᵤ−1
0 ≤ u₂(k+p|k) ≤ 1,    p = 0, …, Nᵤ−1
0 ≤ u₃(k+p|k) ≤ 1,    p = 0, …, Nᵤ−1
```

**Input rate constraints (discrete increments):**
```
−0.007 ≤ Δu₁(k+p|k) ≤  0.007,    p = 0, …, Nᵤ−1
−1.000 ≤ Δu₂(k+p|k) ≤  0.020,    p = 0, …, Nᵤ−1
−0.050 ≤ Δu₃(k+p|k) ≤  0.050,    p = 0, …, Nᵤ−1
```

**Note on u₂ rate bound:** The continuous bound −2 ≤ u̇₂ ≤ 0.02 scales to
−1 ≤ Δu₂ ≤ 0.02 per sample at Tₛ = 1 s, clamped by the magnitude constraint
0 ≤ u₂ ≤ 1.

---

## Modeling Approach

The boiler-turbine model originates from Bell & Åström (1987), derived from
first-principles conservation laws with parameters estimated from measurement
data at the Sydsvenska Kraft AB Plant in Malmö, Sweden (160 MW unit). The
continuous model is a 3rd-order nonlinear MIMO system coupling drum pressure,
electrical power, and fluid density through three valve actuator inputs. The
nonlinear terms include a fractional power state dependence (x₁⁹/⁸) and
multiplicative input-state coupling, making the system unsuitable for fixed-gain
linear control across wide operating ranges.

The discrete equivalent is obtained via Euler forward differencing at Tₛ = 1 s,
preserving the nonlinear structure exactly — no linearisation occurs at the
discretisation stage. This discrete nonlinear model serves dual roles: as the
simulated plant and as the basis for on-line successive linearisation within the
MPC-SL algorithm, where Taylor series expansion around the current operating
point yields time-varying A(k), B(k), C(k), D(k) matrices that reduce the
constrained optimisation at each sampling instant to a tractable quadratic
program. State estimation for the unmeasured x₃ is handled by an Extended
Kalman Filter operating on an augmented 6-state model that accounts for the
one-step output measurement delay inherent in the output equation structure.
