# Control Algorithms: Equations, System Types, and Working Principles

This document provides an overview of selected control algorithms, including their mathematical formulations in both continuous-time and discrete-time domains, applicability to system types (SISO, SIMO, MISO, MIMO), and a brief explanation of the working principle behind each approach.

---

## 1. PID Controller (Simple)

### Applicable System Types
- SISO, SIMO, MISO (with independent loops or decoupling), MIMO (via multiple decoupled loops)
- The basic structure is inherently SISO but easily extended.

### Working Principle
The PID controller computes a control signal based on the error $ e(t) = r(t) - y(t) $, combining proportional, integral, and derivative actions. The proportional term reacts to the current error, the integral term eliminates steady-state offsets by accumulating past errors, and the derivative term anticipates future error trends, improving damping and transient response.

### Continuous-Time Equation

$$
u(t) = K_p \, e(t) + K_i \int_0^t e(\tau)\,d\tau + K_d \frac{de(t)}{dt}
$$

where $ K_p, K_i, K_d $ are the proportional, integral, and derivative gains.

### Discrete-Time Equation (e.g., backward Euler)

Let $ T_s $ be the sampling time. The discrete PID with filtered derivative is often implemented as:

$$
u[k] = K_p \, e[k] + K_i T_s \sum_{j=0}^{k} e[j] + \frac{K_d}{T_s} \left( e[k] - e[k-1] \right)
$$

Incremental form (velocity algorithm):

$$
\Delta u[k] = u[k] - u[k-1] = K_p (e[k]-e[k-1]) + K_i T_s \, e[k] + \frac{K_d}{T_s} (e[k] - 2e[k-1] + e[k-2])
$$

---

## 2. PID with Nonlinear Fuzzy Corrector

### Applicable System Types
- SISO (typically), but can be applied to each error channel in MIMO systems.
- The fuzzy corrector adapts PID gains based on error and error derivative; thus it is a nonlinear SISO scheme.

### Working Principle
A fuzzy inference system maps the error $ e $ and its derivative $ \dot{e} $ to adjustments of the PID gains $ K_p, K_i, K_d $. The rule base captures heuristic knowledge, e.g., “if error is large and error derivative is small, increase $ K_p $”. This yields a nonlinear PID where gains vary with operating conditions, providing improved performance over a fixed-gain PID for nonlinear or time-varying plants.

### Continuous-Time Equation

$$
u(t) = K_p(\mathbf{e}) \, e(t) + K_i(\mathbf{e}) \int_0^t e(\tau)\,d\tau + K_d(\mathbf{e}) \frac{de(t)}{dt}
$$

where $ \mathbf{e} = (e, \dot{e}) $ and the gains are outputs of a fuzzy logic system:

$$
K_p(\mathbf{e}) = f_{P}(\mathbf{e}), \quad K_i(\mathbf{e}) = f_{I}(\mathbf{e}), \quad K_d(\mathbf{e}) = f_{D}(\mathbf{e})
$$

with $ f_* $ being nonlinear mappings defined by fuzzy rules, membership functions, and defuzzification.

### Discrete-Time Equation

$$
u[k] = K_p(\mathbf{e}[k]) \, e[k] + K_i(\mathbf{e}[k]) \, T_s \sum_{j=0}^{k} e[j] + \frac{K_d(\mathbf{e}[k])}{T_s} \big( e[k] - e[k-1] \big)
$$

Here $ \mathbf{e}[k] $ may include $ e[k] $ and its discrete approximation of derivative $ (e[k]-e[k-1])/T_s $. The fuzzy mapping is evaluated at each sampling instant.

---

## 3. PID with Gain-Scheduling

### Applicable System Types
- SISO, MISO, SIMO, MIMO (by scheduling multiple PID loops based on a common scheduling variable).
- Commonly used for nonlinear plants that can be linearized at various operating points.

### Working Principle
A set of PID controllers (or gain vectors) is designed for several linearized operating conditions. A scheduling variable $ \theta(t) $ (e.g., measured output, reference, or external parameter) determines which gains are active. Interpolation between the precomputed gains yields a smoothly varying controller. This extends PID control to a wide operating range while preserving linear design simplicity.

### Continuous-Time Equation

$$
u(t) = K_p(\theta(t)) \, e(t) + K_i(\theta(t)) \int_0^t e(\tau)\,d\tau + K_d(\theta(t)) \frac{de(t)}{dt}
$$

where the gains are functions of the scheduling variable $ \theta(t) $, typically implemented via lookup tables with interpolation.

### Discrete-Time Equation

$$
u[k] = K_p(\theta[k]) \, e[k] + K_i(\theta[k]) \, T_s \sum_{j=0}^{k} e[j] + \frac{K_d(\theta[k])}{T_s} \big( e[k] - e[k-1] \big)
$$

The scheduling variable $ \theta[k] $ is measured or estimated at each sample.

---

## 4. PID Hybrid LQR (Linear Quadratic with Integral Action, LQI)

### Applicable System Types
- MIMO (natively) as well as SISO/MISO/SIMO.
- This structure yields state-feedback plus integral control, often equivalent to a multivariable PI/PID when states are suitably chosen.

### Working Principle
The “PID hybrid LQR” is typically realized as a Linear Quadratic Integral (LQI) controller. The plant model is augmented with integrators on the tracking error to eliminate steady-state errors. An infinite-horizon LQR problem is solved for the augmented system, yielding optimal state and integral gains. The resulting control law has a structure similar to a PID controller: proportional and derivative actions come from state feedback, integral action from the added integrators. For a SISO plant with output $ y = Cx $, the LQI can be interpreted as a PI controller when only one integrator is added, or a PID when additional dynamics are included.

### Continuous-Time Formulation

Augmented state: $ \mathbf{x}_a = [\mathbf{x}^\top, \mathbf{x}_i^\top]^\top $, with $ \dot{\mathbf{x}}_i = r - y = r - C\mathbf{x} $.

Plant: $ \dot{\mathbf{x}} = A\mathbf{x} + B\mathbf{u} $, $ y = C\mathbf{x} $.

Augmented system:

$$
\dot{\mathbf{x}}_a = \begin{bmatrix} A & 0 \\ -C & 0 \end{bmatrix} \mathbf{x}_a + \begin{bmatrix} B \\ 0 \end{bmatrix} \mathbf{u} + \begin{bmatrix} 0 \\ I \end{bmatrix} r
$$

Cost function:

$$
J = \int_0^\infty \left( \mathbf{x}_a^\top Q \mathbf{x}_a + \mathbf{u}^\top R \mathbf{u} \right) dt
$$

Optimal control (infinite horizon):

$$
\mathbf{u} = -K \mathbf{x}_a = -[K_x \;\; K_i] \begin{bmatrix} \mathbf{x} \\ \mathbf{x}_i \end{bmatrix}
$$

where $ K = R^{-1} B_a^\top P $ and $ P $ solves the algebraic Riccati equation:

$$
A_a^\top P + P A_a - P B_a R^{-1} B_a^\top P + Q = 0
$$

Here $ A_a, B_a $ are the augmented system matrices.

### Discrete-Time Formulation

Augmented state $ \mathbf{x}_a[k] = [\mathbf{x}[k]^\top, \mathbf{x}_i[k]^\top]^\top $. The integral state is updated as:

$$
\mathbf{x}_i[k+1] = \mathbf{x}_i[k] + T_s (r[k] - y[k])
$$

Discrete-time augmented system:

$$
\mathbf{x}_a[k+1] = \begin{bmatrix} A_d & 0 \\ -T_s C_d & I \end{bmatrix} \mathbf{x}_a[k] + \begin{bmatrix} B_d \\ 0 \end{bmatrix} \mathbf{u}[k] + \begin{bmatrix} 0 \\ T_s I \end{bmatrix} r[k]
$$

with $ A_d, B_d, C_d $ from discretisation of the plant.

Cost:

$$
J = \sum_{k=0}^\infty \left( \mathbf{x}_a[k]^\top Q \mathbf{x}_a[k] + \mathbf{u}[k]^\top R \mathbf{u}[k] \right)
$$

The optimal state-feedback gain $ K $ is obtained from the discrete algebraic Riccati equation:

$$
P = A_{a}^\top P A_{a} - A_{a}^\top P B_{a} (R + B_{a}^\top P B_{a})^{-1} B_{a}^\top P A_{a} + Q
$$

$$
\mathbf{u}[k] = -K \mathbf{x}_a[k] = -[K_x \;\; K_i] \begin{bmatrix} \mathbf{x}[k] \\ \mathbf{x}_i[k] \end{bmatrix}
$$

For a SISO system with state $ \mathbf{x} = [y, \dot{y}]^\top $, this structure is a PID-like controller.

---

## 5. LQR (Infinite Horizon)

### Applicable System Types
- MIMO (standard), also works for SISO/MISO/SIMO as special cases.
- Requires full state availability (or an observer).

### Working Principle
The Linear Quadratic Regulator minimizes a quadratic cost function over an infinite horizon, trading off state deviations and control effort. The solution yields a constant state-feedback gain matrix computed from the algebraic Riccati equation. It guarantees stability and robustness margins for linear time-invariant systems.

### Continuous-Time Equation

System: $ \dot{\mathbf{x}} = A\mathbf{x} + B\mathbf{u} $

Cost:

$$
J = \int_0^\infty \left( \mathbf{x}^\top Q \mathbf{x} + \mathbf{u}^\top R \mathbf{u} \right) dt, \quad Q \succeq 0, \; R \succ 0
$$

Optimal control:

$$
\mathbf{u} = -K \mathbf{x}, \quad K = R^{-1} B^\top P
$$

where $ P $ satisfies the continuous algebraic Riccati equation (CARE):

$$
A^\top P + P A - P B R^{-1} B^\top P + Q = 0
$$

### Discrete-Time Equation

System: $ \mathbf{x}[k+1] = A_d \mathbf{x}[k] + B_d \mathbf{u}[k] $

Cost:

$$
J = \sum_{k=0}^\infty \left( \mathbf{x}[k]^\top Q \mathbf{x}[k] + \mathbf{u}[k]^\top R \mathbf{u}[k] \right)
$$

Optimal control:

$$
\mathbf{u}[k] = -K \mathbf{x}[k], \quad K = (R + B_d^\top P B_d)^{-1} B_d^\top P A_d
$$

where $ P $ solves the discrete algebraic Riccati equation (DARE):

$$
P = A_d^\top P A_d - A_d^\top P B_d (R + B_d^\top P B_d)^{-1} B_d^\top P A_d + Q
$$

---

## 6. H∞ (H-Infinity) Control

### Applicable System Types
- MIMO (most natural), but can be applied to SISO/SIMO/MISO.
- Formulated in the robust control framework for disturbances and model uncertainties.

### Working Principle
H∞ control synthesises a controller that minimises the $ H_\infty $-norm of the closed-loop transfer function from exogenous inputs (disturbances, noise, references) to regulated outputs (errors, weighted states). The design involves shaping frequency-domain performance and robustness criteria by selecting weighting functions. The resulting controller ensures that the closed-loop system’s worst-case energy gain is below a prescribed level $ \gamma $. The solution involves solving two Riccati equations (DGKF approach) or using linear matrix inequalities (LMIs).

### Continuous-Time Equation (Central Controller)

Given a generalised plant:

$$
\begin{bmatrix} \dot{\mathbf{x}} \\ \mathbf{z} \\ \mathbf{y} \end{bmatrix} = 
\begin{bmatrix} A & B_1 & B_2 \\ C_1 & D_{11} & D_{12} \\ C_2 & D_{21} & 0 \end{bmatrix}
\begin{bmatrix} \mathbf{x} \\ \mathbf{w} \\ \mathbf{u} \end{bmatrix}
$$

The output-feedback $ H_\infty $ controller (central solution) has the observer-based form:

$$
\dot{\hat{\mathbf{x}}} = A \hat{\mathbf{x}} + B_2 \mathbf{u} + Z_\infty L (\mathbf{y} - C_2 \hat{\mathbf{x}})
$$
$$
\mathbf{u} = K_\infty \hat{\mathbf{x}}
$$

The gains $ K_\infty $ and $ L $ are computed from two algebraic Riccati equations associated with the $ H_\infty $ subproblems, and $ Z_\infty $ is a coupling matrix. The controller order equals the plant order.

### Discrete-Time Formulation

The discrete $ H_\infty $ problem solves for a controller $ K(z) $ such that the $ H_\infty $-norm of the closed-loop transfer function $ T_{zw}(z) $ is minimised. The solution can be obtained via Riccati equations analogous to the continuous case but using the discrete-time algebraic Riccati equations (DARE) with appropriate modifications (e.g., Schur methods, LMI approaches). The resulting discrete controller is typically expressed in state-space form:

$$
\hat{\mathbf{x}}[k+1] = A_K \hat{\mathbf{x}}[k] + B_K \mathbf{y}[k]
$$
$$
\mathbf{u}[k] = C_K \hat{\mathbf{x}}[k] + D_K \mathbf{y}[k]
$$

where the matrices are computed from the solution of the discrete $ H_\infty $ problem.

---

## 7. Model Predictive Control (MPC)

### Applicable System Types
- MIMO (natively), also works for SISO/SIMO/MISO.
- Handles constraints on inputs, states, and outputs naturally.

### Working Principle
MPC solves a finite-horizon optimal control problem at each sampling instant, using a dynamic model of the plant to predict future behaviour. Only the first computed control move is applied, and the optimisation is repeated at the next step (receding horizon). Constraints can be directly incorporated, making MPC highly effective for multivariable constrained systems. Stability can be ensured via terminal cost and constraints.

### Continuous-Time Equation (Conceptual)

Though industrial MPC is almost always implemented in discrete time, a continuous-time MPC minimises:

$$
J = \int_{t}^{t+T_p} \left( \|\mathbf{y}(\tau) - \mathbf{r}(\tau)\|_Q^2 + \|\mathbf{u}(\tau)\|_R^2 \right) d\tau + \|\mathbf{x}(t+T_p)\|_{P_f}^2
$$

subject to system dynamics $ \dot{\mathbf{x}} = f(\mathbf{x}, \mathbf{u}) $ and constraints. The solution $ \mathbf{u}^*(\tau) $ yields the control law $ \mathbf{u}(t) = \mathbf{u}^*(t) $.

### Discrete-Time Formulation (Standard)

Plant model: $ \mathbf{x}[k+1] = A_d \mathbf{x}[k] + B_d \mathbf{u}[k] $, $ \mathbf{y}[k] = C_d \mathbf{x}[k] $.

At time step $ k $, solve the finite-horizon optimisation:

$$
\min_{\mathbf{u}[k], \dots, \mathbf{u}[k+N_c-1]} \sum_{i=0}^{N_p-1} \left( \|\mathbf{y}[k+i+1|k] - \mathbf{r}[k+i+1]\|_Q^2 + \|\mathbf{u}[k+i|k]\|_R^2 \right) + \text{terminal cost}
$$

subject to:

- Prediction model: $ \mathbf{x}[k+i+1|k] = A_d \mathbf{x}[k+i|k] + B_d \mathbf{u}[k+i|k] $
- Constraints: $ \mathbf{u}_{\min} \le \mathbf{u}[k+i|k] \le \mathbf{u}_{\max} $, $ \mathbf{y}_{\min} \le \mathbf{y}[k+i|k] \le \mathbf{y}_{\max} $

where $ N_p $ is the prediction horizon, $ N_c $ is the control horizon ($ N_c \le N_p $), and $ \mathbf{u}[k+i|k] = \mathbf{u}[k+N_c-1] $ for $ i \ge N_c $. The first element of the optimal sequence is applied: $ \mathbf{u}[k] = \mathbf{u}^*[k|k] $. This is a quadratic program (QP) when the model is linear and constraints are linear.

---

## 8. Lead-Lag Compensator

### Applicable System Types
- SISO (classical design); can be used in multiple loops for MIMO if off-diagonal interactions are ignored.

### Working Principle
A lead compensator adds phase lead to improve transient response and increase bandwidth, while a lag compensator increases low-frequency gain to reduce steady-state error without affecting high-frequency noise. A lead-lag network combines both benefits: phase lead around the crossover frequency for stability and low-frequency gain boost for accuracy. The design relies on frequency response techniques (Bode plots, root locus).

### Continuous-Time Transfer Function

$$
C(s) = K_c \frac{(s + z_1)(s + z_2)}{(s + p_1)(s + p_2)}
$$

- Lead component: $ |z_1| < |p_1| $
- Lag component: $ |p_2| < |z_2| $
- Often expressed as $ C(s) = K_c \frac{\tau_z s + 1}{\alpha \tau_z s + 1} $ (lead: $ \alpha < 1 $; lag: $ \alpha > 1 $)

### Discrete-Time Transfer Function

Discretisation using Tustin (bilinear) or matched pole-zero:

$$
C(z) = K_d \frac{(z - e^{-z_1 T_s})(z - e^{-z_2 T_s})}{(z - e^{-p_1 T_s})(z - e^{-p_2 T_s})}
$$

or via bilinear transform:

$$
s \leftarrow \frac{2}{T_s} \frac{z-1}{z+1}
$$

resulting in a rational transfer function in $ z $ that approximates the continuous behaviour.

---

## 9. Feedforward Control

### Applicable System Types
- SISO, MIMO, any configuration where a measurable disturbance affects the output.
- Often combined with feedback.

### Working Principle
Feedforward control uses a model of the disturbance path to pre-emptively counteract the disturbance before it affects the process output. If the plant dynamics from disturbance $ d $ to output $ y $ and from control $ u $ to output are known, the ideal feedforward controller inverts the plant’s disturbance response, assuming a causal and stable inverse exists. It does not rely on feedback of the error and therefore can provide fast disturbance rejection without affecting stability.

### Continuous-Time Equation

Let the process models be:

$$
Y(s) = G_p(s) U(s) + G_d(s) D(s)
$$

The ideal feedforward controller is:

$$
U_{ff}(s) = -G_p^{-1}(s) G_d(s) D(s)
$$

If exact inversion is not realisable (non-minimum phase or improper), an approximate, realisable filter is designed:

$$
U_{ff}(s) = -G_{ff}(s) D(s), \quad G_{ff}(s) \approx G_p^{-1}(s) G_d(s)
$$

The total control becomes $ u(t) = u_{ff}(t) + u_{fb}(t) $ when combined with feedback.

### Discrete-Time Equation

With discrete-time plant models:

$$
Y(z) = G_p(z) U(z) + G_d(z) D(z)
$$

Feedforward command:

$$
U_{ff}(z) = -G_{ff}(z) D(z)
$$

where $ G_{ff}(z) $ is a stable, causal approximation of $ G_p^{-1}(z) G_d(z) $. In time domain, this is implemented as a difference equation:

$$
u_{ff}[k] = \sum_{i=0}^{n} a_i u_{ff}[k-i] + \sum_{j=0}^{m} b_j d[k-j]
$$

---

## 10. Feedforward-Feedback Control Loop

### Applicable System Types
- SISO, MIMO (with appropriate vector signals), most practical in MIMO where disturbances can be measured.
- Universal structure for combining disturbance rejection and setpoint tracking.

### Working Principle
The feedforward-feedback structure combines the advantages of both strategies: feedback ensures setpoint tracking, robustness, and attenuation of unmeasured disturbances, while feedforward counteracts measurable disturbances directly, reducing the burden on the feedback loop. The feedforward controller is designed to cancel the effect of the disturbance on the output, while the feedback controller handles residual errors and model mismatches.

### Continuous-Time Equation

Block diagram equations:

$$
Y(s) = G_p(s) [U_{fb}(s) + U_{ff}(s)] + G_d(s) D(s)
$$
$$
U_{fb}(s) = C(s) [R(s) - Y(s)]
$$
$$
U_{ff}(s) = -G_{ff}(s) D(s)
$$

Combined output:

$$
Y(s) = \frac{G_p(s) C(s)}{1 + G_p(s) C(s)} R(s) + \frac{G_d(s) - G_p(s) G_{ff}(s)}{1 + G_p(s) C(s)} D(s)
$$

Ideal disturbance rejection is achieved if $ G_{ff}(s) = G_p^{-1}(s) G_d(s) $.

### Discrete-Time Equation

The discrete equivalent:

$$
Y(z) = G_p(z) [U_{fb}(z) + U_{ff}(z)] + G_d(z) D(z)
$$
$$
U_{fb}(z) = C(z) [R(z) - Y(z)]
$$
$$
U_{ff}(z) = -G_{ff}(z) D(z)
$$

The feedback controller $ C(z) $ can be any discrete-time controller (PID, LQR, etc.). The feedforward part is implemented as a digital filter driven by the measured disturbance $ d[k] $.

---

## Summary Table: System Type Applicability

| Controller                       | SISO | SIMO | MISO | MIMO |
|----------------------------------|------|------|------|------|
| PID (simple)                     | ✓    | ✓*   | ✓*   | ✓*   |
| PID + Fuzzy Corrector            | ✓    | ✓*   | ✓*   | ✓*   |
| PID + Gain-Scheduling            | ✓    | ✓*   | ✓*   | ✓*   |
| PID Hybrid LQR (LQI)             | ✓    | ✓    | ✓    | ✓    |
| LQR (infinite horizon)           | ✓    | ✓    | ✓    | ✓    |
| H∞ Control                       | ✓    | ✓    | ✓    | ✓    |
| MPC                              | ✓    | ✓    | ✓    | ✓    |
| Lead-Lag Compensator             | ✓    | -    | -    | ✓*   |
| Feedforward                      | ✓    | ✓    | ✓    | ✓    |
| Feedforward-Feedback             | ✓    | ✓    | ✓    | ✓    |

* ✓* : Can be applied using independent loops or loop-by-loop design, though not inherently multivariable.  
MIMO applicability for lead-lag is usually limited to decoupled designs.

| Controller | Continuous Form | Discrete Form | System Type |
|------------|----------------|---------------|--------------|
| LQR | $u=-K_c x$ | $u_k = -K_d x_k$ | MIMO |
| PID | $u = K_p e + K_i \int e + K_d \dot{e}$ | position / velocity forms | SISO (decentralized MIMO) |
| PID + Fuzzy | gains adjusted by fuzzy rules | same with sampled error | SISO |
| PID + Gain‑Schedule | gains function of $\rho$ | gains function of $\rho_k$ | SISO/MIMO |
| PID+LQR hybrid | $u = -K_x x + K_i \int (r-y)$ | $u_k = -K_x x_k + K_i x_{i,k}$ | SISO/MIMO |
| $H_\infty$ | two Riccati equations | two DARE | MIMO |
| MPC | solved via discrete‑time QP | receding horizon | MIMO |
| Lead‑Lag | $K(s)=K_c\frac{s+z}{s+p}$ | difference equation from Tustin | SISO |
| Feedforward | $U_{ff}=G^{-1}R$ | $u_{ff,k}=G_d^{-1}r_k$ | MIMO (invertible) |
| Feedforward+Feedback | $u = u_{ff} + u_{fb}$ | $u_k = u_{ff,k} + u_{fb,k}$ | SISO/MIMO |
---

This compilation illustrates the core equations and concepts for a wide spectrum of control strategies, bridging classical and modern techniques.