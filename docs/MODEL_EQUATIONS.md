# OncoSim Model Equations and Parameter Reference

This document collects the mathematical equations implemented by the Person A
PK/PD simulation engine. It should be read together with the source modules
listed in each section.

## 1. Symbols and parameters

| Symbol / code name | Meaning | Unit | Current source in the program |
|---|---|---:|---|
| \(t\), `t_h` | Time from the start of simulation | h | Simulation grid |
| \(A(t)\), `amount_mg` | Amount of drug in the body | mg | PK state variable |
| \(C(t)\), `concentration` | Plasma drug concentration | mg/L | \(A(t)/V_d\) |
| \(R_{in}(t)\), `rate_mg_per_h` | Total IV infusion rate active at time \(t\) | mg/h | Dosing schedule |
| \(D\), `dose_mg` | Dose delivered in one infusion | mg | User/configuration input |
| \(T_{inf}\), `infusion_h` | Duration of one infusion | h | User/configuration input |
| \(\tau\), `interval_h` | Time between starts of repeated infusions | h | User/configuration input |
| \(N\), `n_cycles` | Number of dosing cycles | dimensionless | User/configuration input |
| \(CL\), `clearance` | Systemic drug clearance | L/h | Drug configuration or pair override |
| \(V_d\), `volume_dist` | Apparent volume of distribution | L | Drug configuration or pair override |
| \(k\) | First-order elimination-rate constant, \(CL/V_d\) | 1/h | Derived PK parameter |
| \(T(t)\), `tumor_volume` | Treated tumor volume | cm^3 | Tumor-model state |
| \(T_0\), `t0_volume` | Initial tumor volume | cm^3 | Patient input |
| \(r\), `growth_rate` | Untreated tumor growth rate | 1/h | Tumor configuration or pair override |
| \(K\), `carrying_capacity` | Logistic carrying capacity | cm^3 | Tumor configuration or pair override |
| \(E_{max}\), `emax` | Maximum drug-induced tumor-loss rate | 1/h | Drug configuration or pair override |
| \(EC_{50}\), `ec50` | Concentration producing half of \(E_{max}\) | mg/L | Drug configuration or pair override |

The six canonical case parameters are `CL`, `Vd`, `r`, `K`, `Emax`, and
`EC50`. A tumor-drug pairing may replace any of them with a pair-specific
override. Each parameter object also carries a `source` string, which is copied
into the simulation result as provenance.

## 2. IV infusion schedule

**Implemented in:** `oncosim/dosing.py`

For one finite-duration IV infusion that starts at \(t_s\), has dose \(D\),
and lasts \(T_{inf}\), the constant infusion rate is

$$
R = \frac{D}{T_{inf}}.
$$

The infusion stops at

$$
t_{stop} = t_s + T_{inf}.
$$

The event is active on the half-open interval \([t_s,t_{stop})\). For multiple
events, the total input rate is

$$
R_{in}(t) = \sum_{j:\,t_{s,j}\le t<t_{stop,j}}
\frac{D_j}{T_{inf,j}}.
$$

For an evenly repeated schedule, the start time of cycle \(i\) is

$$
t_{s,i}=t_{start}+i\tau,\qquad i=0,1,\ldots,N-1.
$$

The planned total dose is

$$
D_{total}=\sum_{j=1}^{N}D_j,
$$

which becomes \(ND\) when all cycles use the same dose.

## 3. One-compartment pharmacokinetics

**Implemented in:** `oncosim/pk.py` and `oncosim/simulate.py`

The drug amount follows the mass-balance equation

$$
\frac{dA}{dt}=R_{in}(t)-CL\,C(t),
$$

with

$$
C(t)=\frac{A(t)}{V_d}.
$$

Equivalently,

$$
\frac{dA}{dt}=R_{in}(t)-\frac{CL}{V_d}A(t)
=R_{in}(t)-kA(t),
\qquad k=\frac{CL}{V_d}.
$$

The initial amount is currently \(A(0)=0\).

### Exact solution for a single infusion

For a single infusion beginning at time zero, define

$$
R=\frac{D}{T_{inf}},\qquad k=\frac{CL}{V_d}.
$$

During the infusion, \(0\le t\le T_{inf}\),

$$
C(t)=\frac{R}{CL}\left(1-e^{-kt}\right).
$$

After the infusion, \(t>T_{inf}\),

$$
C(t)=\frac{R}{CL}\left(1-e^{-kT_{inf}}\right)
e^{-k(t-T_{inf})}.
$$

This closed-form expression is used to verify the numerical PK solver.

### Piecewise numerical integration

Because \(R_{in}(t)\) changes abruptly at infusion starts and stops, the solver
splits the integration at every dosing breakpoint. Within each segment the
input rate is constant, and the final state of one segment becomes the initial
state of the next segment.

## 4. Drug effect and tumor growth

**Implemented in:** `oncosim/tumor.py` and `oncosim/simulate.py`

The saturating Emax drug effect is

$$
E(C)=\frac{E_{max}C}{EC_{50}+C}.
$$

Therefore:

- if \(C=0\), then \(E(C)=0\);
- if \(C=EC_{50}\), then \(E(C)=E_{max}/2\);
- as \(C\to\infty\), \(E(C)\to E_{max}\).

The treated tumor model combines logistic growth and drug-induced loss:

$$
\frac{dT}{dt}
=rT\left(1-\frac{T}{K}\right)-E(C)T.
$$

Substituting the Emax expression gives the complete coupled tumor equation:

$$
\frac{dT}{dt}
=rT\left(1-\frac{T}{K}\right)
-\frac{E_{max}C(t)}{EC_{50}+C(t)}T.
$$

### Log-space form used by the solver

The numerical state is \(x=\ln T\), which keeps the reported tumor volume
positive. Since \(T=e^x\), the integrated equation is

$$
\frac{dx}{dt}
=r\left(1-\frac{e^x}{K}\right)
-\frac{E_{max}C(t)}{EC_{50}+C(t)}.
$$

The output is converted back using

$$
T(t)=e^{x(t)}.
$$

### Untreated analytic comparator

With no drug effect, the logistic solution is

$$
T_{untreated}(t)=
\frac{K}{1+\left(\frac{K-T_0}{T_0}\right)e^{-rt}}.
$$

This provides the no-treatment comparison curve and is also used to test the
tumor solver.

## 5. PK-PD coupling

**Implemented in:** `oncosim/simulate.py`

The current coupling is one-way:

$$
\text{dose schedule}\rightarrow A(t)\rightarrow C(t)
\rightarrow E(C)\rightarrow T(t).
$$

The PK model is solved first. Its continuous concentration trajectory is then
passed into the tumor ODE. Tumor burden does not alter clearance, distribution,
or drug amount in the current model.

The effective parameters for a tumor-drug case are

$$
\{CL,V_d,r,K,E_{max},EC_{50}\},
$$

after applying any pair-specific overrides.

## 6. Reported simulation metrics

**Implemented in:** `oncosim/metrics.py` and `oncosim/simulate.py`

### Maximum concentration

$$
C_{max}=\max_t C(t).
$$

For the final `simulate()` result, the continuous piecewise PK trajectory is
used so that a peak is not missed by a coarse export grid.

### Area under the concentration-time curve

The general metric function supports trapezoidal integration:

$$
AUC\approx\sum_{i=0}^{n-2}
\frac{C_i+C_{i+1}}{2}(t_{i+1}-t_i).
$$

However, the final `simulate()` result replaces this grid-dependent estimate
with a PK mass-balance calculation. Integrating
\(dA/dt=R_{in}-CL\,C\) over the simulation window gives

$$
AUC=\int_0^{t_{end}}C(t)\,dt
=\frac{D_{delivered}-A(t_{end})+A(0)}{CL}.
$$

Because the current model starts with \(A(0)=0\), the implemented formula is

$$
AUC=\frac{D_{delivered}-A(t_{end})}{CL}.
$$

Its unit is mg*h/L.

### Final tumor volume

$$
T_{final}=T(t_{end}).
$$

### Percent change in tumor volume

$$
\%\Delta T=100\times\frac{T_{final}-T_0}{T_0}.
$$

A negative value represents simulated shrinkage, and a positive value
represents simulated growth.

## 7. Logistic growth parameter fitting

**Implemented in:** `oncosim/fitting.py`

Observed untreated tumor volumes are fitted to the analytic logistic-growth
model. The optimizer works with

$$
\theta=(\ln r,\ln K),
$$

so the recovered parameters are always positive:

$$
r=e^{\theta_1},\qquad K=e^{\theta_2}.
$$

For observation \(i\), the residual is calculated in log-volume space:

$$
\varepsilon_i=\ln T_{model}(t_i)-\ln T_{obs,i}.
$$

The minimized residual sum of squares is

$$
RSS=\sum_i\varepsilon_i^2.
$$

The reported coefficient of determination is also calculated in log space:

$$
R^2=1-\frac{\sum_i\varepsilon_i^2}
{\sum_i\left(\ln T_{obs,i}-\overline{\ln T_{obs}}\right)^2}.
$$

Multiple starting guesses are used because the fitting objective may contain
local minima. The random seed makes those starting guesses reproducible.

## 8. Patient inputs in the current engine

| Patient input | Current role in the engine |
|---|---|
| Initial tumor volume | Used directly as \(T_0\) |
| Weight | Validated as 20-300 kg, but does not currently scale dose, \(CL\), or \(V_d\) |
| Height | Validated as 100-250 cm, but does not currently enter the PK/PD equations |

Height and weight may be entered through different UI units and converted to
the canonical units used above, but unit conversion belongs to the interface /
patient layer rather than the Person A model equations.

## 9. Interpretation limits

- The PK model has one compartment and first-order elimination.
- The PD model is logistic growth with a direct Emax loss term; it is not the
  Simeoni tumor-growth-inhibition model.
- Tumor response does not feed back into PK.
- The model does not currently predict survival, cure probability, or toxicity.
- Parameter values and outputs are educational simulations and should not be
  interpreted as clinical treatment recommendations.
