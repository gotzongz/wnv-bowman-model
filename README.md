# West Nile Virus transmission model — MATLAB implementation

MATLAB code accompanying the final-degree project (PFG) on the mathematical
modelling of **West Nile virus (WNV)** transmission. It is a faithful,
hand-coded implementation of the compartmental model of
**Bowman et al. (2005)**, *A mathematical model for assessing control
strategies against West Nile virus* (Bulletin of Mathematical Biology 67),
together with two extensions used in the validation chapter of the thesis.

This repository is the **code annex** of the document: it contains exactly the
scripts needed to reproduce the figures and the validation results reported in
the project, and nothing else.

## The model

A system of **9 ordinary differential equations** with state vector

```
y = [Mu; Mi; Bu; Bi; S; E; I; H; R]
```

- `Mu, Mi`   — uninfected / infected female **mosquitoes**
- `Bu, Bi`   — uninfected / infected **birds** (reservoir host)
- `S,E,I,H,R` — **humans**: susceptible, exposed/asymptomatic, symptomatic,
  hospitalised, recovered (dead-end host)

The basic reproduction number obtained by the next-generation method is

```
R0 = sqrt( b1^2 * beta1 * beta2 * muB * PiM / ( muM^2 * (muB + dB) * PiB ) )
```

so `R0` depends only on the mosquito–bird cycle (humans do not feed back into
transmission). `R0 < 1` ⇒ disease-free equilibrium is stable; `R0 > 1` ⇒ an
endemic equilibrium appears.

The ODE system is integrated with a **hand-coded explicit (forward) Euler**
scheme (step `h = 0.01` day), and every result is cross-checked against an
independent method (`ode45`, the exact endemic equilibrium, conservation laws,
and the disease-free equilibrium).

## Repository layout

Each folder is **self-contained and runnable on its own** — the shared helper
functions (`euler_wnv.m`, `calc_R0.m`, ...) are duplicated on purpose so that
no folder depends on the MATLAB path of another.

```
base_model/        Original autonomous Bowman (2005) model
├── main_wnv.m              main script: integrates the 9 ODEs, validates the
│                           implementation and reproduces Figures 2–4 of the paper
├── parametros_wnv.m        parameter set (Table 1); scenarios 'base' / 'control'
├── rhs_wnv.m               right-hand side of the 9 ODEs
├── euler_wnv.m             generic explicit-Euler integrator
├── calc_R0.m               basic reproduction number R0
└── equilibrio_endemico.m   exact endemic equilibrium (no time integration)

fast_scenario/     High-transmission scenario (R0 ≈ 3.26): single-season invasion
├── season_wnv.m            short-horizon run showing exponential invasion growth
├── parametros_wnv.m        adds the 'rapido' scenario (PiM = 5e4)
├── rhs_wnv.m
├── euler_wnv.m
└── calc_R0.m

seasonal_model/    Extension: seasonal mosquito recruitment PiM(t)
├── main_estacional.m       20-year run → invasion + stable annual outbreak cycle
├── parametros_wnv_estacional.m   biological parameters + seasonal forcing
├── rhs_wnv_estacional.m    right-hand side with time-dependent PiM(t)
├── euler_wnv.m
└── calc_R0.m
```

> Note: `seasonal_model/` is **not** the original autonomous Bowman model. It is
> a variant where mosquito recruitment oscillates over the year,
> `PiM(t) = PiM_mean * (1 + eps_seas * sin(2*pi*(t - t0)/365))`, kept in a
> separate folder so the reference model is never altered.

## How to run

Requires **MATLAB** (no toolboxes beyond `ode45`, which ships with base MATLAB).

```matlab
% Original model: time series, validation checks, paper Figures 2–4
cd base_model
main_wnv

% High-transmission scenario: exponential invasion in one season
cd ../fast_scenario
season_wnv

% Seasonal model: recurring annual human outbreaks
cd ../seasonal_model
main_estacional
```

Switch scenarios in `base_model/main_wnv.m` by changing
`par = parametros_wnv('base')` to `'control'` (eradication, `R0 < 1`).

## Reference

> J. M. Bowman, A. B. Gumel, P. van den Driessche, J. Wu, H. Zhu.
> *A mathematical model for assessing control strategies against West Nile
> virus.* Bulletin of Mathematical Biology, 67(5):1107–1133, 2005.
