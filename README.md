# Mathematical Modeling Project: A Mathematical Model for HIV

This repository contains my individual project for the **Mathematical Modeling** course (MEM-282, Department of Applied Mathematics, University of Crete, Fall 2024). The project uses systems of differential equations to describe how HIV infection evolves inside the human body, simulating the interaction between the virus and the body's **CD4+ T-cells**.

The study compares a foundational **population dynamics** model with a more complex **evolution** model, to see which one better captures the three stages of the infection: the acute phase, the clinical latency (asymptomatic) phase and AIDS.

The report and the presentation were made in **LaTeX** and the simulations in **Python**. The project received a grade of **10/10**.

### 🔬 Key Research Questions

1. Can a simple target-cell model reproduce the viral peak of the acute phase and the stable viral load of the asymptomatic phase?
2. Under which conditions does the infection die out or persist? (equilibria and the basic reproduction number `R₀`)
3. Why do population dynamics models fail to describe the AIDS phase, and how does **viral diversity** explain the collapse of the immune system?

### 📂 Repository Structure

| File | Description |
| --- | --- |
| `Report_HIV_Mathematical_Model_Fall_2024_2025.pdf` | Full written report |
| `Project_for_HIV__Mathematical_Modeling_Fall_2024_ (2).pdf` | Presentation slides |
| `Target_cell_limitation_model.py` | Basic population dynamics model + figure |
| `Generalized_Target_cell_Model.py` | Generalized model with 2 virus strains + figure |
| `Diversity_threshold_Model.py` | Evolution (diversity threshold) model + figure |

### 🛠️ Methodology & Models

**1. Target-cell limitation model** (healthy cells `T`, infected cells `I`, free virus `V`):

```
dT/dt = s − dT − βVT
dI/dt = βVT − δI
dV/dt = pI − cV
```

* Parameter values taken from the literature (e.g. β = 6.5·10⁻⁴, p = 850 virions/cell/day, c = 3/day).
* Equilibrium analysis with the **Jacobian**: a disease-free equilibrium `E₀ = (s/d, 0, 0)` and an endemic (asymptomatic phase) equilibrium `E₁`.
* Definition of the **basic reproduction number** `R₀ = pβs / (cδd)`.

**2. Generalized population dynamics model:** Extension to *n* virus strains and *m* cell populations, simulated for 2 strains.

**3. Diversity threshold model (evolution model, Nowak):** A system of `2n + 1` equations for virus strains `Vᵢ`, strain-specific immune cells `Yᵢ` and non-specific immune cells `Z`, where infected cells can produce **new mutant strains** at random.

The simulations were written in **Python** using `NumPy`, `SciPy` (`solve_ivp`) and `Matplotlib`.

### 📊 Key Findings & Conclusion

* **Stability:** The disease-free equilibrium is stable when `R₀ < 1` (the infection dies out), while the asymptomatic-phase equilibrium is stable when `R₀ > 1` (the infection persists).
* **Limits of population models:** Both the basic and the generalized model reproduce the **acute viral peak** and the **stable viral load** of the latency phase, but they settle into a steady state and **cannot reproduce the AIDS phase**.
* **Viral diversity matters:** The diversity threshold model shows that as mutations increase the number of strains, the immune system eventually crosses a **critical diversity threshold** and can no longer control the virus, leading to the rapid progression to AIDS. This agrees with clinical data linking higher viral diversity to faster disease progression.
* **Limitations & future work:** The models simplify the immune response and assume homogeneous cells and constant mutation rates. Patient-specific immune variability and real mutation rates could make the predictions more accurate.
