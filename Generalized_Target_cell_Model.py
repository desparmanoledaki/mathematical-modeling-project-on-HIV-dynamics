# Import libraries
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
#-------------------------------------------------------------------------------
# Parameters
s = 0.17  
d = 0.01  
beta = 6.5e-4  
delta = 0.39  
p = 850  
c = 3  
#-------------------------------------------------------------------------------
# Parameters for the second virus strain
beta2 = 5.0e-4  
p2 = 900  
delta2 = 0.42  
#-------------------------------------------------------------------------------
# Initial conditions
T0 = 10
I1_0 = 0
I2_0 = 0
V1_0 = 1e-6
V2_0 = 1e-4
y0 = [T0, I1_0, I2_0, V1_0, V2_0]
#-------------------------------------------------------------------------------
# Time range
time = (0, 150)
t_eval = np.linspace(0, 150, 1000)
#-------------------------------------------------------------------------------
# Differential equation system
def generalized_target_cell_limitation_model(t, y):
    T, I1, I2, V1, V2 = y
    dTdt = s - d * T - beta * V1 * T - beta2 * V2 * T
    dI1dt = beta * V1 * T - delta * I1
    dI2dt = beta2 * V2 * T - delta2 * I2
    dV1dt = p * I1 - c * V1
    dV2dt = p2 * I2 - c * V2
    return [dTdt, dI1dt, dI2dt, dV1dt, dV2dt]
#-------------------------------------------------------------------------------
# Solution of the system
solution = solve_ivp(generalized_target_cell_limitation_model, time, y0, t_eval=t_eval)
#-------------------------------------------------------------------------------
# Graph
plt.figure(figsize=(10, 6))

# V(t)
plt.subplot(2, 1, 1)
plt.plot(solution.t, solution.y[3], label="Virus 1", color='red')
plt.plot(solution.t, solution.y[4], label="Virus 2", color='purple')
plt.xlabel("Time (days)")
plt.ylabel("Virus Load (virions/μL)")
plt.title("Viral Density over Time")
plt.legend()

# T(t), I(t)
plt.subplot(2, 1, 2)
plt.plot(solution.t, solution.y[0], label="Target Cells (T)", color='blue')
plt.plot(solution.t, solution.y[1], label="Infected Cells (I1)", color='orange')
plt.plot(solution.t, solution.y[2], label="Infected Cells (I2)", color='green')
plt.xlabel("Time (days)")
plt.ylabel("Cell Population (cells/μL)")
plt.title("Target Cells and Infected cells Density over Time")
plt.legend()
plt.tight_layout()
plt.show()