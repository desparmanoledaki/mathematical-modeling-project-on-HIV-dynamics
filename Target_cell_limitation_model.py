# Import Libraries 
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
# Initial Values
T0 = 10 
I0 = 0  
V0 = 10e-6 
#-------------------------------------------------------------------------------
# Time span
time = (0, 200)  
y0 = [T0, I0, V0] 
#-------------------------------------------------------------------------------
# Diffential equation system
def Targ_cell_lim_model(t, y):
    T, I, V = y
    dTdt = s - d * T - beta * V * T 
    dIdt = beta * V * T - delta * I  
    dVdt = p * I - c * V  
    return [dTdt, dIdt, dVdt]
#-------------------------------------------------------------------------------
# Soution of the system
solution = solve_ivp(Targ_cell_lim_model, time, y0, t_eval=np.linspace(0, 200, 1000))
#-------------------------------------------------------------------------------
# Graph
plt.figure(figsize=(10, 6))
# V(t)
plt.subplot(2, 1, 1)
plt.plot(solution.t, solution.y[2], color='red')
plt.xlabel('Time (days)')
plt.ylabel('Virus load')
plt.title('Virus Density over Time')
# T(t)
plt.subplot(2, 1, 2)
plt.plot(solution.t, solution.y[0], color='blue')
plt.xlabel('Time (days)')
plt.ylabel('T-cells')
plt.title('Target Cells Density over Time')
plt.tight_layout()
plt.show()