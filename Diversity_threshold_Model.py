import numpy as np
import matplotlib.pyplot as plt
#-------------------------------------------------------------------------------
# Model parameters
rV = 6.0  
k1 = 0.0005  
k2 = 0.0002  
c1 = 0.1  
c2 = 0.1  
d1 = 0.0002 
d2 = 0.0002 
u1 = 0.000005  
u2 = 0.000005  
#-------------------------------------------------------------------------------
# Initial conditions
n = 5  
V0 = np.linspace(1e2, 1e3, n)  
Y0 = np.ones(n) * 1e4 
Z0 = 5e3  
#-------------------------------------------------------------------------------
# Time steps
t_max = 8000 # Maximum time (in days)
dt = 0.1  
#-------------------------------------------------------------------------------
# Storage for values
time = np.arange(0, t_max, dt)
V = np.zeros((len(time), n))
Y = np.zeros((len(time), n))
Z = np.zeros(len(time))
V[0, :] = V0
Y[0, :] = Y0
Z[0] = Z0
#-------------------------------------------------------------------------------
# 
for t in range(1, len(time)):
    for i in range(n):
        dVi_dt = rV * V[t - 1, i] - k1 * Y[t - 1, i] * V[t - 1, i] - k2 * Z[t - 1] * V[t - 1, i]
        dYi_dt = c1 * V[t - 1, i] - d1 * Y[t - 1, i] - u1 * Y[t - 1, i] * V[t - 1, i]
        V[t, i] = max(V[t - 1, i] + dVi_dt * dt, 0)  
        Y[t, i] = max(Y[t - 1, i] + dYi_dt * dt, 0)
    dZ_dt = c2 * np.sum(V[t - 1, :]) - d2 * Z[t - 1] - u2 * Z[t - 1] * np.sum(V[t - 1, :])
    Z[t] = max(Z[t - 1] + dZ_dt * dt, 0)
#-------------------------------------------------------------------------------
# Τotal viral load
V_total = np.sum(V, axis=1)
#-------------------------------------------------------------------------------
# Plot
plt.figure(figsize=(12, 8))
plt.plot(time, V_total, label='Total Viral Load', color='red')
plt.xlabel('Time (days)', fontsize=14)
plt.ylabel('Virus Load', fontsize=14)
plt.title('Diversity Threshold Model: Viral Load Dynamics', fontsize=16)
plt.legend(fontsize=12)
plt.grid(True)
plt.axhline(y=0, color='black')  
plt.tight_layout()
plt.show()