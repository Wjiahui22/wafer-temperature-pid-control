import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
"""
Open-loop thermal simulation of a silicon wafer during 
dehydration bake with a lumped capacitance model.

solves the governing first order dfq under constant heating power 
and convective heat loss. 
"""

m = 0.05 #kg
c = 700 # J/(kg*K)
h = 20 # W/(m^2*k)
A = 0.03 #m^2
T_a = 25 #degree Celsius
T_i = 25 #degree Celsius
P = 50 #watts
P_max = 125 #watts
P_min = 0 #watts
t_end = 600 #seconds

def dTdt (t,T): #t is time, T is the state variable (wafer temperature)
    return (P-h*A*(T-T_a))/(m*c) 
initial_heating_rate = dTdt(0, T_i)

t = np.linspace(0,t_end,100)

T_ss = T_a + P/(h*A)
tau = (m*c)/(h*A)
T_analytical = T_a + (T_ss-T_a)*(1-np.exp(-t/tau))
   
sol = solve_ivp(dTdt, t_span =(0,t_end), y0 = [T_i], t_eval = t)
ttarget=150
ttest =60
P = ((ttarget - T_a) * h * A) / (1 - np.exp(-ttest / tau))

print("Power (P):", P)

print(sol.success)
#print(sol.t)
#print(sol.y[0])

E_max = np.max(np.abs(sol.y[0]-T_analytical))
print("the max absolute error is:", E_max)
print("the steady state temperature is:", T_ss)
print("the initial heating rate is:", initial_heating_rate)
print("the time constant is:", tau)

plt.plot(sol.t, sol.y[0], label="Numerical", linestyle='-')
plt.plot(sol.t, T_analytical, label="Analytical", linestyle=':')
plt.ylabel('Temperature (°C)')
plt.xlabel("Time (Seconds)")
plt.legend(loc="upper left")
plt.grid()
plt.show()

