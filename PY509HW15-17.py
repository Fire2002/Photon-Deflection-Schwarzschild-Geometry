# -*- coding: utf-8 -*-
"""
Created on Tue Mar 12 22:29:08 2024

@author: MB
"""

# PY509HW15-17

import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import quad

# Schwarzschild black hole mass
M = 1

def V_eff(r,b):
    return 0.5*(1 - 2*M/r) * (b/r)**2 - 1/r

def find_turning_point(b):
    def equation_to_solve(r,b):
        return V_eff(r,b)
    
    r_1, _ = quad(equation_to_solve, 3*M, 1000*M, args=(b,), epsabs=1e-8,epsrel=1e-8)
    return r_1

def deflection_angle(b):
    r_1 = find_turning_point(b)
    
    def integrand(r,b):
        return M/(r**2*np.sqrt((b**2/r**2-1/r**2)*(1-2*M/r)))

    delta_phi, _ = quad(integrand, r_1, np.inf, args=(b,))
    delta_phi *= 2
    return delta_phi

beta_values = np.linspace(3,10,1000)

delta_phi_values = [deflection_angle(beta*M) for beta in beta_values]

plt.figure(figsize=(10,6))
plt.plot(beta_values,delta_phi_values)
plt.title('Deflection Angle vs. Impact Param (Schwarzschild Geometry)')
plt.xlabel(r'$\beta = b/M$')
plt.ylabel(r'$\Delta\,\phi$')
plt.grid(True)
plt.show()



