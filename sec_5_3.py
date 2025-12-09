'''
5.3
2 checks, euler buckling and shell buckling
1. euler buckling
sigma_cr=pi^2EI/AL^2
where σcr is the critical stress at which the shell buckles as a column, E is the Young’s modulus, I is the
moment of inertia of the tank cross-section, A is the cross-sectional area of the tank cross section, and L
is the length of the cylinder.

2.shell buckling
Q=(p/E)*(R/t1)**2
k=lam+(12.0/math.pi**4)*(L**4/(R**2*t1**2))*(1-nu**2)*(1.0/lam) lambda is yes
'''
import math
import numpy as np



def get_k(lam,L,R,t1,pois):
    k=lam+(12.0/math.pi**4)*(L**4/(R**2*t1**2))*(1-pois**2)*(1.0/lam)
    return k

def get_q(p,E,R,t1):
    q=(p/E)*(R/t1)**2
    return q


def get_sigma_1(E,I,A,L):
    sigma_cr=math.pi**2*E*I/A/(L**2)
    return sigma_cr

def get_sigma_2(Q,k,E,pois,t1,L):
    sigma_cr=(1.983-( 0.983*math.exp(-23.14*Q)))*k*(math.pi**2)*E/12/(1-pois**2)*((t1/L)**2)
    
    return sigma_cr

def run(geometry,material,extras):
    E=material["E"]
    pois=material["pois"]
    
    I=geometry["I"]
    A=geometry["A"]
    L=geometry["L"]
    R=geometry["R"]
    t1=geometry["t1"]
    
    p=extras["p"]
    lam=extras["lam"]
    
    k=get_k(lam,L,R,t1,pois)
    Q=get_q(p,E,R,t1)
    sigma1=get_sigma_1(E,I,A,L)
    sigma2=get_sigma_2(Q,k,E,pois,t1,L)
    
    
    
    
    return sigma1,sigma2




if __name__ == "__main__":
    # Example input values (replace with real data)
    geometry = {
        "I": 1.2e-6,   # moment of inertia [m^4]
        "A": 0.005,    # cross-sectional area [m^2]
        "L": 2.0,      # length [m]
        "R": 0.5,      # radius [m]
        "t1": 0.004    # thickness [m]
    }

    material = {
        "E": 210e9,    # Young's modulus [Pa]
        "pois": 0.25    # Poisson's ratio
    }

    extras = {
        "p": 500000,      # pressure difference [Pa]
        "lam": 680     # λ parameter for shell buckling
    }

    sigma1, sigma2 = run(geometry, material, extras)
    sigma1 /=10**6
    sigma2 /=10**6
    

    print("Euler buckling σ_cr:", sigma1)
    print("Shell buckling σ_cr:", sigma2)
