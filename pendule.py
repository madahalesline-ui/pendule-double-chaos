import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from scipy.integrate import solve_ivp

g, L1, L2, m1, m2 = 9.81, 1.0, 1.0, 1.0, 1.0
os.makedirs("figures", exist_ok=True)

def deriv(t, y):
    th1, w1, th2, w2 = y
    d = th1 - th2
    den = 2*m1 + m2 - m2*np.cos(2*d)
    a1 = (-g*(2*m1+m2)*np.sin(th1) - m2*g*np.sin(th1-2*th2)
          - 2*np.sin(d)*m2*(w2**2*L2 + w1**2*L1*np.cos(d))) / (L1*den)
    a2 = (2*np.sin(d)*(w1**2*L1*(m1+m2) + g*(m1+m2)*np.cos(th1)
          + w2**2*L2*m2*np.cos(d))) / (L2*den)
    return [w1, a1, w2, a2]

def simuler(y0, T=20, dt=0.02):
    t = np.arange(0, T, dt)
    s = solve_ivp(deriv, (0, T), y0, t_eval=t, rtol=1e-10, atol=1e-10)
    return s.t, s.y

def energie(y):
    th1, w1, th2, w2 = y
    d = th1 - th2
    T = 0.5*m1*(L1*w1)**2 + 0.5*m2*((L1*w1)**2 + (L2*w2)**2
        + 2*L1*L2*w1*w2*np.cos(d))
    V = -(m1+m2)*g*L1*np.cos(th1) - m2*g*L2*np.cos(th2)
    return T + V

# Deux pendules presque identiques (écart initial : 0,001 rad)
y0a = [np.pi/2, 0, np.pi/2, 0]
y0b = [np.pi/2 + 0.001, 0, np.pi/2, 0]
t, a = simuler(y0a)
_, b = simuler(y0b)

# 1) Conservation de l'énergie (validation)
E = energie(a)
ref = (m1 + m2) * g * (L1 + L2)  # énergie de référence
print(f"Dérive relative de l'énergie : {abs(E - E[0]).max() / ref:.2e}")

# 2) Sensibilité aux conditions initiales
plt.figure()
plt.semilogy(t, np.abs(a[0] - b[0]) + 1e-16)
plt.xlabel("temps (s)"); plt.ylabel("|écart d'angle| (rad)")
plt.savefig("figures/chaos.png", dpi=200)

# 3) Animation
x1, y1 = L1*np.sin(a[0]), -L1*np.cos(a[0])
x2, y2 = x1 + L2*np.sin(a[2]), y1 - L2*np.cos(a[2])
fig, ax = plt.subplots(figsize=(5, 5))
ax.set_xlim(-2.2, 2.2); ax.set_ylim(-2.2, 2.2); ax.set_aspect("equal")
ligne, = ax.plot([], [], "o-", lw=2)
trace, = ax.plot([], [], "-", lw=0.7, alpha=0.5)

def maj(i):
    ligne.set_data([0, x1[i], x2[i]], [0, y1[i], y2[i]])
    trace.set_data(x2[max(0, i-150):i], y2[max(0, i-150):i])
    return ligne, trace

ani = FuncAnimation(fig, maj, frames=500, interval=20)
ani.save("figures/pendule.gif", writer=PillowWriter(fps=30))
print("Terminé : figures/chaos.png et figures/pendule.gif")