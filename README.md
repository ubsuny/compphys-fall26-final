---
geometry:
- margin=1.25in
mainfont: Palatino
header-includes: 
- \usepackage[document]{ragged2e}
---

# Final

*Due: Monday, December 21, at 11:59 pm*

The final covers topics from the second half of the semester. It has three problems:

1. Stability of the Lagrange points (ODEs and eigenvalues)
2. Finite parallel-plate capacitor (elliptic PDEs)
3. Tunneling in a double well (time-dependent PDEs and eigenvalues)

The format is the same as the homework assignments: each problem has a starter notebook containing the problem statement, the code you need from the in-class notebooks, and cells for your code and answers. You are encouraged to use the code from the CompPhys repository, as well as any pertinent numpy or scipy functions.

### Instructions
- PHY410: Do problems 1–3, skipping the PHY505-only parts 1e and 2d (75 points).
- PHY505: Do all parts, including the PHY505-only parts 1e and 2d (100 points).

Accept the assignment from github classroom: <https://classroom50.org/ubsuny/compphys-fall26/assignments/final/accept>. This will create a new repository for you on github, titled something like `compphys-final-username`.
You should submit your code through github classroom, and your writeup through UBLearns. The suggested writeup format is to use Markdown cells in the notebook itself; then convert the notebook to HTML/PDF/etc., and upload the converted notebooks to UBLearns. But feel free to use another format if you prefer.

Commit and push your work at regular intervals, so that it is backed up. You can push as many times as you like; nothing is graded before the due date.

Please do not work with anyone else on the final.

You can use AI to help write code (it is not necessary, though). Any interpretations and explanations must be your own. Please describe any use of AI in your answer, including which LLM you used, and attach your LLM conversation log in UBLearns.

\newpage

## Problem 1: Stability of the Lagrange points
*25 points (+15 points PHY505)*

**PHY410: do 1a–1d; skip 1e**

**PHY505: do the full problem**

Do your work in `problem1/problem1.ipynb`. This problem builds on the restricted three-body problem from the ODE lectures and `CompPhys/ODEs/planetary.ipynb`; the code you need from it has been copied into the starter notebook.

### Background

**The restricted three-body problem.** As in class, two heavy bodies orbit their center of mass in circles, and we follow a light third body (an asteroid, a spacecraft) in the rotating reference frame that fixes the two heavy bodies, with the origin at the center-of-mass. We use units in which the total mass ($m_1+m_2$), the separation of the two heavy bodies, and the angular velocity of the frame are all 1. With these units, the only parameter is the mass fraction, $\alpha = m_2/(m_1 + m_2)$. With the conventions of `planetary.ipynb`, the mass $m_1=1 - \alpha$ sits at coordinates $(\alpha, 0)$ and the mass $m_2=\alpha$ sits at $(\alpha - 1, 0)$. 

The equations of motion of the light body are

$$
\ddot{x} = -\frac{\partial U}{\partial x} + 2\dot{y}, \qquad \ddot{y} = -\frac{\partial U}{\partial y} - 2\dot{x},
$$

with the effective potential

$$
U(x, y) = -\frac{1 - \alpha}{r_1} - \frac{\alpha}{r_2} - \frac{1}{2}\left(x^2 + y^2\right),
$$

where $r_1$ and $r_2$ are the distances to the two heavy bodies. The first two terms of $U$ are gravity, and the last term is the centrifugal potential. The terms $\pm 2\dot{y}$, $\mp 2\dot{x}$ are the **Coriolis force**, which depends on the velocity and so cannot be written as part of a potential.

#### Lagrange points

The famous **Lagrange points** are the 5 points where $\nabla U = 0$: these are the stationary points of the effective potential, i.e., points where the gravitational and centrifugal forces cancel out. If a light satellite is placed exactly at a Lagrange point, it will stay there forever. However, recall that all 5 points are unstable stationary points of $U$: L1, L2, and L3 are saddle points, and L4 and L5 are local maxima.

In this problem, we consider the effect of the Coriolis force on L4 and L5. If we ignore the Coriolis force, L4 and L5 are like the top of a hill: unless placed perfectly at the maximum, a ball will generally roll off the hill. However, the **Trojan asteroids** have sat near the L4 and L5 points of the Sun-Jupiter system for billions of years. The reason is that, for small enough values of $\alpha$, the Coriolis force actually makes L4/L5 stable. 

#### Linear stability analysis

We study the effect of the Coriolis force using **linear stability analysis**. First, as usual, write the state vector of our satellite as $\vec{z} = (x, y, v_x, v_y)$, so we have a first-order ODE, and let $\frac{d\vec{z}}{dt}=\vec{f}(\vec{z})$ be the flow. 

L4 and L5 are **fixed points** of the system. Let $\vec{z}^{*}$ be the state vector of the Lagrange point, i.e., position equal to L4 or L5, and zero velocity. In terms of the flow, we have $\vec{f}(\vec{z}^{*})=0$. 

We consider the motion of a satellite placed near L4/L5 at $t=0$. Let $\delta \vec{z} \equiv \vec{z} - \vec{z}^{*}$ be the displacement of the state vector with respect to the Lagrange point. In linear stability analysis, we consider the change in $\vec{z}$ over a small time $\delta t$. Over a small time step $\delta t$, the state changes by approximately

$$
\vec{z}(t + \delta t) \approx \vec{z}(t) + \delta t\, \vec{f}(\vec{z}(t)).
$$

Since $\vec{z}^*$ doesn't change with time, i.e., $\vec{f}(\vec{z}^{*})=0$, subtracting it from both sides gives the change in the displacement:

$$
\delta\vec{z}(t + \delta t) \approx \delta\vec{z}(t) + \delta t\, \vec{f}(\vec{z}^* + \delta\vec{z}(t)).
$$

As long as the satellite stays close to the Lagrange point, $\delta\vec{z}$ is small, and we can Taylor expand the flow around $\vec{z}^*$ to first order:

$$
f_i(\vec{z}^* + \delta\vec{z}) \approx f_i(\vec{z}^*) + \sum_j \left.\frac{\partial f_i}{\partial z_j}\right|_{\vec{z}^*} \delta z_j = \sum_j J_{ij}\, \delta z_j ,
$$

where we used $\vec{f}(\vec{z}^*) = 0$. The $4\times 4$ matrix of partial derivatives, $J_{ij} = \partial f_i/\partial z_j$ evaluated at $\vec{z}^*$, is the **Jacobian** of the flow. In matrix form,

$$
\delta\vec{z}(t + \delta t) \approx \left(\mathbf{1} + \delta t\, \mathbf{J}\right) \delta\vec{z}(t).
$$

So each time step multiplies the displacement by the *same* matrix, $\mathbf{1} + \delta t\,\mathbf{J}$. (This is the same idea we used to discuss the stability of ODE integrators, where one step of the algorithm is a matrix.) After $n$ steps, at time $t = n\,\delta t$,

$$
\delta\vec{z}(t) \approx \left(\mathbf{1} + \frac{t}{n}\mathbf{J}\right)^n \delta\vec{z}(0) \;\xrightarrow{\;n\to\infty\;}\; e^{\mathbf{J}t}\, \delta\vec{z}(0),
$$

which is the solution of the linear ODE $\frac{d}{dt}\delta\vec{z} = \mathbf{J}\,\delta\vec{z}$.

The easiest way to see what this does is to use the eigenvectors of $\mathbf{J}$. If $\mathbf{J}\vec{e}_k = \lambda_k \vec{e}_k$, then each time step multiplies the component along $\vec{e}_k$ by the number $(1 + \lambda_k\,\delta t)$, so after $n$ steps it has been multiplied by $(1 + \lambda_k t/n)^n \to e^{\lambda_k t}$. Writing the initial displacement as a combination of the eigenvectors, $\delta\vec{z}(0) = \sum_k c_k \vec{e}_k$, we get

$$
\delta\vec{z}(t) = \sum_k c_k\, e^{\lambda_k t}\, \vec{e}_k .
$$

$\mathbf{J}$ is not symmetric, so its eigenvalues can be complex. Writing $\lambda_k = \mu_k + i\omega_k$, we have $e^{\lambda_k t} = e^{\mu_k t} e^{i\omega_k t}$: the real part $\mu_k$ makes the displacement grow or shrink exponentially, and the imaginary part $\omega_k$ makes it oscillate. (Complex eigenvalues come in conjugate pairs, which combine into real solutions with $\cos\omega_k t$ and $\sin\omega_k t$.) Therefore:

- if any eigenvalue has $\mathrm{Re}\,\lambda > 0$, almost any small displacement grows exponentially, and the satellite drifts away from the fixed point: the fixed point is **unstable**. The largest $\mathrm{Re}\,\lambda$ is the growth rate of small deviations, i.e., the Lyapunov exponent near the fixed point;
- if all eigenvalues are purely imaginary, $\lambda = \pm i\omega$, small displacements just oscillate with frequencies $\omega$, and the satellite stays near the fixed point: the fixed point is **stable** (to linear order).

(For a conservative system like ours, the eigenvalues come in pairs $\pm\lambda$, so there is no case where all displacements decay and the fixed point *attracts* nearby trajectories; oscillation is the best possible case.)

**The Jacobian for our problem.** Written out in full, the Jacobian of any flow with $\vec{z} = (x, y, v_x, v_y)$ is

$$
\mathbf{J} =
\begin{pmatrix}
\frac{\partial f_1}{\partial x} & \frac{\partial f_1}{\partial y} & \frac{\partial f_1}{\partial v_x} & \frac{\partial f_1}{\partial v_y} \\
\frac{\partial f_2}{\partial x} & \frac{\partial f_2}{\partial y} & \frac{\partial f_2}{\partial v_x} & \frac{\partial f_2}{\partial v_y} \\
\frac{\partial f_3}{\partial x} & \frac{\partial f_3}{\partial y} & \frac{\partial f_3}{\partial v_x} & \frac{\partial f_3}{\partial v_y} \\
\frac{\partial f_4}{\partial x} & \frac{\partial f_4}{\partial y} & \frac{\partial f_4}{\partial v_x} & \frac{\partial f_4}{\partial v_y}
\end{pmatrix},
$$

with all derivatives evaluated at $\vec{z}^*$. For our equations of motion, the flow is

$$
\vec{f}(\vec{z}) = \left(v_x,\; v_y,\; -\frac{\partial U}{\partial x} + 2v_y,\; -\frac{\partial U}{\partial y} - 2v_x\right).
$$

The first two components depend only on the velocities. In the last two components, the derivatives with respect to $x$ and $y$ give second derivatives of $U$, and the derivatives with respect to $v_x$ and $v_y$ come from the Coriolis terms. Using the shorthand $U_{xx} = \partial^2 U/\partial x^2$, $U_{xy} = \partial^2 U/\partial x\,\partial y$, $U_{yy} = \partial^2 U/\partial y^2$ (all evaluated at the Lagrange point),

$$
\mathbf{J} =
\begin{pmatrix}
0 & 0 & 1 & 0 \\
0 & 0 & 0 & 1 \\
-U_{xx} & -U_{xy} & 0 & 2 \\
-U_{xy} & -U_{yy} & -2 & 0
\end{pmatrix}.
$$

This has a simple structure in $2\times 2$ blocks. The lower-left block is minus the **Hessian matrix** of $U$,

$$
\mathbf{H} = \begin{pmatrix} U_{xx} & U_{xy} \\ U_{xy} & U_{yy} \end{pmatrix},
$$

and the lower-right block is $2\boldsymbol{\Omega}$, with

$$
\boldsymbol{\Omega} = \begin{pmatrix} 0 & 1 \\ -1 & 0 \end{pmatrix},
$$

so that

$$
\mathbf{J} = \begin{pmatrix} \mathbf{0} & \mathbf{1} \\ -\mathbf{H} & 2\boldsymbol{\Omega} \end{pmatrix}.
$$

The top row of blocks says $\delta\dot{\vec{r}} = \delta\vec{v}$, and the bottom row says $\delta\dot{\vec{v}} = -\mathbf{H}\,\delta\vec{r} + 2\boldsymbol{\Omega}\,\delta\vec{v}$, where the last term is the Coriolis force. Without it, we would have $\delta\ddot{\vec{r}} = -\mathbf{H}\,\delta\vec{r}$, just like the coupled harmonic oscillators from the linear algebra lectures. That is stable only if both eigenvalues of $\mathbf{H}$ are positive, i.e., if the fixed point is a minimum of $U$.


### Problem 1a: Hessian
*5 points*

**Write a function `hessian(f, x, y, h)`** that computes the $2\times 2$ Hessian matrix of a function $f(x, y)$ with central differences, using

$$
\begin{aligned}
f_{xx} &\approx \frac{f(x+h, y) - 2f(x, y) + f(x-h, y)}{h^2}, \\
f_{xy} &\approx \frac{f(x+h, y+h) - f(x+h, y-h) - f(x-h, y+h) + f(x-h, y-h)}{4h^2},
\end{aligned}
$$

and similarly for $f_{yy}$, with $h = 10^{-4}$. 

**Evaluate the Hessian** of $U(x, y)$ at L4 for $\alpha = 0.01$, and **compute its eigenvalues** (e.g. with `np.linalg.eigvalsh`). 

**Is L4 a minimum, a maximum, or a saddle point of $U$?** Based on the type of extremum, **what would you conclude about its stability if there were no Coriolis force?**

### Problem 1b: Jacobian
*5 points*

**Write a function `jacobian_L4(alpha)`** that builds the $4 \times 4$ matrix $\mathbf{J}$ at L4 from your Hessian and $\boldsymbol{\Omega}$ (`np.block` is convenient). **Compute the eigenvalues** of $\mathbf{J}$ for $\alpha = 0.01$ with `np.linalg.eigvals`. Based on the eigenvalues, **is L4 stable?**

For small $\alpha$, the slower of the two oscillation frequencies (the "libration" of a Trojan asteroid around L4) is approximately $\omega \approx \sqrt{27\alpha/4}$. **Compare with your result.**


### Problem 1c: eigenvalues
*5 points*

**Plot the largest real part of the eigenvalues of $\mathbf{J}$ as a function of $\alpha$**, for $0.001 \le \alpha \le 0.1$. 

Then **find the critical value, $\alpha_c$, above which L4 becomes unstable**. You can use `scipy.optimize.bisect` (as in `planetary.ipynb`, where it is used to find L1–L3), with a small modification.  The largest real part, $\max \mathrm{Re}\,\lambda$, doesn't change sign below $\alpha_c$, but rather is zero (up to round-off error). So instead, you can subtract a small number from $\max \mathrm{Re}\,\lambda$  and then find the root. For example, you can find the root of the following function:

$$
g(\alpha) = \max \mathrm{Re}\,\lambda(\alpha) - 10^{-6}
$$

on the interval $[0.01, 0.1]$, with `xtol=1e-10`. The small offset absorbs the round-off error in the eigenvalues, and changes the root by a negligible amount.

**Compare with the exact result**, $\alpha_c = \frac12\left(1 - \sqrt{23/27}\right)$, and **convert $\alpha_c$ into the critical mass ratio $m_1/m_2 = (1-\alpha_c)/\alpha_c$.** 

**Are the L4 points of the Sun–Jupiter system ($\alpha \approx 0.00095$) and the Earth–Moon system ($\alpha \approx 0.0121$) stable?**


### Problem 1d: trajectory simulation
*10 points*

Finally, check the linear analysis against the full nonlinear equations of motion. **Integrate the equations of motion with `solve_ivp()`** (using the provided `Rcp3Body`, with `rtol=1e-10`, `atol=1e-12`), starting at rest at $(x, y) = \mathrm{L4} + (10^{-4}, 0)$, for $0 \le t \le 300$, for $\alpha = 0.03$ and $\alpha = 0.045$, i.e., just below and just above $\alpha_c$.

**Plot the distance from L4 as a function of time** on a log scale, for both values of $\alpha$, and **plot the two trajectories** in the $(x, y)$ plane. Do the results agree with the predictions of the linear stability analysis? For visibility, you should plot the trajectories in individual subpanels, and you might have to zoom in and/or adjust the time range.

Note: here, "stable" means that the distance stays small (bounded), even if it first grows a bit from its starting value. 


### Problem 1e (PHY505 only): L2 analysis
*15 points*

Spacecraft such as the James Webb Space Telescope or the new Roman Space Telescope orbit near the Sun–Earth L2 point, about 1.5 million km beyond Earth, on the side away from the Sun. Unlike L4 and L5, L2 is unstable, and the spacecraft has to fire its thrusters every few weeks to stay there ("station-keeping"). In this part you will compute how quickly a spacecraft drifts away from L2.

For the Sun–Earth system, $\alpha = 3.0035\times 10^{-6}$. With our conventions, Earth is at $(\alpha - 1, 0)$, and L2 lies on the $x$ axis just beyond it, at $x < \alpha - 1$.

1. **Find L2**. This is demonstrated in [`CompPhys/ODEs/planetary.ipynb`](https://github.com/ubsuny/CompPhys/blob/main/ODEs/planetary.ipynb); the relevant code has been copied here (the function `f_x(x, alpha)` is the x-component of force; we find the root aka zero of this function using `scipy.optimize.bisect`, on the interval $[-1.5, \alpha - 1 - 10^{-6}]$ with `xtol=1e-14`). **Compare its distance from Earth with the approximation $(\alpha/3)^{1/3}$.**
2. **Generalize your `jacobian_L4` to a function `jacobian(alpha, x0, y0)`** that builds $\mathbf{J}$ at any fixed point. Since L2 is only $0.01$ from Earth, use a smaller step for the Hessian, $h = 10^{-5}$. **Compute the eigenvalues** of $\mathbf{H}$ and $\mathbf{J}$ at L2. Based on the eigenvalues, **show that L2 is a saddle point** of $U$, and that it is unstable.
3. **Convert the growth rate to physical units.** In our units, the rotating frame turns with angular velocity 1, so one orbit of Earth around the Sun (one year) takes $2\pi$ time units, and one time unit is $365.25/(2\pi) \approx 58.1$ days. A small displacement grows as $e^{\lambda t}$, so it grows by a factor $e$ every $1/\lambda$ time units (the "e-folding time"). **Compute the e-folding time** in days, and compare it with the time between station-keeping maneuvers.

Optionally, to check your answer (or just for fun!), you can run a simulation of L2 using `solve_ivp()`. **This won't be graded, though.** For parameters, initialize the satellite at rest, about $10^{-7}$ distance units (about 15 km in SI units) from L2, i.e. at $(x, y) = \mathrm{L2} + (10^{-7}, 0)$, and run the simulation for $0 \le t \le 5$ (about 290 days), with `rtol=1e-12`, `atol=1e-14`. You can plot the trajectory as well as the distance from L2 (log scale) vs time in days, and compare the time to reach $\sim10^{-3}$ distance against your growth rate.

\newpage

## Problem 2: Finite parallel-plate capacitor
*25 points (+10 points PHY505)*

**PHY410: do 2a–2c; skip 2d**

**PHY505: do the full problem**

Do your work in `problem2/problem2.ipynb`. This problem builds on Assignment 6 and the in-class notebooks `CompPhys/PDEs/poisson.ipynb` and `CompPhys/PDEs/poisson_vectorized.ipynb`; the code you need has been copied into the starter notebook.

### Background

We use the same setup as in Assignment 6: 2D electrostatics inside a grounded square metal box of side 1 ($V = 0$ on the walls). We work in dimensionless units: lengths are measured in units of the box size, potentials in units of $V_0$, and we set $\epsilon_0 = 1$. Charges (per unit length in $z$) are then in units of $\epsilon_0 V_0$, and capacitances in units of $\epsilon_0$. The grid has $L$ interior points per side, arrays have shape $(L+2, L+2)$, the spacing is $h = 1/(L+1)$, and `V[i, j]` is $V(x_i, y_j)$ with $x_i = ih$, $y_j = jh$.

This time there is no free charge, so we solve Laplace's equation $\nabla^2 V = 0$. Instead, the box contains a parallel-plate capacitor: two thin metal plates of width $w$ (horizontal), a distance $d$ apart (vertical), centered in the box. The top plate lies along $y = \frac12 + \frac{d}{2}$ and is held at $V = +V_0/2$; the bottom plate lies along $y = \frac12 - \frac{d}{2}$ and is held at $V = -V_0/2$. Both extend from $x = \frac12 - \frac{w}{2}$ to $x = \frac12 + \frac{w}{2}$. Use $V_0 = 1$, $w = 1/2$, and $L = 127$ (so $h = 1/128$, and the plates fall exactly on grid lines). Unless stated otherwise, use $d = 1/8$.

![](problem2/capacitor_geometry.png){width=60%}

**Infinite-plate approximation.** In the textbook picture, the field between the plates is uniform, $E = V_0/d$, and zero outside. Gauss's law then gives a surface charge $\sigma = \epsilon_0 E$ on the inner face of each plate, so the charge (per unit length in $z$, since we are in 2D) on the top plate is $Q = \epsilon_0 w V_0/d$, and the capacitance (per unit length) is

$$
C_{\rm ideal} = \frac{Q}{V_0} = \frac{\epsilon_0 w}{d}.
$$

In 2D, $C/\epsilon_0$ is a pure number; in our units ($\epsilon_0 = 1$), $C_{\rm ideal} = w/d = 4$ for $d = 1/8$.

Real plates have edges, where the field lines bulge outward (the **fringe field**). In this problem you will compute the real field and capacitance numerically.

In this problem, we'll solve for the potential and electric field using relaxation methods. A conductor (i.e. an equipotential surface) is simply a set of points where the potential is fixed. In the relaxation method, we set and fix those points to the specified potential, and keep them constant throughout the calculation. The provided function, `relax_fixed()`, handles this for you via *boolean masks*: for a given iteration, the masks specify whether we are updating black or red points, as well as whether the point should be updated (i.e. is not on the capacitor). 


### Problem 2a: relax for V
*10 points*

Compute and plot the potential for the finite capacitor. First, you should **write a function `plate_masks(L, w, d)`** that returns two boolean arrays of shape $(L+2, L+2)$, `top` and `bottom`, which are `True` on the grid points of the top and bottom plates.

Next, **set up the initial potential (zero everywhere, except $\pm V_0/2$ on the plates)**, **solve for $V(x, y)$** with the provided `relax_fixed()`, and **plot $V(x, y)$** (e.g. with `plt.pcolormesh(X, Y, V, shading="nearest")`, using `X, Y = np.meshgrid(x, x, indexing="ij")`, together with a few equipotential lines from `plt.contour`).


### Problem 2b: differentiate V for E
*10 points*

**Compute the electric field $\vec{E} = -\nabla V$** with `np.gradient`, and **plot the field lines** on top of the potential with `plt.streamplot` (or `plt.quiver`). 

Second, **make two plots of $E_y$**: along the vertical line $x = \frac12$ (as a function of $y$) and along the midplane $y = \frac12$ (as a function of $x$). 

**Compare** with the infinite-plate value $E_y = -V_0/d$ (the field points from the top plate to the bottom plate), and **describe** the fringe field: where does the field differ from the infinite-plate picture?


### Problem 2c: Gauss's Law
*5 points*

Now compute the capacitance with Gauss's law. In 2D, the flux of $\vec{E}$ out through a closed curve equals the enclosed charge (with $\epsilon_0 = 1$):

$$
Q_{\rm enclosed} = \oint \vec{E} \cdot \hat{n}\, d\ell .
$$

**Write a function `flux(Ex, Ey, h, i0, i1, j0, j1)`** that computes the outward flux through the rectangle with corners $(x_{i_0}, y_{j_0})$ and $(x_{i_1}, y_{j_1})$, along grid lines, using `np.trapezoid` along each of the four sides. Choose a rectangle that encloses only the top plate (for example, with its bottom side on the midplane $y = \frac12$, and its other sides a few grid cells away from the plate).

Using the formula above, **compute $Q$ and $C = Q/V_0$** for $d = 1/16$, $1/8$, and $1/4$. **Compare the results** with $C_{\rm ideal}$ (e.g. as the ratio $C/C_{\rm ideal}$), and explain the trend vs. $d$.

Notes: keep every side of the rectangle at least 2 grid cells away from the plate. $Q$ should be positive and larger than $C_{\rm ideal} V_0$.
 
![](problem2/capacitor_gauss_contour.png){width=60%}


### Problem 2d (PHY505 only): C from U
*10 points*

The capacitance can also be computed from the energy stored in the electric field, $U$. In 2D (with $\epsilon_0 = 1$), the energy per unit length is

$$
U = \frac{1}{2}\int |\vec{E}|^2\, dx\, dy ,
$$

and for a capacitor, $U = \frac12 C V_0^2$ (the induced charge on the grounded walls does not contribute, since the walls are at $V = 0$).

**Compute $U$ for $d = 1/16$, $1/8$, and $1/4$**, and **compare** with $\frac12 C V_0^2$, using $C$ from 2c, as well as versus $\frac12 C_{\rm ideal} V_0^2$ from the infinite-plate approximation. Compute the field on the *links* between neighboring grid points: $E_x \approx -(V_{i+1,j} - V_{i,j})/h$ on the horizontal links and $E_y \approx -(V_{i,j+1} - V_{i,j})/h$ on the vertical ones (`np.diff` along each axis), and approximate the integral as $U \approx \frac12 \sum_{\rm links} E^2\, h^2$.

\newpage

## Problem 3: Tunneling in a double well
*25 points*

**PHY410 and PHY505: do the full problem**

Do your work in `problem3/problem3.ipynb`. This problem builds on Assignment 5 (Problem 2) and the in-class notebook `CompPhys/PDEs/wavepacket.ipynb`. The Crank–Nicolson solver and an animation class have been copied into the starter notebook. We use units with $\hbar = m = 1$.

### Background

Consider a particle in the symmetric double-well potential

$$
V(x) = V_0\left(\frac{x^2}{a^2} - 1\right)^2,
$$

which has two minima at $x = \pm a$, separated by a barrier of height $V_0$ at $x = 0$. Near each minimum, the potential is approximately harmonic, $V \approx \frac12 m\omega^2 (x \mp a)^2$, with $\omega = \sqrt{8 V_0 / (m a^2)}$.

![](problem3/double_well_setup.png){width=60%}

A real-world example of this system is the ammonia molecule (NH$_3$). The nitrogen atom can sit on either side of the plane of the three hydrogen atoms, and tunnels between the two configurations. The tunnel splitting corresponds to a frequency of 23.87 GHz, which is the transition used in the first maser (Townes, 1954). The same two-state physics describes tunneling two-level systems in glasses (which dominate their low-temperature heat capacity), Bose–Einstein condensates in a double-well trap (a "bosonic Josephson junction"), and superconducting flux qubits.


#### Two-state approximation

If the barrier were infinitely high, the two wells would be independent, and each well would have its own ground state. We can call these $\psi_L$ (the left well's ground state) and $\psi_R$ (the right well's ground state). Both states have the same energy, i.e., the ground state is twofold degenerate. 

With a finite barrier, the two wavefunctions leak into the barrier and overlap slightly, so the two wells are coupled. When the barrier is high ($V_0 \gg E$), we can approximately solve for the lowest two eigenstates using the single-well ground states as a basis: $\psi_L$, the ground state of the left well on its own (approximately the harmonic-oscillator ground state centered at $x = -a$), and its mirror image $\psi_R$. In the left-well/right-well basis, the Hamiltonian of the lowest two states is approximately

$$
H = \begin{pmatrix} E & -\Delta/2 \\ -\Delta/2 & E \end{pmatrix},
$$

where $E = \langle \psi_L | H | \psi_L \rangle$ is the energy of a particle in one well, and $-\Delta/2 = \langle \psi_L | H | \psi_R \rangle$ is the small **tunneling matrix element**, which comes from the overlap of the tails of $\psi_L$ and $\psi_R$ inside the barrier. (This is the same approximation as building the bonding and antibonding orbitals of H$_2^+$ from atomic orbitals.) The eigenstates are the even and odd combinations

$$
\psi_0 = \frac{\psi_L + \psi_R}{\sqrt 2}, \quad E_0 = E - \frac{\Delta}{2}; \qquad \psi_1 = \frac{\psi_L - \psi_R}{\sqrt 2}, \quad E_1 = E + \frac{\Delta}{2}.
$$

The coupling lifts the degeneracy by the small **tunnel splitting** $\Delta E = E_1 - E_0$. Both eigenstates have definite parity, and are spread equally over both wells (as we must have because $V(x)$ is symmetric). The even/symmetric state has lower energy than the odd/antisymmetric state. Recall Sturm–Liouville theory of BVPs: the eigenfunctions, ordered by energy, have an increasing number of nodes. Physically, the odd/antisymmetric state has to "bend" more, which equals more kinetic energy. 

![](problem3/double_well_two_state.png){width=85%}

#### Tunneling oscillations

Suppose the particle starts in the left well, in the state $\psi(x, 0) = (\psi_0 + \psi_1)/\sqrt{2}$ (with $\psi_0$ and $\psi_1$ the true lowest two eigenstates, this state is localized in the left well and is close to $\psi_L$). According to the time-dependent Schroedinger equation, each eigenstate evolves by picking up a phase $e^{-iE_n t/\hbar}$, so

$$
\psi(x, t) = \frac{1}{\sqrt{2}}\left[e^{-iE_0t/\hbar}\psi_0 + e^{-iE_1t/\hbar}\psi_1 \right] =  \frac{e^{-iE_0 t/\hbar}}{\sqrt 2}\left(\psi_0 + e^{-i\Delta E\, t/\hbar}\, \psi_1\right),
$$

and the probability to find the particle in the left well, $P_L(t) = \int_{x<0}|\psi|^2\,dx$, is

$$
P_L(t) \approx \cos^2\left(\frac{\Delta E\, t}{2\hbar}\right) = \frac12\left[1 + \cos\left(\frac{\Delta E\, t}{\hbar}\right)\right].
$$

(This follows from expanding $|\psi|^2$: each eigenstate puts probability $\frac12$ in the left well, and the cross term $\psi_0\psi_1 \approx (\psi_L^2 - \psi_R^2)/2$ contributes $\frac12\cos(\Delta E\,t/\hbar)$)

So, the particle tunnels back and forth between the wells with period $T = 2\pi\hbar/\Delta E$, even though classically it does not have enough energy to cross the barrier.


#### Implementation

In this problem, we will study the time-evolution of the wavefunction in two ways. First, we adapt the Crank–Nicolson PDE solver from CompPhys/PDEs/wavepacket.ipynb from the quantum harmonic oscillator to the double well of this problem. Besides producing a nice animation, we also quantitatively analyze the numerical solution: the probability that the particle is in the left well is $P_L(t) = \int_{x<0} |\psi(x,t)|^2 \, dx$. 

Second, we calculate the first few energy levels by writing down the Hamiltonian in terms of finite differences on a spatial grid, which is just a matrix $\mathbf{H}$ (as opposed to the shooting method from Assignment 5). Using linear algebra, we can determine the eigenvalues (i.e., energy levels) and eigenvectors of $\mathbf{H}$. Then, we compute $\Delta E$ and the corresponding $P_L(t)$. 

Specifically, on a grid $x_j = x_{\min} + j\,\delta x$, $j = 1, \ldots, N$, with $\psi = 0$ at the two ends of the box (Dirichlet boundary conditions), the second derivative becomes $\psi''(x_j) \approx (\psi_{j+1} - 2\psi_j + \psi_{j-1})/\delta x^2$, so

$$
(H\psi)_j = -\frac{1}{2}\,\frac{\psi_{j+1} - 2\psi_j + \psi_{j-1}}{\delta x^2} + V(x_j)\,\psi_j .
$$

$H$ is a symmetric tridiagonal matrix, with diagonal elements $1/\delta x^2 + V(x_j)$ and off-diagonal elements $-1/(2\delta x^2)$. Its eigenvalues are the energy levels, and its eigenvectors are the wavefunctions on the grid. (Note: this is the same matrix as in the Crank–Nicolson solver, so you actually don't even have to write $\mathbf{H}$ yourself.)

Use $a = 2$, a box $-12 < x < 12$ with $N = 2000$ interior points, and $V_0 = 3$ unless stated otherwise.


#### Tunneling rate

$\Delta E$ is set by how much the wavefunction leaks through the barrier. We can use WKB to approximate $\Delta E \propto \hbar\omega\, e^{-S/\hbar}$, where $S = \int \sqrt{2m(V(x) - E)}\, dx$ is integrated across the barrier between the classical turning points. If we neglect $E$ compared with $V$, the integral can be done analytically: $S \approx \frac{4a}{3}\sqrt{2 m V_0}$. Thus, $\ln \Delta E$ should fall roughly linearly with $\sqrt{V_0}$. A slightly higher barrier makes tunneling *much* slower.



### Problem 3a
*10 points*

First, adapt the in-class demo `CompPhys/PDEs/wavepacket.ipynb` to visualize the time-evolution of the wave function, so we can watch the tunneling happen. Prepare the particle in the left well, in the ground state of the harmonic approximation around $x = -a$:

$$
\psi(x, 0) = \left(\frac{\omega}{\pi}\right)^{1/4} e^{-\omega (x + a)^2/2}, \qquad \omega = \sqrt{8 V_0/a^2} .
$$

The code for running the Crank–Nicolson algorithm and creating the animation has been provided for you (feel free to use as you prefer). Your task is to:

1. **Write the functions** `V_double_well(x, V0, a)` for the potential and `initial_psi(x, V0, a)` for this initial state.
2. **Evolve the state** up to $t = 700$ with the provided `CrankNicolson` class (with $\delta t = 0.05$), using its `evolve()` method with `steps_per_record=10` (i.e. record wavefunction every 0.5 time units). You will use this same run in parts b and c.
3. **Animate $|\psi(x, t)|^2$ with the provided `Animator` class** (see the usage examples in the docstrings). Animating every recorded state would make the animation very large and slow, so only pass every 10th recorded state (i.e. only animate one frame every 5 time units), e.g. `psi_t[::10]` and `t[::10]`.
4. Besides the animation, **make static plots** of $|\psi(x, t)|^2$ at $t = 0$, $75$, $150$, and $300$, together with $V(x)$. **Describe what happens.** (Why these particular times will become clear in part c.)


### Problem 3b
*5 points*

Using your simulation from 3a, **compute the probability vs. time**, $P_L(t)$, to find the particle in the left well:

$$
P_L(t) = \sum_{x_j < 0} |\psi(x_j, t)|^2\, \delta x ,
$$

at each recorded time. **Plot and describe $P_L(t)$.** 

($P_L$ will not quite reach 0, because the initial Gaussian is only approximately $\psi_L$.)


### Problem 3c
*10 points*

Now explain the tunneling with energy levels calculated using linear algebra methods.

1. **Write a function**, `double_well_levels(V0, n)`, that returns the lowest $n$ energies and the corresponding eigenfunctions of the finite-difference Hamiltonian, using `scipy.linalg.eigh_tridiagonal` with `select="i"` to specify the desired eigenmodes (<https://docs.scipy.org/doc/scipy/reference/generated/scipy.linalg.eigh_tridiagonal.html>). Normalize the eigenfunctions so that $\sum_j |\psi(x_j)|^2\, \delta x = 1$.
2. For $V_0 = 3$, **plot $V(x)$ together with the lowest two eigenfunctions** (note: you might want to vertically shift each $\psi_n$ up by its energy, $E_n$). **Print the lowest three energies, the splitting $\Delta E = E_1 - E_0$, and the expected tunneling period $T = 2\pi\hbar/\Delta E$.** Which of the two states is even and which is odd? Why are $E_0$ and $E_1$ so close together, while $E_2$ is far above them?
3. **Fit your $P_L(t)$ from 3b with $A + B\cos(\Omega t + \phi)$** using `scipy.optimize.curve_fit` (use $\Delta E$ as the initial guess for $\Omega$), and **compare the period $2\pi/\Omega$ with $2\pi\hbar/\Delta E$.**
4. Finally, **reuse `double_well_levels()` to compute the tunneling period for $V_0 = 6$** (twice the default barrier height, $V_0=3$). How many times longer is it than for $V_0 = 3$, and is the increase consistent with the exponential sensitivity described in the introduction? (Exact agreement with the WKB estimate is not expected, since it neglects $E$ compared with $V_0$.) This takes only one more call of your `double_well_levels` function; no new simulation is needed.
