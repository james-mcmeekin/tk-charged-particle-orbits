This project is a simulated boris pusher for charged particles, with results validated with expected results. The code is written in Python and uses NumPy for numerical computations. It simulates the motion of charged particles under the influence of electric and magnetic fields using the Boris algorithm, which is a widely used method for integrating the equations of motion for charged particles.
The results of the simulation are visualized using Matplotlib, and are validated against expected results to ensure accuracy, as well as comparison with the Runge-Kutta method. 


In nuclear fusion, the boris pusher algorithm is used to simulate the charged particles within plasma, and is incredibly effective as it conserves |u|, the magnitude of the proper velocity, through rotation exactly, making it suitable for long-term simulations.

The algorithm works by splitting the motion of the particles into two parts: the acceleration from the magnetic field, and the acceleration from the electric field. 
It first updates the velocity of the particles with a "half-kick" from the electric field, then applies a rotation due to the magnetic field, and finally updates the velocity again with another "half-kick" from the electric field. This method ensures that the particles' motion is accurately represented over time. 

The equation that defines the motion of a charged particle in an electromagnetic field is given by the Lorentz force law:

$$
\begin{aligned}
   \mathbf{F} = q(\mathbf{E} + \mathbf{v} \times \mathbf{B}) 
\end{aligned}$$

Where:
-  $\mathbf{F}$ is the force acting on the particle, measured in newtons (N),
- $q$ is the charge of the particle, measured in coulombs (C),
- $\mathbf{E}$ is the electric field, measured in volts per meter (V/m),
- $\mathbf{v}$ is the velocity of the particle, measured in meters per second (m/s),
- $\mathbf{B}$ is the magnetic field, measured in Tesla (T).


In this algorithm, we define the velocity of the particle as $\mathbf{u} = \gamma \mathbf{v}$, otherwise known as the "proper velocity" where $\gamma$ is the relativistic gamma factor given by:

$$
\begin{aligned}
    \gamma &= \frac{1}{\sqrt{1-\frac{\mathbf{v}^2}{c^2}}} \\
           &= \sqrt{1+\frac{\mathbf{u}^2}{c^2}}
\end{aligned}
$$

Therefore we can write a relativistic set of equations of motion:

$$\begin{aligned}
    \frac{d\mathbf{u}}{dt} = \frac{q}{m}(\mathbf{E} + \frac{\mathbf{u}}{\gamma} \times \mathbf{B}) \\
    \frac{d\mathbf{x}}{dt} = \frac{\mathbf{u}}{\gamma}
\end{aligned}$$


For each step over time $\Delta t$, the algorithm takes in the initial proper velocity $\mathbf{u}$ and performs the first half-kick from the electric field:

$$
\begin{aligned}
    \mathbf{u}^{-} = \mathbf{u} + \frac{q\Delta t}{2m}\mathbf{E}
\end{aligned}$$

It then calculates the intermediate vector $\mathbf{u}'$ that is used to calculate the full rotation:

$$
\begin{aligned}
    \mathbf{t} = \frac{q\Delta t}{2m\gamma^-}\mathbf{B} \\
    \mathbf{u}' = \mathbf{u}^{-} + \mathbf{u}^{-} \times \mathbf{t} \\
    \mathbf{s} = \frac{2\mathbf{t}}{1+\mathbf{t}^2}
\end{aligned}
$$

Where $\gamma^{-} = \sqrt{1+\frac{(\mathbf{u}^{-})^2}{c^2}}$.

Next, it performs the rotation (see `docs\borisderivation.md` for proof):

$$
\begin{aligned}
    \mathbf{u}^{+} = \mathbf{u}^{-} + (\mathbf{u}' \times \mathbf{s})
\end{aligned}
$$

And finally, it performs the second half-kick from the electric field to update the proper velocity:

$$
\begin{aligned}
    \mathbf{u}_{new} = \mathbf{u}^{+} + \frac{q\Delta t}{2m}\mathbf{E}
\end{aligned}$$

To put each step in order, the algorithm is as follows:
1. Calculate the first half-kick from the electric field:
   $\mathbf{u}^{-} = \mathbf{u} + \frac{q\Delta t}{2m}\mathbf{E}$
2. Calculate the rotation vectors:
   $\mathbf{t} = \frac{q\Delta t}{2m\gamma^-}\mathbf{B}$
   ,
   $\mathbf{s} = \frac{2\mathbf{t}}{1+\mathbf{t}^2}$
3. Calculate the intermediate rotation vector:
   $\mathbf{u}' = \mathbf{u}^{-} + \mathbf{u}^{-} \times \mathbf{t}$
4. Calculate the rotation:
   $\mathbf{u}^{+} = \mathbf{u}^{-} + \mathbf{u}' \times \mathbf{s}$
5. Calculate the second half-kick from the electric field:
   $\mathbf{u}_{new} = \mathbf{u}^{+} + \frac{q \Delta t}{2m}\mathbf{E}$

Which we can update the position of the particle as:

$$
\begin{aligned}
    \mathbf{x}_{new} = \mathbf{x} + \frac{\mathbf{u}_{new}}{\gamma_{new}}\Delta t
\end{aligned}
$$

We can also see how $\mathbf{|u|}$ is conserved through the rotation algorithm:

$$
\begin{aligned}
    \mathbf{u}^{+}-\mathbf{u}^{-} = (\mathbf{u}^{+} + \mathbf{u}^{-}) \times \mathbf{t} \\
    (\mathbf{u}^{+}-\mathbf{u}^{-}) \cdot (\mathbf{u}^{+} + \mathbf{u}^{-}) = ((\mathbf{u}^{+} + \mathbf{u}^{-}) \times \mathbf{t}) \cdot (\mathbf{u}^{+} + \mathbf{u}^{-}) \\
\end{aligned}
$$

On the right hand side, the cross product term is by definition perpendicular to $(\mathbf{u}^{+} + \mathbf{u}^{-})$, and therefore:

$$
\begin{aligned}
    (\mathbf{u}^{+}-\mathbf{u}^{-}) \cdot (\mathbf{u}^{+} + \mathbf{u}^{-}) = 0 \\
    \implies |\mathbf{u}^{+}|^2 - |\mathbf{u}^{-}|^2 = 0 \\
    \implies |\mathbf{u}^{+}| = |\mathbf{u}^{-}|
\end{aligned}
$$

So magnitude is clearly preserved through rotation. Magnitude will therefore only change in the presence of an electric field (i.e $\mathbf{E}\neq 0$), which is why we calculate a new gamma factor after the second half-kick to update the position correctly.

One caveat to the boris algorithm, is that the rotation angle is calculated as:

$$
\begin{aligned}
    \theta = 2 \arctan(|\mathbf{t}|)
\end{aligned}
$$

Rather than $\frac{\omega_c \cdot \Delta t}{\gamma}$, where $\omega_c = \frac{q|\mathbf{B}|}{m}$, denoted as the Cyclotron frequency, and that error is the source of the bounded error we see when comparing to RK4.

Implementation Notes to `borisstep.py`

For accurate position updating, we have to adjust $\mathbf{u}$ by a half-step backwards in time before starting borisstep. This is because we want the velocity at the midpoint between $\Delta t_n$ and $\Delta t_{n+1}$, meaning to adjust $\mathbf{x}_{0} \to \mathbf{x}_{1}$, we want $\mathbf{u}_{\frac{1}{2}}$.
That is, to update the position correctly, we actually compute:

$$
\begin{aligned}
    \mathbf{x}_{n+1} = \mathbf{x}_{n}+ \frac{\mathbf{u}_{n+\frac{1}{2}}}{\gamma_{n+\frac{1}{2}}}\Delta t
\end{aligned}
$$

So to initially get $\mathbf{u}_{-\frac{1}{2}}$, we call the `borisstep` function with a negative half-step ($-\frac{\Delta t}{2}$) in time via init_half_back(). If this weren't implemented, then we would have a startup error of $O(\Delta t)$, which would take precedent over the algorithms actual error of $O(\Delta t^2)$.

The plot generated by `borisstep.py` shows the particle trajectory in the x-y plane on the left and the energy error relative to the initial kinetic energy on the right. For constant a constant magnetic field, the energy error should remain small, which is verified by the plot being on the order of ~$10^{-17}$-$10^{-15}$.

Boris Step vs. RK4

 `compare_rk4.py` compares the Boris step algorithm with the RK4 method for a charged particle in a constant magnetic field. The script generates plots of the particle trajectories, energy errors and gyroradius errors for both methods, allowing for a direct comparison of accuracy and stability.

 For a constant magnetic field, we define the accepted gyroradius as:

$$
\rho = \frac{\gamma v_\perp}{\omega_c}
$$

where $\omega_c = \frac{q|\mathbf{B}|}{m}$ is the cyclotron frequency. This simply stems from the equation between angular velocity and linear velocity for circular motion, $v_\perp = \omega_c \rho$.

In order to calculate the error in the gyroradius, we need to compare the position of the particle relative to the guiding center of its orbit. We know the particle will orbit around a circle of radius rho, and we can find that center through the initial conditions at $t=0$:

$$
\begin{aligned}
    \mathbf{v}_\perp = v_\perp \cdot \hat{y} \\
    \mathbf{B} = B \cdot \hat{z}
\end{aligned}
$$

Calculating the force, which points towards the center of the circular orbit, we get:

$$
\begin{aligned}
\mathbf{F} &= q \mathbf{v}_\perp \times \mathbf{B} \\
&= q \mathbf{v}_\perp \mathbf{B} (\hat{y} \times \hat{z}) \\
&= q \mathbf{v}_\perp \mathbf{B} \hat{x}
\end{aligned}
$$

Therefore, the guiding center of the particle's orbit is located at $(\rho, 0, 0)$. So in order to calculate the error in the gyroradius, we compare the particle's position relative to this guiding center;

$$
\begin{aligned}
    r &= \sqrt{(x-\rho)^2 + y^2 + z^2} 
\end{aligned}
$$

Which since the particle in this case does not move in the $z$ direction, simplifies to:

$$
\begin{aligned}
    r &= \sqrt{(x-\rho)^2 + y^2}
\end{aligned}
$$


We see from the plot that the Boris Algorithm has a constant range of energy error independent of time, while RK4 starts off with a smaller error but gradually increases over time, which is why the Boris algorithm is preferred for long-term simulations of charged particle motion in magnetic fields. Plotting over longer gyroperiods (e.g 50000) will make the difference apparent.

$\mathbf{E} \times \mathbf{B}$ drift:

The program `ExBDrift.py` validates the boris step function by calculating the simulated drift of a particle within the presence of a strong electric field. The theoretical drift is (see `docs\ExBDriftDerivation.md`) is:

$$
\begin{aligned}
    \mathbf{v}_{d,\perp} = \frac{\mathbf{E} \times \mathbf{B}}{\mathbf{B}^2}
\end{aligned}
$$

Which with the default parameters in this program leads to a theoretical drift $\mathbf{v}_{d}=-2000 \hat{y}$ m/s. In this program, I simulated a drift of -2000.0011 m/s, which has a relative error of $5.3 \times 10^{-7}$.  

In order to visualize the drift, the program does not use the $\mathbf{u}$ output from borisstep, since $\mathbf{u}$ is the particles instantaneous velocity, and we want to average over a number of gyroperiods. However, the boris algorithm rotates by $2\arctan(\omega_{c}\Delta t / 2)$ per steps, so a full gyroperiod is not an integer number of steps, and as a result over multiple periods, the simulation will stop a bit before a full cycle, and that leftover gyration term doesn't cancel which will be picked up when calculating $\mathbf{v}_{d}$, leading it to be less accurate (If you look at the plot of the `ExBDrift.py`, you will see that the period is not complete). Averaging out $\mathbf{u}$ in this instance led to a simulated drift of -3318 m/s, which has a relative error of ~0.65.

Therefore, instead I extracted $\mathbf{v}_{d}$ by a least squares regression using the boris numerical frequency $\omega_{num}=2\arctan(\omega_{c}\Delta t / 2)/\Delta t$. Using the analytic frequency, $\omega_c$, changed the result by approximately 0.2%. Because the particles orbit is in nature circular, I chose the simulated regression fit to be for each $j \in {x,y,z}$:

$$
\begin{aligned}
    \mathbf{x}_{j}(t) = \mathbf{x}_0 + \mathbf{v}_{d}t + C_{2j}{3}\cos(\omega_{num}t) + B\sin(\omega_{num}t)
\end{aligned}
$$

Which led to the matrix for the least squares regression to be in the dimension of $(n_{steps}+1) \times 4$:

$$
 \mathbf{A}_i= [1, t_i, \cos(\omega_{num}t), \sin(\omega_{num}t)]
$$

With this format, $\mathbf{x}_0$ becomes the guiding center at $t=0$ (labeled `gc0` in the program), which allows for the electron drift to be easily visualized.

$\nabla \mathbf{B}$ Drift

$\nabla \mathbf{B}$ Drift is a different type of drift seen from the boris step function, and it comes from the gyroradius being larger in areas where $\mathbf{B}$ is weaker, so having a non-uniform field can lead to the orbits not closing, and the particle drifts sideways. Also, unlike $\mathbf{E} \times \mathbf{B}$ drift, this form of drift does depend on charge, so in a plasma, the ions and electrons will drift in opposite directions, leading to a current.

The default parameters for `gradBDrift.py` is $\mathbf{B}_{z}=B_0(1+\frac{y}{L})$, $B_0=5$ T, $L = 100\rho$, where $\rho$ is the theoretical gyroradius. The particle is launched at $(0,\rho,0)$ , with $\mathbf{v}_0=v_{\perp}\hat{x}$ , which places the initial guiding center at the origin, where $\mathbf{B}_{z}=B_0$ . Our predicted drift velocity due to this field is -5000 m/s in the x-direction. The simulation yielded a drift of $-5000.3 \frac{m}{s}$, yielding a relative error of $6.42\times 10^{-5}$. This error is from the fact that in order to calculate the drift, we averaged x over 50 gyroperiods, then fitted a line. However, the numerical gyroperiod, just like in $\mathbf{E} \times \mathbf{B}$ drift is not exactly 50 steps, (its roughly 50.066 with default parameters), and that residual leaves room for variance. This could be fixed with a similar regression solution seen in `ExBDrift.py`. 

Another important note for this program, is that a negative charge needs a different launch position, as with keeping the parameters the same and changing $q = -q$, there will be a simulated drift of ~4800 m/s. This is due to the guiding center being misaligned, since the particles path will be clockwise instead of counterclockwise, meaning the negative particle will have a guiding center of $2\rho$ instead of $\rho$. This is why the program sets the inital launch to be at $sign(q)\rho$, as starting from $-\rho$ will fix the issue with the guiding center.

