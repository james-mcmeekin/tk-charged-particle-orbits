From the equation of motion:

$$
\begin{aligned}
    m \frac{d\mathbf{v}}{dt} = q(\mathbf{E} + q(\mathbf{v} \times \mathbf{B}))
\end{aligned}
$$

Such that $\mathbf{E}$ and $\mathbf{B}$ are uniform, static, and non-relativistic, and that $\mathbf{E}\cdot\mathbf{B}=0$

Let us split the velocity of the particle into two components:

$$
\begin{aligned}
    \mathbf{v} = \mathbf{v}_{d} + \mathbf{w}
\end{aligned}
$$

Where we choose $\mathbf{v}_{d}$ so that the force of the electric field and the force from the magnetic field cancel:

$$
\begin{aligned}
    \mathbf{E} + \mathbf{v}_{d} \times \mathbf{B} = 0
\end{aligned}
$$

This leads $\mathbf{w}$ to be purely gyration.

All we need to do is cross this condition with $\mathbf{B}$:

$$
\begin{aligned}
    \mathbf{E} \times \mathbf{B} + (\mathbf{v}_{d} \times \mathbf{B})\times \mathbf{B} = 0 \\
    \mathbf{E} \times \mathbf{B} + \mathbf{B}(\mathbf{v}_{d} \cdot \mathbf{B}) - \mathbf{v}_{d}\mathbf{B}^2 = 0 \\
    \mathbf{E} \times \mathbf{B} = \mathbf{v}_{d}\mathbf{B}^2 - \mathbf{B}(\mathbf{v}_{d} \cdot \mathbf{B})
\end{aligned}
$$

Next, we can split up $\mathbf{v}_{d}$ into perpendicular and parallel components $\mathbf{v}_{d}=\mathbf{v}_{d,\perp}+\mathbf{v}_{d,||}$. We note that $\mathbf{B}\cdot \mathbf{v}_{d,\perp}=0$. Substituting:

$$
\begin{aligned}
    \mathbf{E} \times \mathbf{B} = \mathbf{v}_{d}\mathbf{B}^2 - \mathbf{B}(\mathbf{v}_{d,\perp}+\mathbf{v}_{d,||}) \cdot \mathbf{B} \\
    \mathbf{E} \times \mathbf{B} = \mathbf{v}_{d}\mathbf{B}^2 - \mathbf{B}(\mathbf{v}_{d,\perp} \cdot \mathbf{B} + \mathbf{v}_{d,||} \cdot \mathbf{B}) \\ 
    \mathbf{E} \times \mathbf{B} = \mathbf{B}^2(\mathbf{v}_{d}-\mathbf{v}_{d,||}) \\
    \mathbf{E} \times \mathbf{B} = \mathbf{B}^2\mathbf{v}_{d,\perp} \\
    \mathbf{v}_{d,\perp} = \frac{\mathbf{E} \times \mathbf{B}}{\mathbf{B}^2}
\end{aligned}
$$

The parallel component by definition, we can write:

$$
\begin{aligned}
    \frac{d\mathbf{v}_{d,||}}{dt} = \frac{q\mathbf{E}_{||}}{m} = 0
\end{aligned}
$$

By the condition that $\mathbf{E}\cdot \mathbf{B}=0$. So therefore, $\mathbf{v}_{d,||}$ depends entirely on the initial conditioning of the simulation.