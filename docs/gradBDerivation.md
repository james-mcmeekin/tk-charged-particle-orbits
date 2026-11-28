For $q > 0$, we note that the orbit for an unperturbed system is $v_x=v_{\perp}\cos(\omega t)$, $v_{y}=-v_{\perp}\sin(\omega t)$, with $y = y_c + \rho \cos(\omega t)$. Let $\mathbf{B}_z = B_0(1+y/L)$:

$$
\begin{aligned}
    F &= q\mathbf{v}\times \mathbf{B}
\end{aligned}
$$

Splitting it into $x$ and $y$ components, we get:

$$
\begin{aligned}
    F_{x}= qv_{y}(B_0+\frac{B_0y}{L}) \\
    F_{y}= -qv_x(B_0+\frac{B_0y}{L})
\end{aligned}
$$

Averaging these over a single gyroperiod $T=\frac{2\pi}{\omega}$:

$$
\begin{aligned}
    \langle F_{x} \rangle = q\frac{B_0}{L}\langle v_y y\rangle = -q\frac{B_0}{L}v_{\perp}\rho \langle \sin(\omega t)\cos(\omega t) \rangle \\
    \langle \sin(\omega t)\cos(\omega t) \rangle = \frac{1}{T}\int_{0}^{T}\sin(\omega t)\cos(\omega t)dt \\
    \frac{1}{T}\int_{0}^{T}\sin(\omega t)\cos(\omega t)dt = \frac{1}{2T}\int_{0}^{\frac{2\pi}{\omega}}sin(2\omega t)dt = 0 \\
    \implies \langle F_{x} \rangle = 0
\end{aligned}
$$

Solving for $\langle F_{Y} \rangle$:

$$
\langle F_{y} \rangle = -q \frac{B_0}{L}\langle v_{x} y \rangle = -q \frac{B_0}{L}v_{\perp}\rho\langle \cos^2(\omega t) \rangle \\
\langle \cos^2(\omega t) \rangle = \frac{1}{T}\int_{0}^{\frac{2\pi}{\omega}}\frac{1+\cos(2\omega t)}{2}dt = \frac{\pi}{\omega} = \frac{1}{2} \\
\implies \langle F_{y} \rangle = -q \frac{B_0 }{2L}v_{\perp}\rho
$$ 

With $\rho = \frac{mv_{\perp}}{qB_0}$, we get $\langle F_{y} \rangle = -\frac{mv_{\perp}^2}{2L}$. Similarly to the $\mathbf{E}\times \mathbf{B}$ drift, we can replace the force $q\mathbf{E}$ with $\langle F_{y}\rangle$. Additionally, we note that it can be trivially shown that $\langle B_{z} \rangle = B_0$. We can then calculate the drift:

$$
\begin{aligned}
    \mathbf_{v}_{\nabla \mathbf{B}} &=\frac{\left(-\frac{mv_{\perp}^2}{2L}\hat{y}\right) \times B_{0} \hat{z}}{qB_0^2} \\
    &= -\frac{mv_{\perp}^2}{2qB_0L}\hat{x}
\end{aligned}
$$

Which based on our initial conditions is predicted drift of $-5000 \frac{m}{s}$.
