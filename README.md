# Gravity-driven-spreading-in-EVP-drops
Basilisk code available simulations presented in 'Yielded-region connectivity governs the onset of gravity-driven spreading in elastoviscoplastic drops'

The code solves the following equations:

$$
\nabla \cdot \boldsymbol{u}=0
$$

$$
Re \frac{\partial \boldsymbol{u}}{\partial t} + \boldsymbol{u} \boldsymbol{\cdot} \nabla \boldsymbol{u} = -\nabla p + \nabla \boldsymbol{\cdot} \boldsymbol{\tau} + \frac{\beta}{\Rey}{\nabla}^2\boldsymbol{u} -\Gamma(t)\,\hat{\boldsymbol{e}}_z + \frac{1}{\Bo} \kappa \delta_s \boldsymbol{n}
$$

$$
\textit{Wi} \overset{\triangledown}{\boldsymbol{\tau}} + \max \left( 0, \frac{|\boldsymbol{\tau}_D | - Bn}{(1-\beta)^{1-n} | \boldsymbol{\tau}_D |^n} \right)^{\frac{1}{n}} \boldsymbol{\tau}=2(1-\beta)\boldsymbol{D}
$$

$$
\frac{\partial \phi}{\partial t} + \boldsymbol{u}\cdot\nabla \phi = 0
$$

The system was non-dimensionalised with the following scales:

$$ \mathcal{H}=[3 \mathcal{V}/(4\pi)]^{1/3} $$

$$ \mathcal{U}=\frac{\rho g \mathcal{H}^2}{\eta_p+\eta_s} $$

$$ \mathcal{P}=\rho g {\mathcal{H}} $$

$$ \mathcal{T}=\frac{\mathcal{H}}{\mathcal{U}} $$

$$ \lambda=\frac{\eta_p}{G} $$

$$ \eta_p=k\left( \frac{\mathcal{U}}{\mathcal{H}} \right)^{n-1} $$

Resulting in the following non-dimensional groups that govern the flow

$$ Re=\frac{\rho \mathcal{H} \mathcal{U}}{\eta_p+\eta_s} $$

$$ Wi=\frac{\lambda}{\mathcal{T} } $$

$$ \beta=\frac{\eta_s}{\eta_p+\eta_s } $$

$$ Ca=\frac{\rho g \mathcal{H}^2 }{\sigma} $$

$$ A=\frac{a}{g} $$

$$ St=f\mathcal{T} $$

$$ Bn=\frac{\tau_0 }{\rho g \mathcal{H}} $$

The initial shape of the droplet is given by

$$ h(r,0)=h_\infty +(2/3)^{1/3} \max \left( 0, 1-(r/R_0)^2 \right) $$
