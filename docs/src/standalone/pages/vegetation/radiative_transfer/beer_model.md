## Beer's law

Plants absorb, transmit, and reflect shortwave radiation; on each pass of radiation
through the canopy, the canopy transmits a fraction per wavelength band of $\tau$.
The total fraction of the incident radiation on the land surface absorbed by the canopy is
```math
f_{\rm{abs, canopy}} = (1 - \alpha_{\rm{canopy}} - \tau)\bigg(1+\alpha_{\rm{ground}} \frac{\tau}{(1-\alpha_{\rm{canopy}} \alpha_{\rm{ground}})}\bigg),\\
```
while the total absorbed by the ground is
```math
f_{\rm{abs, ground}} = (1 - \alpha_{\rm{ground}})\frac{\tau}{(1-\alpha_{\rm{canopy}} \alpha_{\rm{ground}})}.\\
```

The upwelling radiation from the land is
```math
f_{\rm{refl}} = \alpha_{\rm{canopy}} + \tau \alpha_{\rm{ground}}\frac{\tau}{(1-\alpha_{\rm{canopy}} \alpha_{\rm{ground}})}.
```

where $\alpha_{\rm{canopy}}$ is the canopy albedo (defined below) and $\alpha_{\rm{ground}}$ is the ground albedo.
Each of these is a function of wavelength.

Conservation requires that
```math
1 - f_{\rm{refl}} = f_{\rm{abs, ground}} + f_{\rm{abs, canopy}}.
```

### Models for transmitted fraction on each pass
With our simplest form of Beer's law, we have
```math
\tau = e^{(-K(\theta_s) LAI  \Omega)},\\
```
where the extinction coefficient $K$ is defined as a function of zenith angle $\theta_s$ as
```math
K = l_d/\max{(\cos{(\theta_s)}, \epsilon)}
```
where $l_d$ is the leaf distribution factor, and where the denominator is structured
so that at night, when 3π/2 > $θ_s$ > π/2, $K$ is large (lots of extinction) and
non-negative. The small value ε prevents dividing by zero. The clumping factor $\Omega$
can optionally be added.

With the more complex form (the Environmentally Informed Beer's Law), we account for the diffuse fraction
and set
```math
\tau = (1 - f_{\rm{diff}}) e^{(-K_{\rm{dir}}(\theta_s) LAI)} +  f_{\rm{diff}}e^{(-K_{\rm{diff}} LAI)} .\\
```

### Models for canopy properties
The parameters for the canopy albedo and leaf angle distribution can be read from PFTs,
but our default version uses the Environmentally Informed set. With this approach, we
learn the leaf albedo in the PAR and NIR bands using a neural network with environmental factors as input:
growing season length and mean VPD, tree share, annual precipitation, annual potential GPP, and
the model predicted median VCmax25 over a year. In the future, we anticipate letting leaf albedo
vary as a function of time, but currently these inputs are static and the neural net is only executed once,
before the model runs. The angular distribution is assumed to be a static combination of spherically
distributed, horizontal, and vertical leaves; this is learned simultaneously with the diffuse extinction
coefficient and the leaf albedo.

The canopy albedo is then given by
```math
\alpha_{\rm{canopy}} = \alpha_{\rm{leaf}} (1 - \tau),
```
which ensures that $\tau + \alpha_{\rm{canopy}} \leq 1$.

### Variables

The model has the following variables:

| Output | Symbol | Unit | Range |
| :---         |     :---:      |    :---:      |     :---:   |
| Absorbed fraction of radiative flux per band | f_abs_λ | W m⁻²  | 0--1 |
| Reflected fraction of radiative flux per band | f_refl_λ | W m⁻²  | 0--1 |
| Transmitted fraction of radiative flux per band | f_trans_λ | W m⁻²  | 0--1 |

| Input | Symbol | Unit | Range |
| :---         |     :---:      |    :---:      |     :---:   |
| Leaf reflectance (albedo) | $α\_{\rm{leaf},λ}$  | -  | 0--1 |
| Extinction coefficient  | $K$   | - | K>0 |
| Clumping index (`BeerLambertModel` only) | $Ω$  | -  | 0--1 |
| Zenith angle | $θ_s$  | rad | 0--π |
| Leaf Area Index   | LAI   | m² m⁻² | 0--10 |
| Leaf angle distribution | $l_d$ | - | 0--1 |
| Diffuse fraction (`EnvBeerLambertModel` only) | $f_{\rm{diff}}$ | - | 0--1 |
| Diffuse extinction coefficient (`EnvBeerLambertModel` only) | $K_{\rm{diff}}$ | - | K>0 |
| Ground albedo | $α\_{\rm{ground},λ}$  | -  | 0--1 |



Beer's law as implemented has the following simplifications:

1. No leaf transmittance: Assumes leaves only reflect ($α_{\rm{leaf}}$) or absorb. Does not account for light transmitted through leaves ($τ_{\rm{leaf}}$).
2. No within-canopy scattering: Light scattered by leaves is not tracked within the canopy volume.
