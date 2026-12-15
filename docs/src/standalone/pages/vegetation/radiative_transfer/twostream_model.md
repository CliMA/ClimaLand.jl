## The Two-Stream Scheme
In order to treat the effects of multiple scattering by cloud particles, aerosols and air molecules, the two-stream approximations are employed in most shortwave radiation (i.e., solar, 300-2500 nm) schemes presently used in LSMs for numerical weather prediction and climate modelling. In two-stream approximations, the radiation field is divided into the direct solar beam, plus the diffuse solar radiation (i.e., radiation scattered at least once), and in two directions, downward and upward fluxes. The angular distribution of scattered radiation is not computed in any further detail, which means they are considered to be isotropic (Raisaenen, 2002).

The two-stream approximation, or scheme has been used to deal with radiative transfer in the atmosphere for many years. The basic procedure in applying it to vegetation is to expand a complex function in the control equations into Legendre functions and then truncate them to the first order closure to get a simple solution (Dai, 2007). After reviewing several variants of the two-stream approximation model in the calculation of atmospheric radiation, Meador (1980) presented a unified form of the variants and introduced a new and improved method.

Dickinson 1983 introduced this new two-stream method to estimate radiative transfer in a vegetated canopy, and Sellers 1985 used the two-stream approximation to calculate values of hemispheric canopy reflectance in the visible or photosynthecially active radiation (PAR) and near-infrared (NIR) wavelength intervals. The two-stream approximation treatment has been widely used in land surface process models until nowadays.
The approximation assumes that diffuse radiative fluxes are isotropic in the upward and downward directions. Supposing that the upper and lower leaf optical properties are identical, the two-stream approximation used to model radiative transfer in plant canopies is given in the following form:

```math
-\overline{\mu}(dI^{\uparrow})/dL + [1 - (1 - \beta)\omega]I^{\uparrow} - \omega \beta I^{\downarrow} = \omega \overline{\mu} K \beta_0 \exp{(-KL)},\\
-\overline{\mu}(dI^{\downarrow})/dL + [1 - (1 - \beta)\omega]I^{\downarrow} - \omega \beta I^{\uparrow} = \omega \overline{\mu} K (1-\beta_0) \exp{(-KL)}
```

where I↑ and I↓ are the upward and downward diffuse radiative fluxes normalized by the incident flux respectively, μ is the cosine of the zenith angle of the incident beam, K is the optical depth of direct beam per unit leaf area and is equal to G(μ)/μ, G(μ) is the relative projected area of leaf elements in the direction cos−1μ, μ is the average inverse diffuse optical depth per unit leaf area
and is equal to

```math
\int_{0}^{1}[\mu^{\prime}/G(\mu^{\prime})]d\mu^{\prime}
```
μ′ is the direction of scattered flux, ω is the scattering coefficient and is equal to αleaf +τleaf , and L is the cumulative LAI. β and β0 are upscattering parameters for the diffuse and direct beams respectively. (See Sellers 1985 for details)

These equations can be solved as an exact solution with appropriate boundary conditions. For direct incident radiation, the appropriate top boundary condition is I↓ = 0 for L = 0, and the bottom boundary condition is I↑ = αs[I↓ + exp (−kLT )] for L = LT , where αs is the soil reflectance and LT is the total LAI. The corresponding solution yielded is then:

```math
I^{\uparrow} = \frac{h_1\exp{(-KL)}}{\sigma} + h_2\exp{(-hL)} + h_3\exp{(hL)},\\
I^{\downarrow} = \frac{h_4\exp{(-KL)}}{\sigma} + h_5\exp{(-hL)} + h_6\exp{(hL)}
```

For diffuse radiation, the appropriate top boundary condition is I↓ = 1 for L
= 0, and the bottom boundary condition is I↑ = αsI↓ for L = LT. Then, the corresponding solution is:

```math
I^{\uparrow} = h_7\exp{(-hL)} + h_8\exp{(hL)},\\
I^{\downarrow} = h_9\exp{(-hL)} + h_{10}\exp{(hL)}
```

where coefficients such as σ and h1 to h10 are given in Sellers 1985. Note that there is an error in the expression for h4 in the appendix of Sellers 1985. The correct expression may be found in Sellers 1996.

With $b = 1 - (1 - \beta)\omega$ and $c = \omega\beta$ from the ODE above, the
diffuse eigenvalue is $\overline{\mu} h = \sqrt{b^2 - c^2}$, and the particular
denominator is $\sigma = (\overline{\mu} K)^2 - (\overline{\mu} h)^2$. Near the
removable singularity $\overline{\mu} K \to \overline{\mu} h$ ($\sigma \to 0$),
`canopy_sw_rt_two_stream` keeps uniform `FT` precision and shifts $K$ away from
$h$ whenever $|\overline{\mu} K - \overline{\mu} h| < \delta$ with
$\delta = 3\sqrt{\varepsilon_{\mathrm{mach}}}$. In this band, the shift
changes the flux fractions by up to $\sim 10^{-3}$ in `Float32`
($\sim 3\times 10^{-8}$ in `Float64`); across
$\overline{\mu} K = \overline{\mu} h$, where the shift changes sign, they jump
by up to $\sim 1.5\times 10^{-3}$ in `Float32` ($\sim 6\times 10^{-8}$ in
`Float64`). Clearing $\alpha_s$ from the soil-boundary denominator and
simplifying the boundary coefficients avoids division by $\alpha_s \to 0$ and
low-sun ($K \to 10^6$) cancellation; the layer absorption sum telescopes
analytically to the canopy top and bottom fluxes.

The model has the following variables:

| Output | Symbol | Unit | Range |
| :---         |     :---:      |    :---:      |     :---:   |
| Absorbed fraction of radiative flux per band | abs_λ | W m⁻²  | 0--1 |
| Reflected fraction of radiative flux per band | refl_λ | W m⁻²  | 0--1 |
| Transmitted fraction of radiative flux per band | trans_λ | W m⁻²  | 0--1 |

| Input | Symbol | Unit | Range |
| :---         |     :---:      |    :---:      |     :---:   |
| Photosynthetically Active Radiation | PAR | μmol m⁻² s⁻¹  | 0--1500 |
| Leaf Area Index   | LAI   | m² m⁻² | 0--10 |
| Canopy Reflectance | $\alpha\_{\rm{leaf},λ}$  | -  | 0--1 |
| Canopy Transmittance | $\tau\_{\rm{leaf},λ}$  | -  | 0--1 |
| Clumping index | $Ω$  | -  | 0--1 |
| Zenith angle | $θ_s$  | rad | 0--π |
| Leaf angle distribution | $l_d$ | - | 0--1 |
| Ground albedo | $α\_{\rm{ground},λ}$  | -  | 0--1 |
