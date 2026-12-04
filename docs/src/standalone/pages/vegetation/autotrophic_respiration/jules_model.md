# Autotrophic Respiration

This page documents the autotrophic respiration model by [Clark2011](@citet), used in the JULES model.
The ClimaLand code can be found [here](https://github.com/CliMA/ClimaLand.jl/blob/main/src/standalone/Vegetation/autotrophic_respiration.jl#L240).

---

## Model formulation

The autotrophic respiration of the canopy (mol CO$_2$ m$^{-2}$ s$^{-1}$, per unit ground area) is the sum of maintenance and growth respiration,

```math
R_a = R_{pm} + R_g.
```

---

### Maintenance respiration

```math
R_{pm} = R_d + f_T \, R_{d,ref} \, \bigl(RAI + \mu_s \, SAI\bigr), \qquad
f_T = Q_{10}^{(T_c - T_{ref})/10},
```

where $R_d$ is the canopy dark respiration from the photosynthesis model (mol CO$_2$ m$^{-2}$ s$^{-1}$), $R_{d,ref}$ is a reference leaf-level dark respiration rate (mol CO$_2$ m$^{-2}$ s$^{-1}$), $RAI$ and $SAI$ are the root and stem area indices (m$^2$ m$^{-2}$), $\mu_s$ is the ratio of stem to root nitrogen (–), $T_c$ is the canopy temperature (K), $Q_{10}$ is the temperature sensitivity (–), and $T_{ref}$ is its reference temperature (K).

The leaf term vanishes when the canopy is leafless and is not scaled by $f_T$, since $R_d$ already carries the temperature response of the photosynthesis model. The root and stem terms use time-constant area indices, so they persist through winter.

---

### Growth respiration

```math
R_g = R_{el} \, \max\bigl(GPP - R_{pm}, \, 0\bigr),
```

where $R_{el}$ is the relative contribution of growth respiration (–) and $GPP$ is the canopy gross assimilation (mol CO$_2$ m$^{-2}$ s$^{-1}$). Following Eq. 41 of [Clark2011](@citet), growth respiration is a fraction of the gross assimilation left after maintenance respiration, so the leaf dark respiration, which is part of $R_{pm}$, is subtracted once.

---

## Notes

- This formulation follows the approach used in large-scale ecosystem models such as JULES (Clark et al., 2011).
- With prognostic carbon pools (`PrognosticCarbonModel`), the canopy respires through `PoolBasedAutotrophicRespirationModel` instead, from the pools themselves; see [Prognostic carbon](../canopy_structure/prognostic_carbon.md).
