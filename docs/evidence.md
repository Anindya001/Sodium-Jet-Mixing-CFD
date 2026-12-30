# Input evidence and applicability

The example configurations are wholly synthetic. Each source below answers a different geometry or modelling question.

| Item | Evidence | Decision |
|---|---|---|
| Wrapper and pitch | [Kasiviswanathan et al., Fig. 2](https://doi.org/10.1016/j.jnucmat.2007.09.044) shows a width across flats. | Treat installed outlet-centre spacing as independent. |
| Jet guidance | [IGCAR Annual Report 2005, §1.6, pp. 11–12](https://www.igcar.gov.in/publications/igc_annual_report_2005.pdf#page=20) distinguishes movable sleeves from fixed thermowells. | Store the sleeve lower edge, well tip and fluid sampling coordinate separately. A plate position alone cannot locate the sensing junction. |
| Thermal response | [Sylvia et al. (2014)](https://doi.org/10.1016/j.nucengdes.2014.04.007) distinguishes the reference sensor from thermowell-mounted sensors. | Output fluid temperatures. Treat individual sensor dynamics separately. |
| Jet interaction | [Tenchine et al. (2013), Figs. 13–17](https://doi.org/10.1016/j.nucengdes.2013.06.001) includes data for a rectangular triple jet. | A physical comparison must reproduce that experiment's geometry, profiles and boundary conditions. Its curves cannot directly calibrate seven circular jets. |
| Thermal closure | [Argonne, equation 3](https://publications.anl.gov/anlpubs/2022/08/176974.pdf#page=10) describes a local turbulent Péclet correction. | Compare against constant turbulent Prandtl number. Neither closure is experimentally qualified here. |

Unresolved inputs include the effective discharge profile and bore, installed pitch, sleeve and head geometry, sensing coordinates, individual inlet profiles and turbulence, ambient flow, temperatures and reference properties. The velocity sweep remains unset. The synthetic geometry does not model the physical core cover plate, outlet shoulder or site-specific sensor arrangement.

If buoyancy is appreciable, the fixed-flow thermal mapping is only a local approximation. Resolve the coupled momentum and energy equations and check local sensitivities against independent perturbations before attempting temperature reconstruction.
