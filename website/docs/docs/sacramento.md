---
title: "Sacramento"
---

# Sacramento

## At a glance…

This node uses a Sacramento rainfall-runoff model to represent catchment inflows from a catchment of a fixed area. The model takes rainfall and potential evapotranspiration data and determines inflows. The Sacramento model has 17 parameters (including laguh) representing catchment characteristics.

```ini
[node.my_sacr_node]
type = sacramento
loc = 20, 30
area = 165
rain = data.rex_rain_csv.by_name.value
evap = data.rex_mpot_csv.by_name.value
params = 0,45,60,0.01,0.01,150,0,0.11,1.5,0,0.2,0.01,25,0.2,47,15,0.1 
ds_1 = my_other_node
```

## Node properties

| Property | Description |
| --- | --- |
| [node.?] (compulsory) | Start of node declaration. This says we are creating a node, and also defines the name of the node. Node naming conventions are discussed at . Example: `[node.my_sacr_node]` |
| type (compulsory) | The node type, which is “sacramento” in this case. `type = sacramento` |
| loc (compulsory) | The location of the node in cartesian coordinates.  Example: `loc = 20, 30` |
| area (compulsory) | The catchment area [km2].  Example `area = 165` |
| rain (compulsory) | Rainfall data [mm]. Example: `rain = data.rex_rain_csv.by_name.value` |
| evap (compulsory) | Potential evapotranspiration data [mm]. Example: `rain = data.rex_mpot_csv.by_name.value` |
| params (compulsory) | The Sacramento model parameters:   adimp, lzfpm, lzfsm, lzpk,  lzsk, lztwm, pctim, pfree,  rexp, sarva, side, ssout,   uzfwm, uzk, uztwm, zperc,   laguh Example: `params = 0, 45, 60, 0.01, 0.01, 150, 0, 0.11, 1.5, 0, 0.2, 0.01, 25, 0.2, 47, 15, 0.1` |
| et\_equation (optional) | The equation for evaporation from the upper and lower zone tension water (E1 and E3): `sacramento` (the default), `evap_3`, `evap_4`, `evap_8`, `evap_19` or `evap_21`. See [Evapotranspiration equations](#evapotranspiration-equations). Example: `et_equation = evap_19` |
| et\_params (optional) | The two parameters p1, p2 of `et_equation`. Required when `et_equation` is not `sacramento`, and not allowed when it is. Example: `et_params = 0.6, 0.4` |
| ds\_1 (optional) | Name of the downstream node. This property defines a downstream link. Gr4j nodes may only have 1 downstream link.  Example: `ds_1 = my_other_node` |

All seventeen model parameters — and the rainfall-weighting terms, when `rain` is a linear combination of stations — can be calibrated with the built-in optimiser: see [Optimisable parameters](optimisable-parameters.md).

## Results associated with this node

| Result | Description |
| --- | --- |
| dsflow | Downstream flow [ML] |
| usflow | Upstream flow [ML] |
| ds\_1 | Downstream flow on link ds\_1 [ML] |
| ds\_1\_order | Order on link ds\_1 [ML] |
| runoff\_volume | Catchment runoff volume from Sacramento model [ML] |
| runoff\_depth | Catchment runoff depth from Sacramento model [mm] |
| rain | Input rainfall [mm] |
| evap | Input evapotranspiration [mm] |
| flosf | Internal flux component - surfaceflow [ML] |
| floin | Internal flux component - interflow [ML] |
| flobf | Internal flux component - baseflow [ML] |
| roimp | Internal flux component - impervious runoff [ML] |
| uztw | Upper zone tension water at the end of the step [mm] |
| uzfw | Upper zone free water at the end of the step [mm] |
| lztw | Lower zone tension water at the end of the step [mm] |
| lzfp | Lower zone primary free water at the end of the step [mm] |
| lzfs | Lower zone supplemental free water at the end of the step [mm] |
| et\_uztw | Evapotranspiration from upper zone tension water (E1) [mm] |
| et\_uzfw | Evapotranspiration from upper zone free water (E2) [mm] |
| et\_lztw | Evapotranspiration from lower zone tension water (E3) [mm] |
| et\_adimp | Evapotranspiration from the variable impervious area (E5) [mm] |
| et\_riparian | Evapotranspiration from channel flow in the riparian area (E4) [mm] |
| aet | Total actual evapotranspiration [mm] |
| area | Catchment area [km2] — the declared `area` value, static for the whole run. See [Static Node Properties](referencing-model-results.md#static-node-properties). |

The five store results (`uztw`, `uzfw`, `lztw`, `lzfp`, `lzfs`) are depths over the pervious area; see [Soil moisture store outputs](sacramento-technical.md#soil-moisture-store-outputs).

The evapotranspiration results are depths over the whole catchment and sum to `aet`; see [Evapotranspiration outputs](sacramento-technical.md#evapotranspiration-outputs).

## How the node works

The sacramento node adds inflows from a Sacramento rainfall-runoff model (Burnash, 1973) to the system. The downstream flow is therefore

`dsflow = usflow + runoff_volume`

Parameters for soil moisture and Stores

- UZTWM (Upper Zone Tension Water Maximum): Defines the maximum capacity of the upper soil zone to hold water under tension.

- UZFWM (Upper Zone Free Water Maximum): Represents the maximum capacity of the upper zone to hold free water.

- LZTWM (Lower Zone Tension Water Maximum): The maximum capacity for tension water in the lower soil zone.

- LZFSM (Lower Zone Free Water Maximum for Soil): Maximum capacity for free water in the lower zone soil.

- LZFPM (Lower Zone Free Water Maximum for Percolation): Maximum capacity of the lower zone's free water that influences percolation.

- RSERV (RSERV parameter): Not always optimised due to its low sensitivity, this parameter is generally the amount of water in the lower zone's free water stores that isn't available for transpiration.

Parameters for Flow Rates and Percolation

- LZPK, LZSK, UZK: These depletion coefficients determine the rate at which water discharges from the free water storages in the upper and lower zones.

- PFREE: Controls the percolation rate of water from the upper zone to the lower zone.

- REXP (Percolation exponential factor): Modifies the rate of water percolation from the upper to the lower zone.

- ZPERC: Another parameter influencing the percolation of water from the upper to the lower free water stores.

Parameters for Runoff and Losses

- PCTIM (Percent Impervious): The proportion of the catchment that is considered an impervious area, which generates quick runoff.

- ADIMP (Impervious Area Delay): Influences the time delay for runoff from the impervious area.

- SIDE: Ratio of baseflow lost to groundwater to baseflow that reaches the channel.

- SSOUT: Fixed depth [mm] taken from channel flow each step.

- SARVA: A parameter for losses from the system.

Parameters for Runoff Routing

- LagUH is a single-value reparameterisation of the five original unit hydrograph parameters UH1 - UH5. This represents the shape of the unit hydrograph which is used to route instantaneous runoff through the system allowing for delays in the runoff process.

![](../assets/docs-nodes-sacramento/image.png)

## LagUH

LagUH is the delay, in days, between runoff being generated and reaching the catchment outlet. It stands in for the five unit-hydrograph ordinates UH1 to UH5 of the original model, which Kalix does not take. The engine turns it into a unit hydrograph with at most two non-zero ordinates: a whole-number LagUH shifts the day's runoff by that many days, and a fractional one splits it between the two days either side, so that the mean delay is exactly LagUH. For example, `laguh = 1` sends all of today's runoff out tomorrow; `laguh = 0.3` sends 70% out today and 30% tomorrow. The hydrograph routes surface runoff, interflow and impervious-area runoff; baseflow bypasses it.

**Forward: LagUH to ordinates.** With $n = \lceil \text{LagUH} \rceil$ and $UH_0$ the ordinate for the same day,

$$
UH_{n-1} = n - \text{LagUH}, \qquad UH_n = \text{LagUH} - (n - 1), \qquad UH_i = 0 \text{ otherwise.}
$$

**Backward: ordinates to LagUH.** For a set of ordinates that sums to 1,

$$
\text{LagUH} = \sum_{i \ge 0} i \cdot UH_i
$$

This recovers LagUH exactly when the set has the two-ordinate form above. For any other set it gives the value with the same mean delay, but the shape is not reproduced, so recalibrate rather than rely on the converted value.

## Evapotranspiration equations

By default, evaporation from the two tension water stores takes Sacramento's native forms: `E1 = PET × UZTWC / UZTWM` from the upper zone, and `E3 = residual × LZTWC / (UZTWM + LZTWM)` from the lower zone, where the residual is the PET that E1 and E2 leave. The `et_equation` property replaces both with one of five MARRMoT flux functions (Knoben et al., 2019): the five ranked highest across GR4J, Simhyd and VIC by Burns et al. (2026). The same p1 and p2 apply to both stores:

- for E1, S is UZTWC, Smax is UZTWM and Ep is PET;
- for E3, S is LZTWC, Smax is UZTWM + LZTWM and Ep is the residual.

These are the native forms' own storages and demands, so only the scaling changes: where the native form scales linearly with relative storage, an equation may scale non-linearly, cap the rate below Ep, or apply a wilting point. With p1 = 1 (and p2 = 0 for `evap_4`, p2 = 1 for `evap_19`), `evap_3`, `evap_4` and `evap_19` reproduce the native forms.

| et\_equation | E | p1 | p2 |
| --- | --- | --- | --- |
| `evap_3` | min(Ep · S / (p1 · Smax), Ep) | wilting point, fraction of Smax [0–1] | not used |
| `evap_4` | Ep · max(0, p1 · (S − p2 · Smax) / (Smax − p2 · Smax)) | scaling factor [0–1] | wilting point, fraction of Smax [0–1] |
| `evap_8` | min(p1 · Ep, p1 · Ep · S / p2) | vegetated fraction [0–1] | wilting point [mm] |
| `evap_19` | min(Ep, p1 · Ep · (S / Smax)^p2) | linear scaling [0–1] | exponent [0–1] |
| `evap_21` | Ep · max(p2, min(S / p1, 1)) | wilting point [mm] | minimum rate, fraction of Ep [0–1] |

`evap_8` is the single-store form of MARRMoT's function, where the storage fraction S1 / (S1 + S2) is 1.

Each store gives up no more than it holds. As with the native form, PET left over when the upper zone tension water runs dry is taken from the upper zone free water (E2). The thresholds in mm (`evap_8`'s p2, `evap_21`'s p1) are the same depth for both stores. The upper zone free water (E2), variable impervious area (E5) and riparian (E4) terms keep their native formulas.

The two parameters are optimisable as `et_p1` and `et_p2`, alongside the seventeen Sacramento parameters, and are offered only when `et_equation` uses them (`evap_3` offers `et_p1` alone):

```
node.my_sacr_node.et_p1 = lin_range(g(18), 0, 1)
node.my_sacr_node.et_p2 = lin_range(g(19), 0, 1)
```

For `evap_8`'s p2 and `evap_21`'s p1, which are in mm, give a range in mm instead.

## References

Burns, G., Fowler, K., Peel, M., and Stephens, C. (2026). A systematic evaluation of 15 actual evapotranspiration formulations within conceptual hydrological models. *Hydrology and Earth System Sciences*, 30, 4509–4528. https://doi.org/10.5194/hess-30-4509-2026

Knoben, W. J. M., Freer, J. E., Fowler, K. J. A., Peel, M. C., and Woods, R. A. (2019). Modular Assessment of Rainfall–Runoff Models Toolbox (MARRMoT) v1.2. *Geoscientific Model Development*, 12, 2463–2480. https://doi.org/10.5194/gmd-12-2463-2019


Burnash, R. J. (1973). *A generalized streamflow simulation system: Conceptual modeling for digital computers*. US Department of Commerce, National Weather Service, and State of California, Department of Water Resources.
